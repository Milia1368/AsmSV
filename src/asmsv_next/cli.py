"""AsmSV: assembly-based haplotype-resolved structural variant calling."""
import argparse
from collections import defaultdict
from contextlib import contextmanager
from dataclasses import asdict
from datetime import datetime,timezone
import hashlib
import fcntl
import json
import logging
import os
from pathlib import Path
import signal
import subprocess
import sys
import uuid
import importlib.util
import shutil
import tempfile
import threading
import time
import pysam
from asmsv_next import __version__
from asmsv_next.config import SVConfig
from asmsv_next.constants import fixed_policy, OVERLAP_RECOVERY, INV_JUNCTION_FILTER
from asmsv_next.genotype import cluster_and_genotype,cluster_structural_calls
from asmsv_next.input_io import inspect_headers
from asmsv_next.pipeline import run_haplotypes
from asmsv_next.presets import canonical_aligner,mode_from_command,resolve_preset
from asmsv_next.runtime import arm_parent_death,raise_termination
from asmsv_next.structures import BedMaskFilter, apply_indel_size_policy
from asmsv_next.genotype_evidence import GenotypeEvidence, summarize_genotypes
from asmsv_next.allele_normalization import canonical_insertions, reference_indels, reported_replacements
from asmsv_next.output_views import link_main_junctions, mirror_junction_owners
from asmsv_next.region_output import write_regions
from asmsv_next.evidence_output import prepare_evidence
from asmsv_next.relocation import link_relocations
from asmsv_next.vcf_annotations import RECORD_ID_POLICY, ANNOTATION_SCHEMA
from asmsv_next.vcf import write_vcf
from asmsv_next.resources import ResourceMonitor,usage_snapshot,usage_delta
from asmsv_next.bam_cache import bam_header,same_dictionary,alignment_signature,has_sort_receipt

logger=logging.getLogger(__name__)


def arguments(argv=None):
    p=argparse.ArgumentParser(prog='asmSV',description=__doc__,
        epilog='Rearrangement junctions are written by default. Use --write-evidence for full projections and detailed JSONL.')
    p.set_defaults(overlap_resolution=OVERLAP_RECOVERY)
    p.add_argument('--version',action='version',version='AsmSV '+__version__)
    p.add_argument('--aligner',required=True,type=canonical_aligner,choices=('minimap2','winnowmap','vacmap'))
    p.add_argument('--aligner-preset',help='Upstream mode for provenance/validation; inferred from @PG or asm5/asm defaults; does not select caller scores')
    p.add_argument('--preset-file',help='Optional schema-5 JSON override of the fixed sequence/DP scoring template; upstream scoring flags are never inherited')
    p.add_argument('--bam1',required=True)
    p.add_argument('--bam2',required=True)
    p.add_argument('--ref',required=True)
    p.add_argument('--query-fasta1')
    p.add_argument('--query-fasta2')
    for hap in (1, 2):
        p.add_argument(f'--sorted-bam{hap}',help='Existing BAM grouped by queryname; never modified')
    p.add_argument('--output','-o',default='results.vcf')
    p.add_argument('--threads','-t',type=int,default=4)
    p.add_argument('--work-dir',help='Override the queryname BAM cache directory; by default each cache is stored beside its input BAM')
    p.add_argument('--sequence-transport',choices=('auto','copy'),default='auto',help='Share large BAM-derived query sequences when /dev/shm has space; copy uses the original process transport')
    p.add_argument('--scratch-dir',help='Temporary BAM sorting and structural evidence directory; defaults to the system temporary directory. Detailed JSONL is retained with --write-evidence')
    p.add_argument('--trace-dir',help='Optional per-contig alignment-support, DP and candidate diagnostics without sequences')
    p.add_argument('--min-mapq',type=int,default=10)
    p.add_argument('--min-sv',type=int,default=30)
    p.add_argument('--min-inv','--min-inv-size',dest='min_inv',type=int,help='Minimum reported standalone INV size; defaults to --min-sv; does not change CPX frame interpretation')
    p.add_argument('--max-indel-size',type=int,default=-1,help='Inclusive reporting size limit for INS/DEL records; larger records retain their type with OVERSIZE; -1 disables')
    p.add_argument('--max-ref-gap',type=int,default=150000,help='Reference-gap limit for heuristic fallback only; exact pure indels and CIGAR evidence are separate; not a TRA classification rule')
    p.add_argument('--gap-tol',type=int,default=100,help='Minimum gap on both axes for complex backbone parsing (default 100 bp). Shorter gaps use the signed net length and --min-sv.')
    p.add_argument('--max-sv',type=int,default=1500000,help='Retained legacy duplication OVERSIZE threshold, not a universal size filter')
    p.add_argument('--mask',help='Exclude candidates overlapping this BED; not an annotation-only input')
    p.add_argument('--debug',action='store_true')
    p.add_argument('--replacement-realign',choices=('off','fallback'),default='off',help='Optional bounded WFA after unresolved k-mer recovery; requires pywfa')
    p.add_argument('--repeat-indel-rescue',choices=('on','off'),default='on',help='Bounded recovery of one INS/DEL with at most one substitution in an otherwise unresolved repeated backbone gap (default: on); off replays the preceding detection policy')
    p.add_argument('--seed-max-bases',type=int,default=20000)
    p.add_argument('--seed-max-blocks',type=int,default=1000)
    p.add_argument('--dup-source-search','--copy-source-search',dest='copy_source_search',choices=('off','adjacent','local'),default='adjacent')
    p.add_argument('--dup-source-radius','--copy-source-radius',dest='copy_source_radius',type=int,default=100000,help='Optional local source-start search radius; does not define DUP')
    p.add_argument('--write-evidence','--junction-vcf',dest='write_evidence',action='store_true',help='Write the full junction projection and detailed event and region JSONL')
    p.add_argument('--region-vcf',choices=('on','off'),default='on',help='Include candidate region summaries in the main VCF with FILTER=CRR and GT=./. (default: on)')
    p.add_argument('--region-ref-gap',type=int,default=100000,help='Maximum reference gap within a candidate region group; annotation only')
    p.add_argument('--region-query-gap',type=int,default=20000,help='Maximum query gap from the current candidate group extent (default: 20000 bp); annotation only')
    p.add_argument('--vcf-info',choices=('minimal','full'),default='minimal',help='Biological annotations by default; full also exports diagnostic fields')
    p.add_argument('--sample', default='SAMPLE', help='VCF sample name, e.g. HG002')
    p.add_argument('--genotyping', choices=('assembly','evidence','presence'), default='assembly', help='Structured detector: assembly retains dosage estimates with FT confidence flags; evidence makes unsupported counterparts missing; presence reproduces the previous policy')
    a=p.parse_args(argv)
    if not a.sample or any(c.isspace() for c in a.sample):
        p.error('Sample name must be nonempty and contain no whitespace')
    if a.threads<1 or not 0<=a.min_mapq<255 or a.min_sv<1:
        p.error('Invalid worker count, minimum size or MAPQ')
    if a.max_sv!=-1 and a.max_sv<a.min_sv:
        p.error('max-sv is smaller than min-sv')
    if a.min_inv is not None and a.min_inv<1:
        p.error('min-inv must be positive')
    if a.max_indel_size!=-1 and a.max_indel_size<a.min_sv:
        p.error('max-indel-size is smaller than min-sv')
    if a.max_ref_gap<1:
        p.error('max-ref-gap must be positive')
    if a.gap_tol<1:
        p.error('gap-tol must be positive')
    if a.region_ref_gap<0 or a.region_query_gap<0:
        p.error('Region grouping distances must be nonnegative')
    if a.seed_max_bases<1 or a.seed_max_blocks<1 or a.copy_source_radius<0:
        p.error('Invalid sequence-check budget')
    if a.replacement_realign=='fallback' and importlib.util.find_spec('pywfa') is None:
        p.error('--replacement-realign fallback requires the optional pywfa package')
    return a


def save_json(path,data):
    path=Path(path)
    tmp=path.with_name(path.name+'.'+uuid.uuid4().hex+'.tmp')
    try:
        tmp.write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
        os.replace(tmp,path)
    finally:
        if tmp.exists():
            tmp.unlink()


def identity(path):
    p=Path(path).resolve()
    s=p.stat()
    return dict(path=str(p),size=s.st_size,mtime_ns=s.st_mtime_ns)


def file_digest(path):
    h=hashlib.sha256()
    with open(path,'rb') as stream:
        for block in iter(lambda:stream.read(1024*1024),b''):
            h.update(block)
    return h.hexdigest()


@contextmanager
def run_stage(manifest,record,name):
    """Expose long native-library calls without relying on their stderr output."""
    manifest['stage']=name
    save_json(record,manifest)
    started=time.monotonic()
    usage_before=usage_snapshot()
    stopped=threading.Event()
    def heartbeat():
        while not stopped.wait(30):
            logger.info('%s: still running (%.1f s)',name,time.monotonic()-started)
    thread=threading.Thread(target=heartbeat,daemon=True)
    logger.info('Starting %s',name)
    thread.start()
    success=False
    try:
        yield
        success=True
    finally:
        stopped.set()
        thread.join()
        elapsed=time.monotonic()-started
        manifest.setdefault('stage_seconds',{})[name]=elapsed
        manifest.setdefault('stage_resources',{})[name]=usage_delta(usage_before,usage_snapshot(),elapsed)
        save_json(record,manifest)
        logger.info('%s %s in %.2f s','Finished' if success else 'Stopped',name,elapsed)


def sorted_bam(path,provided,work,threads,scratch_dir=None,decision=None):
    started=time.monotonic()
    proof=identity(path)
    key=hashlib.sha256(json.dumps(proof,sort_keys=True).encode()).hexdigest()[:20]
    source=Path(proof['path'])
    source_header=bam_header(source)
    def finish(candidate,action,validation):
        if decision is not None:
            decision.update(source=str(source),selected=str(candidate),action=action,validation=validation,
                seconds=time.monotonic()-started)
        logger.info('BAM preparation: %s; %s',action,candidate)
        return str(candidate)
    if provided:
        candidate=Path(provided).resolve()
        candidate_proof=identity(candidate)
        header=bam_header(candidate)
        if header.get('HD',{}).get('SO')!='queryname':
            raise ValueError('Supplied sorted BAM must declare HD.SO=queryname: '+str(candidate))
        if not same_dictionary(source_header,header):
            raise ValueError('Supplied sorted BAM reference/read-group dictionary differs from source: '+str(candidate))
        proven=has_sort_receipt(candidate,proof,candidate_proof)
        if candidate!=source and not proven:
            if alignment_signature(source)!=alignment_signature(candidate,require_grouped=True):
                raise ValueError('Supplied sorted BAM alignment content differs from source: '+str(candidate))
        if identity(source)!=proof:
            raise ValueError('Input BAM changed during validation: '+str(source))
        if identity(candidate)!=candidate_proof:
            raise ValueError('Supplied sorted BAM changed during validation: '+str(candidate))
        validation='source/cache receipt + header + quickcheck' if proven else 'full-record-content' if candidate!=source else 'input-header; groups checked during calling'
        return finish(candidate,'supplied',validation)
    if source_header.get('HD',{}).get('SO')=='queryname':
        return finish(source,'input-already-queryname','header; groups checked during calling')
    if work is None:
        out=source.with_name(source.stem+'.asmsv.qname.bam')
        receipt=Path(str(out)+'.json')
    else:
        work=Path(work).expanduser().resolve()
        work.mkdir(parents=True,exist_ok=True)
        # Preserve the pre-1.3.1 explicit --work-dir layout and valid receipts.
        out=work/(key+'.qname.bam')
        receipt=work/(key+'.json')
    if out.resolve()==source:
        raise ValueError('Sorting cache must not overwrite the input BAM')
    if receipt.exists():
        try:
            saved=json.loads(receipt.read_text())
            candidate=Path(saved['cache']['path']) if saved.get('schema')=='asmsv-sort-cache-v2' else out
            if saved==proof or (saved.get('schema')=='asmsv-sort-cache-v1' and
                    saved.get('source')==proof and saved.get('cache')==identity(out)) or (
                    saved.get('schema')=='asmsv-sort-cache-v2' and saved.get('source')==proof and saved.get('cache')==identity(candidate)):
                header=bam_header(candidate)
                if header.get('HD',{}).get('SO')!='queryname' or not same_dictionary(source_header,header):
                    raise ValueError('Cached BAM header is incompatible with source')
                return finish(candidate,'receipt-cache','source/cache path-size-mtime + header + quickcheck')
            logger.info('Sorting cache is stale; rebuilding %s',out)
        except (OSError,ValueError,KeyError,TypeError,AttributeError,pysam.SamtoolsError) as error:
            logger.warning('Sorting cache validation failed for %s: %s; rebuilding',out,error)
    elif out.exists():
        logger.info('Sorting cache has no source receipt; checking full alignment content: %s',out)
    # A cache made by an earlier run beside the input is also usable when a
    # later run supplies --work-dir. Other qname BAMs need full-content proof.
    candidates=sorted(set(source.parent.glob('*.bam'))|{out},key=lambda p:(not p.stem.startswith(source.stem),str(p)))
    signature=None
    for candidate in candidates:
        if candidate.resolve()==source or not candidate.is_file() or '.tmp.' in candidate.name:
            continue
        try:
            candidate_proof=identity(candidate)
            header=bam_header(candidate)
            if header.get('HD',{}).get('SO')!='queryname' or not same_dictionary(source_header,header):
                continue
            if has_sort_receipt(candidate,proof,candidate_proof):
                save_json(receipt,dict(schema='asmsv-sort-cache-v2',source=proof,cache=candidate_proof,
                    validation='existing-source-cache-receipt'))
                return finish(candidate,'discovered-receipt-cache','source/cache path-size-mtime + header + quickcheck')
            logger.info('Checking existing queryname BAM content: %s',candidate)
            if signature is None:
                signature=alignment_signature(source)
            if signature!=alignment_signature(candidate,require_grouped=True):
                logger.info('Existing BAM has different alignment content; skipping %s',candidate)
                continue
            if identity(source)!=proof:
                raise ValueError('Input BAM changed during validation: '+str(source))
            if identity(candidate)!=candidate_proof:
                continue
            save_json(receipt,dict(schema='asmsv-sort-cache-v2',source=proof,cache=candidate_proof,
                validation='full-SAM-record-multiset-and-query-groups',signature=signature))
            return finish(candidate,'discovered-queryname','full-record-content')
        except (OSError,ValueError,pysam.SamtoolsError) as error:
            if identity(source)!=proof:
                raise ValueError('Input BAM changed during validation: '+str(source)) from error
            logger.warning('Existing BAM rejected: %s: %s',candidate,error)
    tmp=out.with_name(out.name+'.'+uuid.uuid4().hex+'.tmp.bam')
    try:
        try:
            tmp.touch(exist_ok=False)
        except PermissionError as error:
            raise PermissionError(f'Cannot create sorting cache beside {path}; use --work-dir with a writable directory or --sorted-bam1/2') from error
        # Spill files can be several times larger than the input. Keep them off
        # an output-local network filesystem, while publishing the cache atomically.
        with tempfile.TemporaryDirectory(prefix='asmsv-sort-',dir=scratch_dir) as sorting:
            logger.info('Name-sorting %s; temporary files: %s; cache: %s',path,sorting,out)
            # Native pysam sorting can hold the GIL, suppressing progress and
            # delaying KeyboardInterrupt. A child keeps the controller responsive;
            # subprocess.run kills/reaps it on interruption before scratch cleanup.
            subprocess.run([sys.executable,'-c',
                'import sys,pysam; pysam.sort(*sys.argv[1:],catch_stdout=False)',
                '-n','-@',str(threads),'-m','256M','-T',str(Path(sorting)/'chunk'),
                '-o',str(tmp),str(path)],check=True)
        pysam.quickcheck(str(tmp))
        if identity(path)!=proof:
            raise ValueError('Input BAM changed during name sorting; retry with a stable input: '+str(path))
        os.replace(tmp,out)
        save_json(receipt,dict(schema='asmsv-sort-cache-v1',source=proof,cache=identity(out)))
    finally:
        if tmp.exists():
            tmp.unlink()
    return finish(out,'sorted-new','samtools sort -n + quickcheck + source identity')


OPTIONAL_SUFFIXES = (
    '.events.jsonl',
    '.regions.jsonl',
    '.junctions.vcf',
    '.target_indels.vcf',
    '.sequences.fa',
    '.sequences.fa.fai',
)


def _validate_output(a, out):
    """Reject collisions before opening the log or replacing any result."""
    suffixes = (
        '',
        '.log',
        '.run.json',
        '.preset.json',
        '.resources.json',
        '.genotypes.json',
        '.components.vcf',
        '.indels.vcf',
        '.rearrangement_junctions.vcf',
        '.regions.bed',
        *OPTIONAL_SUFFIXES,
    )
    if out.suffix == '.gz':
        suffixes += ('.tbi', '.csi')
    inputs = [
        Path(p).expanduser().resolve()
        for p in (
            a.bam1,
            a.bam2,
            a.sorted_bam1,
            a.sorted_bam2,
            a.ref,
            a.query_fasta1,
            a.query_fasta2,
            a.mask,
            a.preset_file,
        )
        if p
    ]
    for fasta in (a.ref, a.query_fasta1, a.query_fasta2):
        if fasta:
            inputs.extend(Path(fasta + ext).expanduser().resolve() for ext in ('.fai', '.gzi'))
    destinations = {Path(str(out) + suffix).resolve() for suffix in suffixes}
    # The log is appended in place. An existing hard link can alias an input
    # even when the two resolved names are different.
    log = Path(str(out) + '.log')
    if destinations.intersection(inputs) or (log.exists() and any(p.exists() and log.samefile(p) for p in inputs)):
        raise ValueError('Output name would overwrite an input or its FASTA index: ' + str(out))


@contextmanager
def _runtime(log, debug):
    """Keep a sequential in-process run from leaking configuration or handlers."""
    root = logging.getLogger()
    handlers, level = root.handlers, root.level
    config = {key: value for key, value in vars(SVConfig).items() if key.isupper()}
    signals = {}
    try:
        root.handlers = [logging.StreamHandler(), logging.StreamHandler(log)]
        root.setLevel(logging.DEBUG if debug else logging.INFO)
        for handler in root.handlers:
            handler.setFormatter(logging.Formatter('%(asctime)s [%(levelname)s] %(message)s'))
        if os.environ.get('ASMSV_OWNER_PID'):
            arm_parent_death(int(os.environ['ASMSV_OWNER_PID']))
        if threading.current_thread() is threading.main_thread():
            for sig in (signal.SIGTERM, signal.SIGHUP):
                signals[sig] = signal.signal(sig, raise_termination)
        yield
    finally:
        for sig, previous in signals.items():
            signal.signal(sig, previous)
        for key, value in config.items():
            setattr(SVConfig, key, value)
        root.handlers = handlers
        root.setLevel(level)


def run(argv=None):
    a = arguments(argv)
    out = Path(a.output).expanduser().resolve()
    if out.is_dir():
        out /= 'results.vcf'
    _validate_output(a, out)
    out.parent.mkdir(parents=True, exist_ok=True)
    # Log through the locked descriptor for the entire run.
    with open(str(out) + '.log', 'a') as log:
        try:
            fcntl.flock(log, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise ValueError('Another AsmSV run is writing this output prefix: ' + str(out)) from exc
        with _runtime(log, a.debug):
            return _run(a, out, argv)


def _previous_views(record, out):
    """Clean up only optional paths explicitly owned by an earlier run."""
    try:
        previous = json.loads(record.read_text())
    except (ValueError, OSError):
        return set()
    if not isinstance(previous, dict):
        return set()
    pending = previous.get('managed_optional_views')
    views = previous.get('views')
    pending = pending if isinstance(pending, list) else []
    views = views.values() if isinstance(views, dict) else ()
    owned = {p for p in [*pending, *views] if isinstance(p, str)}
    return owned.intersection(str(out) + suffix for suffix in OPTIONAL_SUFFIXES)


def _manifest(a, argv):
    manifest = dict(
        status='RUNNING',
        software_version=__version__,
        started_at=datetime.now(timezone.utc).isoformat(),
        argv=list(argv or sys.argv[1:]),
        implementation=str(Path(__file__).resolve().parent),
        inputs={},
        csv_policy='finite-structure-v2',
        annotation_schema=ANNOTATION_SCHEMA,
        vcf_info=a.vcf_info,
        record_id_policy=RECORD_ID_POLICY,
        runtime=dict(
            python=sys.version,
            pysam=pysam.__version__,
            samtools=pysam.__samtools_version__,
            libdeflate=bool(getattr(pysam.config, 'HAVE_LIBDEFLATE', False)),
        ),
        stage_seconds={},
        genotyping=a.genotyping,
        sample=a.sample,
    )
    manifest['implementation_sha256'] = {
        path.name: file_digest(path) for path in sorted(Path(__file__).resolve().parent.glob('*.py'))
    }
    return manifest


def _configure(a, ref, manifest):
    """Set detector options once, then capture the exact state sent to workers."""
    sources = inspect_headers((a.bam1, a.bam2), ref, a.aligner)
    modes = {mode for source in sources if (mode := mode_from_command(source.command_line))}
    if len(modes) > 1:
        raise ValueError('Hap1/Hap2 upstream presets differ; use matching source modes for one run')
    mode = a.aligner_preset or (next(iter(modes), 'asm' if a.aligner == 'vacmap' else 'asm5'))
    if modes and modes != {mode}:
        raise ValueError('User upstream preset conflicts with BAM @PG')
    preset = resolve_preset(a.aligner, mode, preset_file=a.preset_file)
    SVConfig.CALLER_PRESET = preset
    SVConfig.MIN_MAPQ = a.min_mapq
    SVConfig.MIN_SV_SIZE = a.min_sv
    SVConfig.MAX_SV_SIZE = a.max_sv
    SVConfig.MIN_INV_SIZE = a.min_inv
    SVConfig.MAX_INDEL_SIZE = a.max_indel_size
    SVConfig.MIN_TRA_SIZE = a.max_ref_gap
    SVConfig.GAP_TOLERANCE = a.gap_tol
    SVConfig.DETECTOR = 'structured'
    SVConfig.REFERENCE_FASTA = str(Path(a.ref).resolve())
    SVConfig.SEED_MAX_BASES = a.seed_max_bases
    SVConfig.SEED_MAX_BLOCKS = a.seed_max_blocks
    SVConfig.REPLACEMENT_REALIGN = a.replacement_realign
    SVConfig.REPEAT_INDEL_RESCUE = a.repeat_indel_rescue == 'on'
    SVConfig.OVERLAP_RESOLUTION = a.overlap_resolution
    SVConfig.VCF_INFO = a.vcf_info
    SVConfig.DETAILED_EVIDENCE = a.write_evidence
    SVConfig.REGION_REF_GAP = a.region_ref_gap
    SVConfig.REGION_QUERY_GAP = a.region_query_gap
    SVConfig.GENOTYPING = a.genotyping
    SVConfig.SAMPLE_NAME = a.sample
    SVConfig.SEQUENCE_TRANSPORT = a.sequence_transport
    SVConfig.COPY_SOURCE_SEARCH = a.copy_source_search
    SVConfig.COPY_SOURCE_RADIUS = a.copy_source_radius
    manifest['detector_config'] = {
        key: value for key, value in vars(SVConfig).items() if key.isupper() and key != 'CALLER_PRESET'
    }
    manifest.update(
        source_headers=[asdict(s) for s in sources],
        preset=preset.to_dict(),
        derived_parameters=preset.derived_parameters(),
        fixed_policy=fixed_policy(),
        preset_sha256=preset.fingerprint,
        scoring_sha256=preset.scoring_fingerprint,
        scoring_policy='explicit-json' if a.preset_file else 'fixed-common',
        upstream_scoring_inherited=False,
        mode_origin='user' if a.aligner_preset else 'header' if modes else 'declared-tool-default',
    )
    return preset


def _prepare_bams(a, ref, manifest, record):
    work = Path(a.work_dir).expanduser().resolve() if a.work_dir else None
    paths = []
    for label, path, provided in (('hap1', a.bam1, a.sorted_bam1), ('hap2', a.bam2, a.sorted_bam2)):
        with run_stage(manifest, record, 'prepare_' + label):
            decision = manifest.setdefault('bam_preparation', {}).setdefault(label, {})
            paths.append(sorted_bam(path, provided, work, a.threads, a.scratch_dir, decision=decision))
            manifest['sorted_bams'] = list(paths)
    inspect_headers(paths, ref, a.aligner)
    return paths


def _resolve_parents(calls, aliases):
    for call in calls:
        parents = call.info.get('PARENT_EVENT')
        if parents:
            ids = {aliases.get(key, key) for key in parents.split(',')}
            call.info['PARENT_EVENT'] = ','.join(sorted(ids))


def _write_graph(graph, aliases, relations, spools):
    """Publish the aliases, relocations, record maps and contigs in that order."""
    temporary_graph = graph.with_name(graph.name + '.' + uuid.uuid4().hex + '.tmp')
    try:
        with temporary_graph.open('w', buffering=4 * 1024 * 1024) as stream:
            stream.write(json.dumps(dict(record_kind='EVENT_ALIASES', aliases=aliases), ensure_ascii=False) + '\n')
            for relation in relations:
                stream.write(json.dumps(relation, ensure_ascii=False, allow_nan=False) + '\n')
            for mapping in spools:
                with mapping.open() as records:
                    shutil.copyfileobj(records, stream)
        os.replace(temporary_graph, graph)
    finally:
        temporary_graph.unlink(missing_ok=True)


class _ViewWriter:
    """Per-run genotype evidence and record links shared by all VCF views."""

    def __init__(self, a, ref, summaries, manifest):
        self.args = a
        self.ref = ref
        self.contigs = {name: ref.get_reference_length(name) for name in ref.references}
        self.summary = {}
        self.record_maps = []
        self.region_links = defaultdict(list)
        self.evidence = None
        if a.genotyping != 'presence':
            started = time.perf_counter()
            bundles = (dict(haplotype=s['haplotype'], genotyping=s.pop('_genotyping')) for s in summaries)
            self.evidence = GenotypeEvidence(bundles, flank=SVConfig.CALLER_PRESET.aq.min_anchor)
            self.timing = manifest.setdefault('genotyping_seconds', {})
            self.timing['index'] = time.perf_counter() - started

    def write(self, calls, path, view):
        apply_indel_size_policy(calls)
        variants = [
            c
            for c in calls
            if c.filter != INV_JUNCTION_FILTER
            and c.info.get('ROLE') not in ('REGION', 'SWITCH_EVIDENCE', 'SINGLE_BREAKEND')
        ]
        if self.evidence is not None:
            started = time.perf_counter()
            self.evidence.apply(variants, policy=self.args.genotyping)
            self.timing.setdefault('apply', {})[view] = time.perf_counter() - started
        self.summary[view] = summarize_genotypes(variants)
        if not self.args.write_evidence:
            return write_vcf(calls, str(path), self.contigs, self.ref, view=view)
        mapping = Path(SVConfig.STRUCTURE_DIR, view + '.records.jsonl')
        with mapping.open('w', buffering=4 * 1024 * 1024) as records:

            def save_record(data):
                records.write(json.dumps(data, ensure_ascii=False, allow_nan=False) + '\n')
                for region_id in str(data['info'].get('REGION_ID', '')).split(','):
                    if region_id:
                        self.region_links[region_id].append((view, data['record_id']))

            count = write_vcf(calls, str(path), self.contigs, self.ref, view=view, record_sink=save_record)
        self.record_maps.append(mapping)
        return count


def _write_outputs(a, out, ref, mask, manifest, haplotypes, summaries, relations, relocation_index):
    h1, h2 = (reported_replacements(hap, ref, a.min_sv) for hap in haplotypes)
    variants, aliases = cluster_structural_calls(canonical_insertions(h1, ref), canonical_insertions(h2, ref))
    _resolve_parents(variants, aliases)
    primary = [c for c in variants if c.info.get('ROLE') != 'COMPONENT' and c.type != 'BND']
    writer = _ViewWriter(a, ref, summaries, manifest)
    contigs = writer.contigs
    contig_spool, region_spool, region_records, junction_haps, evidence_stats = prepare_evidence(
        SVConfig.STRUCTURE_DIR,
        aliases,
        contigs,
        mask,
        relocation_index,
        include_regions=a.region_vcf == 'on',
        include_junctions=True,
        detailed=a.write_evidence,
    )
    manifest['evidence_preparation'] = evidence_stats
    local_inv_count = sum(c.filter == INV_JUNCTION_FILTER for c in region_records)
    manifest['filtered_inversion_observations'] = local_inv_count
    manifest['regional_annotations'] = dict(
        enabled=a.region_vcf == 'on',
        records=len(region_records) - local_inv_count,
        reference_gap=a.region_ref_gap,
        query_gap=a.region_query_gap,
        collection_seconds=evidence_stats['region_conversion_seconds'],
        counts_as_variant=False,
    )
    structural_haps = [junction_haps['structural_' + h] for h in ('hap1', 'hap2')]
    paired = cluster_and_genotype(*structural_haps)
    switches = junction_haps['switch_evidence']
    main_records, junction_owners = link_main_junctions(primary, paired, switches, contigs)
    rows = writer.write(main_records + region_records, out, 'main')
    main_ids = {c.id for c in main_records} if a.write_evidence else None
    del main_records
    components = Path(str(out) + '.components.vcf')
    indels = Path(str(out) + '.indels.vcf')
    graph = Path(str(out) + '.events.jsonl')
    writer.write([c for c in variants if c.info.get('ROLE') == 'COMPONENT'], components, 'components')
    normalized_haps = [
        canonical_insertions(reference_indels(calls, ref, a.min_sv), ref, indel_view=True) for calls in (h1, h2)
    ]
    projected = cluster_and_genotype(*normalized_haps)
    _resolve_parents(projected, aliases)
    writer.write(projected, indels, 'indels')
    manifest['views'] = dict(components=str(components), indels=str(indels))
    rearrangements = Path(str(out) + '.rearrangement_junctions.vcf')
    writer.write(paired + switches, rearrangements, 'rearrangement_junctions')
    manifest['views']['rearrangement_junctions'] = str(rearrangements)
    if a.write_evidence:
        junction_path = Path(str(out) + '.junctions.vcf')
        full_pairs = cluster_and_genotype(junction_haps['hap1'], junction_haps['hap2'])
        mirror_junction_owners(full_pairs, junction_owners, main_ids)
        writer.write(full_pairs, junction_path, 'junctions')
        manifest['views']['junctions'] = str(junction_path)
        _write_graph(graph, aliases, relations, [*writer.record_maps, contig_spool])
        manifest['views']['events'] = str(graph)
    region_report = write_regions(
        SVConfig.STRUCTURE_DIR,
        writer.record_maps,
        out,
        aliases,
        contigs,
        mask_applied=bool(a.mask),
        record_links=writer.region_links,
        region_source=region_spool,
        detailed=a.write_evidence,
    )
    manifest['views']['regions_bed'] = region_report['bed']
    if a.write_evidence:
        manifest['views']['regions'] = region_report['jsonl']
    manifest['region_summary'] = region_report
    genotype_report = Path(str(out) + '.genotypes.json')
    save_json(
        genotype_report, dict(schema='asmsv-genotypes-v1', sample=a.sample, policy=a.genotyping, views=writer.summary)
    )
    manifest['genotype_summary'] = writer.summary
    manifest['genotype_report'] = str(genotype_report)
    manifest['genotype_report_sha256'] = file_digest(genotype_report)
    manifest['view_sha256'] = {k: file_digest(v) for k, v in manifest['views'].items()}
    manifest.update(contigs=summaries, output_rows=rows, output_sha256=file_digest(out))
    worker_sums = defaultdict(float)
    for summary in summaries:
        for name, seconds in summary.get('stage_seconds', {}).items():
            worker_sums[name] += seconds
    manifest['worker_stage_seconds_sum'] = dict(worker_sums)


def _execute(a, out, ref, manifest, record):
    preset = _configure(a, ref, manifest)
    save_json(str(out) + '.preset.json', preset.to_dict())
    save_json(record, manifest)
    logger.info('Resolved %s; score unit=%s; preset SHA256=%s', preset.id, preset.score_unit, preset.fingerprint)
    logger.info('Gap tolerance: %d bp; minimum SV size: %d bp', a.gap_tol, a.min_sv)
    logger.info('Query-overlap recovery: %s; inferred boundaries are annotated', a.overlap_resolution)
    paths = _prepare_bams(a, ref, manifest, record)
    trace = str(Path(a.trace_dir).resolve()) if a.trace_dir else None
    if trace:
        Path(trace).mkdir(parents=True, exist_ok=True)
    mask = BedMaskFilter(a.mask)
    hap_runtime = manifest.setdefault('haplotype_runtime', {'hap1': {}, 'hap2': {}})
    with run_stage(manifest, record, 'call_haplotypes'):
        (h1, s1), (h2, s2) = run_haplotypes(
            [(paths[0], 'hap1', a.query_fasta1), (paths[1], 'hap2', a.query_fasta2)],
            a.threads,
            mask,
            trace,
            hap_runtime,
        )
    relocation_index = {}
    with run_stage(manifest, record, 'link_relocations'):
        relations = link_relocations(h1, 'hap1', ref, by_contig=relocation_index) + link_relocations(
            h2, 'hap2', ref, by_contig=relocation_index
        )
    manifest['relocation_summary'] = dict(relations=len(relations), scope='HAPLOTYPE_DELETION_CANDIDATES')
    with run_stage(manifest, record, 'genotype_and_write'):
        _write_outputs(a, out, ref, mask, manifest, (h1, h2), s1 + s2, relations, relocation_index)


def _run(a, out, argv):
    started = time.monotonic()
    record = Path(str(out) + '.run.json')
    manifest = _manifest(a, argv)
    managed = _previous_views(record, out)
    manifest['managed_optional_views'] = sorted(managed)
    resource_monitor = ResourceMonitor(manifest)
    try:
        for key in ('bam1', 'bam2', 'ref', 'query_fasta1', 'query_fasta2', 'mask'):
            value = getattr(a, key)
            if value:
                manifest['inputs'][key] = identity(value)
        save_json(record, manifest)
        logger.info(
            'AsmSV %s; pysam %s; samtools %s; libdeflate=%s',
            __version__,
            pysam.__version__,
            pysam.__samtools_version__,
            manifest['runtime']['libdeflate'],
        )
        if not manifest['runtime']['libdeflate']:
            logger.warning(
                'This pysam build lacks libdeflate; BAM sorting/compression can be substantially slower. See docs/USAGE.md'
            )
        if a.scratch_dir:
            Path(a.scratch_dir).mkdir(parents=True, exist_ok=True)
        with (
            pysam.FastaFile(a.ref) as ref,
            tempfile.TemporaryDirectory(prefix='asmsv-structures-', dir=a.scratch_dir) as scratch,
        ):
            SVConfig.STRUCTURE_DIR = str(Path(scratch))
            manifest.update(structure_dir=SVConfig.STRUCTURE_DIR, structure_scratch_retained=False)
            _execute(a, out, ref, manifest, record)
        for old in managed - set(manifest['views'].values()):
            Path(old).unlink(missing_ok=True)
        del manifest['managed_optional_views']
        manifest.update(status='COMPLETE', stage='complete')
        logger.info('Completed: %s; %d VCF records', out, manifest['output_rows'])
    except BaseException as error:
        manifest.update(status='FAILED', error=f'{type(error).__name__}: {error}')
        logger.exception('Caller failed')
        raise
    finally:
        manifest['resources'] = resource_monitor.finish()
        resource_report = Path(str(out) + '.resources.json')
        save_json(
            resource_report,
            dict(
                **manifest['resources'],
                stage_seconds=manifest['stage_seconds'],
                stage_resources=manifest.get('stage_resources', {}),
                genotyping_seconds=manifest.get('genotyping_seconds', {}),
                haplotype_runtime=manifest.get('haplotype_runtime', {}),
                worker_stage_seconds_sum=manifest.get('worker_stage_seconds_sum', {}),
                status=manifest['status'],
                output=str(out),
            ),
        )
        manifest['resource_report'] = str(resource_report)
        manifest['elapsed_seconds'] = time.monotonic() - started
        manifest['finished_at'] = datetime.now(timezone.utc).isoformat()
        save_json(record, manifest)
    return 0


def main():
    try:
        return run()
    except (Exception, KeyboardInterrupt) as error:
        logger.error('%s', error)
        return 1


if __name__ == '__main__':
    sys.exit(main())
