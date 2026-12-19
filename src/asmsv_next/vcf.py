"""VCF serialization for events, components and reference-relative output views."""
import os
import io
import time
import logging
from pathlib import Path
import uuid
import pysam
from typing import List, Dict, Tuple, Any
from collections import defaultdict
from asmsv_next import __version__
from asmsv_next.structures import SVCandidate
from asmsv_next.config import SVConfig
from asmsv_next.constants import INV_JUNCTION_FILTER
from asmsv_next.vcf_annotations import (compact_record,header_definitions,record_evidence,
    scope_record_ids,RECORD_ID_POLICY,OUTPUT_VIEWS,ANNOTATION_SCHEMA)
logger = logging.getLogger(__name__)
def write_vcf(sv_list: List[SVCandidate], output_path: str, header_contigs: Dict[str, int], fasta: pysam.FastaFile,
              view='main',info_level=None,record_sink=None) -> int:
    if view not in OUTPUT_VIEWS:
        raise ValueError('Unknown VCF output view: '+view)
    target=Path(output_path)
    tmp=target.with_name(target.name+'.'+uuid.uuid4().hex+'.tmp')
    indexes=[]
    try:
        _write_vcf_body(sv_list,str(tmp),header_contigs,fasta,view,info_level or SVConfig.VCF_INFO,record_sink,
                        compressed=target.suffix=='.gz')
        with tmp.open('rb') as raw, pysam.VariantFile(raw) as stream:
            rows=sum(1 for _ in stream)
        if target.suffix=='.gz':
            for suffix in ('.tbi','.csi'):
                destination=Path(str(target)+suffix)
                if destination.is_file():
                    staged=Path(str(tmp)+suffix)
                    indexes.append((staged,destination))
                    pysam.tabix_index(str(tmp),preset='vcf',index=str(staged),csi=suffix=='.csi',force=True)
        os.replace(tmp,target)
        for staged,destination in indexes:
            os.replace(staged,destination)
        logger.info('Wrote %d records to %s',rows,target)
        return rows
    finally:
        if tmp.exists():
            tmp.unlink()
        for staged,_ in indexes:
            staged.unlink(missing_ok=True)

def get_chrom_rank(chrom: str) -> Tuple[int, Any]:
    """Provides sorting weights for chromosome contigs."""
    c = str(chrom).upper()
    if c.startswith('CHR'):
        c = c[3:]
    if c.isdigit():
        return (0, int(c))
    elif c == 'X':
        return (1, 23)
    elif c == 'Y':
        return (1, 24)
    elif c in ('M', 'MT'):
        return (1, 25)
    else:
        return (2, chrom)


def numbered_candidates(sv_list, header_contigs):
    """Assign anonymous row numbers in exactly the same order in every VCF view."""
    chrom_ranks = {chrom:i for i,chrom in enumerate(sorted(header_contigs,key=get_chrom_rank))}
    missing_chroms = {sv.chrom for sv in sv_list if sv.chrom not in chrom_ranks}
    if missing_chroms:
        raise ValueError('Reference dictionary lacks VCF contigs: '+', '.join(sorted(missing_chroms)))
    sv_list.sort(key=lambda x: (chrom_ranks[x.chrom], x.pos))
    counts = defaultdict(int)
    for candidate in sv_list:
        if candidate.id:
            yield candidate, 0
        else:
            counts[candidate.type] += 1
            yield candidate, counts[candidate.type]


def _write_vcf_body(sv_list, output_path, header_contigs, fasta,view='main',info_level='minimal',record_sink=None,compressed=False):
    """
    Generates a standard VCFv4.2 file, optimizing memory and disk I/O operations.
    Sorts SVs in biological order (chr1-22, X, Y, M).
    """

    try:
        stream = (io.TextIOWrapper(pysam.BGZFile(output_path, 'w'), encoding='utf-8') if compressed
                  else open(output_path, 'w', buffering=10 * 1024 * 1024))
        with stream as f:
            f.write('##fileformat=VCFv4.2\n')
            f.write(f"##fileDate={time.strftime('%Y%m%d')}\n")
            f.write('##source=AsmSV\n')
            f.write(f'##asmsvVersion={__version__}\n')
            f.write(f'##asmsvAnnotationSchema={ANNOTATION_SCHEMA}\n')
            f.write('##asmsvOutputGuide="Main VCF reports events and candidate regions. The default rearrangement VCF reports supported adjacencies and filtered breakend evidence. Count reciprocal BND mates once per junction."\n')
            f.write(f'##asmsvAnnotationProfile={info_level}\n##asmsvView={view}\n')
            f.write(f'##asmsvRecordIdPolicy={RECORD_ID_POLICY}\n')
            f.write('##asmsvEvidenceScope=SELECTED_PATH\n##asmsvAlternativeAssessment=NOT_AVAILABLE\n')
            f.write(f'##asmsvDupSourceSearch={SVConfig.COPY_SOURCE_SEARCH}\n')
            f.write(f'##asmsvGenotyping={SVConfig.GENOTYPING}\n')
            if SVConfig.GENOTYPING != 'presence':
                f.write('##phasing=partial\n')
            if SVConfig.CALLER_PRESET is not None:
                f.write(f'##asmsvPresetSHA256={SVConfig.CALLER_PRESET.fingerprint}\n')
            sorted_contigs = sorted(header_contigs.items(), key=lambda item: get_chrom_rank(item[0]))
            contig_lines = [f'##contig=<ID={name},length={length}>\n' for (name, length) in sorted_contigs]
            f.writelines(contig_lines)
            alt_defs = [('INS', 'Insertion'), ('DEL', 'Deletion'), ('DUP', 'Duplication'), ('INV', 'Inversion'), ('BND', 'Breakend'), ('CPX', 'Complex structural variant; declared GATK-SV-style extension')]
            alt_defs = [item for item in alt_defs if item[0] in ('INS', 'DEL', 'DUP', 'INV', 'BND', 'CPX')]
            alt_lines = [f'##ALT=<ID={t},Description="{desc}">\n' for (t, desc) in alt_defs]
            alt_lines.append('##ALT=<ID=DUP:TANDEM,Description="Direct tandem duplication">\n')
            alt_lines.append('##ALT=<ID=DELINS,Description="Sequence replacement; REF and ALT lengths are separate">\n')
            alt_lines.append('##ALT=<ID=REGION,Description="Candidate region or unverified alignment switch; see FILTER">\n')
            f.writelines(alt_lines)
            info_defs = [('SVTYPE', 1, 'String', 'Type of structural variant (DEL, INS, DUP, INV, BND, TRA, CSV)'), ('SVLEN', 1, 'Integer', 'Signed length difference between REF and ALT alleles; negative for deletions'), ('END', 1, 'Integer', 'End position of the variant on the reference (1-based, inclusive); equals POS for breakends'), ('MATEID', 1, 'String', 'ID of the partner breakend record in a BND pair (VCF 4.2)'), ('SUPPORT_H1', 1, 'Integer', 'Number of supporting assembly read groups from haplotype 1 after cross-haplotype clustering'), ('SUPPORT_H2', 1, 'Integer', 'Number of supporting assembly read groups from haplotype 2 after cross-haplotype clustering'), ('RNAMES', 1, 'String', 'Comma-separated names of assembly reads (query sequences) supporting this variant'), ('SOURCE', 1, 'String', 'Detection layer: backbone (collinear split-read gap), CIGAR (single-segment CIGAR INDEL), CIGAR_MERGED (merged adjacent CIGAR INDELs), CIGAR_EDGE (source CIGAR event recovered outside the scoring view), COMPLEX (branch-cluster within backbone gap), COMPLEX_EDGE (edge branch cluster outside backbone)'), ('CHR2', 1, 'String', 'Chromosome of the mate breakend'), ('POS2', 1, 'Integer', '1-based reference position of the mate breakend'), ('STRANDS', 1, 'String', 'Strand orientations at POS and POS2 (first and second character, each + or -), used to construct the BND ALT allele per VCF 4.2'), ('SUBTYPE', 1, 'String', 'Mechanistic subclass. Linear: DUP:TANDEM, MULTI_DUP:TANDEM, INS_DEL. Inversion-related: INV, INV-INS, INV-DEL, INV-INS-DEL, InvDUP, InvDUP:TANDEM, InvDUP:PROXIMAL, InvDUP:DISP:INTRA. Dispersed duplication: DUP:PROXIMAL, DUP:DISP:INTRA, DUP:DISP:INTER. Other: LOCAL_RETAIN, COMPLEX'), ('DEL_LEN', 1, 'Integer', 'Length in base pairs of reference sequence deleted or replaced at this locus'), ('INS_LEN', 1, 'Integer', 'Length in base pairs of novel sequence inserted at this locus (query-derived)'), ('SEQ', 1, 'String', 'Inserted sequence; known INS sequence is retained in ALT without a length cap; CSV(INS_DEL) sequence is placed in INFO'), ('EVENT', '.', 'String', 'Shared event identifier linking related records from one complex rearrangement on an assembly read (BND pairs, span records, summary); comma-separated if merged across clusters'), ('INV_SPAN', 1, 'Integer', 'Length in base pairs of the inner inverted segment on the reference (inv_end minus inv_start)')]
            retained={'SVTYPE','SVLEN','END','MATEID','SUPPORT_H1','SUPPORT_H2','RNAMES','SOURCE',
                'CHR2','POS2','STRANDS','SUBTYPE','DEL_LEN','INS_LEN','SEQ','EVENT','INV_SPAN'}
            descriptions={
                'SVTYPE':'Variant class; CPX and DELINS are caller extensions; REGION denotes a candidate regional annotation',
                'SVLEN':'Length in bp. CPX and DELINS use the signed net length change of the reported allele model (gain positive, loss negative, balance zero). INV uses the inverted reference span. DEL is negative.',
                'INV_SPAN':'Reference length in bp of the inverted segment before internal edits, excluding flanking edits',
                'SOURCE':'Evidence layer; not a source chromosome or inferred mutational mechanism',
                'SUBTYPE':'Named duplication subtype: DUP:TANDEM dDUP piDUP_FR or piDUP_RF',
                'INS_LEN':'Inserted edit length; not necessarily novel sequence and not the complete duplicated template',
                'DEL_LEN':'Deleted or replaced edit length; added-duplicate edits do not imply source-locus loss',
                'SEQ':'Inserted sequence when represented in INFO; short INS and DELINS use explicit ALT sequence',
                'EVENT':'Canonical structural event identifier; never a claim about mutational chronology'}
            info_defs=[(k,n,t,descriptions.get(k,d)) for k,n,t,d in info_defs if k in retained]
            info_defs=[(k,'.' if k in ('MATEID','RNAMES') else n,t,d) for k,n,t,d in info_defs]
            info_defs.extend([
                ('RIGHT_PADDED',0,'Flag','Literal allele starts at reference cut zero and includes its right padding base'),
                ('CPX_TYPE',1,'String','AsmSV outer structural pattern; internal edits are listed separately; COMPLEX is the unsummarized fallback'),
                ('CPX_COMPONENTS','.','String','Full component-type inventory, including internal edits and repeated types; local frame first then coordinate-sorted edits, DELINS expands to DEL and INS; multisource segments follow target order; not an ALT path'),
                ('CPX_INTERVALS','.','String','Typed reference/source intervals including nested edits: TYPE_chr:start-end; 1-based inclusive; not one-to-one with CPX_COMPONENTS; novel insertion positions and sequences are in components VCF'),
                ('INS_ORIGIN',1,'String','DUPLICATION TEMPLATED or UNKNOWN; origin annotation does not change an original CIGAR INS'),
                ('TEMPLATE_COUNT',1,'Integer','Number of explicitly represented source segments'),
                ('SOURCE_STATES','.','String','Per-template retained-source states in canonical target order'),
                ('ROLE',1,'String','SIMPLE EVENT COMPONENT JUNCTION PROJECTION or REGION; REGION denotes a candidate annotation'),
                ('ATOM_ID','.','String','Stable input evidence identifiers'),
                ('PARENT_EVENT','.','String','Confirmed canonical parent events'),
                ('CONTEXT_ID','.','String','Candidate contexts; do not imply a shared event'),
                ('ANCHOR_SELECTION',1,'String','LOCAL_INVERSION: selected non-backbone alignments validate a closed local inversion frame'),
                ('REGION_ID','.','String','Unresolved-region annotation IDs in companion regions.jsonl; not variant or event IDs'),
                ('RESOLUTION',1,'String','RESOLVED PARTIAL or UNRESOLVED'),
                ('OVERLAP_RESOLUTION',1,'String','Overlap-boundary inference method; LOCAL_AQ uses only shared overlap scores'),
                ('BOUNDARY_STATUS',1,'String','INFERRED: boundaries assigned by overlap recovery; independent of call FILTER'),
                ('TARGET_ANCHOR_DELTA',1,'Integer','Signed original target anchor gap in assembly order before exact target allele normalization; negative values indicate overlapping reference anchors'),
                ('ALLELE_MODEL',1,'String','REPLACEMENT retains both literal alleles for a directional length change; INS_LEN and DEL_LEN describe both sides'),
                ('INDEL_PROJECTION',1,'String','NET_LENGTH denotes a pure net-length representation of a verified two-sided replacement'),
                ('NATIVE_SVTYPE',1,'String','Structural type before projection to the reference indels view'),
                ('PARTIAL_REASON','.', 'String','Reason for PARTIAL; OVERLAP_BOUNDARY_INFERRED denotes a structure dependent on inferred overlap ownership'),
                ('OVERLAP_QUERY_BP',1,'Integer','Sum of original query overlaps in the recovered context'),
                ('OVERLAP_REF_BP',1,'Integer','Sum of reference interval overlaps for the same adjacent block pairs'),
                ('OVERLAP_CUT_SPAN',1,'Integer','Largest span of equal-best query cuts; not a confidence interval'),
                ('DECOMPOSITION',1,'String','SINGLE SEPARABLE COUPLED or UNDETERMINED'),
                ('EVIDENCE_SCOPE',1,'String','Scope of evidence evaluated'),
                ('ALT_ASSESSMENT',1,'String','Whether alternative paths were evaluated'),
                ('SOURCE_SEGMENT_INDEX',1,'Integer','Incoming segment of a two-source parent, numbered from one in forward target order'),
                ('ALLELE_CONTEXT',1,'String','REFERENCE ADDED_DUPLICATE or DUPLICATION_JUNCTION'),
                ('FRAME',1,'String','Geometric structure framework'),
                ('TOPOLOGY',1,'String','DUP when a retained-source duplication topology is confirmed'),
                ('SOURCE_STATE',1,'String','RETAINED, REMOVED (linked observed donor loss), or UNKNOWN'),
                ('SOURCE_CHR',1,'String','Reference chromosome of the source'),
                ('SOURCE_START',1,'Integer','0-based source interval start'),
                ('SOURCE_END',1,'Integer','0-based exclusive source interval end'),
                ('TARGET_CHR',1,'String','Chromosome containing the new target'),
                ('TARGET_POS',1,'Integer','0-based target interbase port'),
                ('DUP_ORIENT',1,'String','DIRECT or INVERTED relative to forward target-reference order'),
                ('SOURCE_ORIENT',1,'String','DIRECT or INVERTED source orientation for templated sequence'),
                ('DUP_MODE',1,'String','TANDEM for a direct repeat junction; ADJACENT for other source-boundary placements; otherwise DISPERSED'),
                ('DUP_NORMALIZATION',1,'String','NONE MICROHOMOLOGY RIGHT_ANCHOR_EXTENSION LEFT_ANCHOR_EXTENSION or INS_ANCHOR_SHIFT'),
                ('JUNCTION_INS_LEN',1,'Integer','Known query insertion between duplicated occurrences; remote origin may remain unknown'),
                ('DUP_TEMPLATE_LEN',1,'Integer','Source interval length in bp before copy-local edits, excluding junction sequence'),
                ('DUP_SEQUENCE_LEN',1,'Integer','Length of the observed affected copy traversal'),
                ('DUP_OCCURRENCE',1,'Integer','Affected occurrence in query order; does not imply mutation chronology'),
                ('NET_LEN',1,'Integer','Signed net change in bp for the reported allele model. Equals SVLEN for CPX and DELINS, zero for a simple inversion'),
                ('SOURCE_SEARCH_SCOPE',1,'String','OFF ADJACENT LOCAL or SELECTED_PATH; does not establish whole-genome source uniqueness'),
                ('SOURCE_ISSUE',1,'String','Unresolved source annotation reason'),
                ('RECHECK_METHOD',1,'String','Sequence recheck method including LOCAL_BIDIRECTIONAL_ALIGNMENT for a filtered INV observation'),
                ('SUPPORT_HAPLOTYPE',1,'String','Input assembly haplotype supporting the local inversion observation; dosage unassessed'),
                ('JUNCTION_SCOPE',1,'String','Main allele evidence in the default rearrangement VCF: EVENT, REGION_ONLY or ALLELE_ONLY'),
                ('EVENT_JUNCTIONS','.','String','JUNCTION_ID values of emitted paired rearrangement breakends directly attributable to this main allele'),
                ('JUNCTION_ID',1,'String','One physical adjacency; BND mates share this identifier')])
            info_defs.extend([
                ('SEQID',1,'String','Content-addressed payload identifier in the companion sequence FASTA'),
                ('RELOCATION_ID','.','String','Sequence-compatible same-haplotype source-deletion/target-insertion relations in events JSONL; not a unique historical mechanism'),
                ('SEQLEN',1,'Integer','Number of bases in the observed insertion payload'),
                ('SEQSHA256',1,'String','SHA256 of the exact payload bytes'),
                ('SEQFILE',1,'String','Companion payload FASTA basename; sequences are not inferred from truth'),
                ('ALLELE_NORMALIZATION',1,'String','Exact equivalent-allele normalization applied in this output view'),
                ('ORIGINAL_POS',1,'Integer','Original internal insertion port before equivalent normalization'),
                ('ORIGINAL_SEQUENCE_SHA256',1,'String','Original payload digest before equivalent rotation')])
            info_defs.append(('BND_INSERTION',1,'String','Known junction sequence in local reference orientation; encoded in BND ALT'))
            info_defs.extend([
                ('CRR_TYPES','.','String','Candidate signals: TRA:INTER source chromosome differs from target, TRA:INTRA source outside target interval on the same chromosome, INV reversed source, DUP reference revisit, INS or DEL gap imbalance, SOURCE_PATH unclassified; not confirmed event types'),
                ('CRR_GROUPS','.','String','Ordered candidate source groups as chrom:start-end:strand:types; 1-based inclusive outer bounds; internal gaps retained in regions JSONL'),
                ('CRR_JUNCTIONS','.','String','Certified OBSERVED junction IDs in companion regions.jsonl; BND VCF IDs are listed there separately'),
                ('CRR_INV_CORE',1,'String','Candidate reversed interval as chrom:start-end (1-based inclusive); the region POS/END describe the original observation'),
                ('CRR_INV_BASIS',1,'String','CLIPPED_PATH_SOURCE_UNRESOLVED: localized reversed member intersects the target with ambiguous flank origin; LOCAL_SEQUENCE_SOURCE_UNTESTED: assembly gap favors local reverse orientation; neither establishes allele genotype or copy origin'),
                ('CRR_STATUS',1,'String','HIGH_QUALITY_ALIGNMENTS only when every branch MEMBER block has known MAPQ >=59; MAPQ 255 is unknown; not structural validation'),
                ('CRR_BRANCH_MIN_MAPQ',1,'Integer','Minimum MAPQ of all branch MEMBER blocks; absent if empty or any MAPQ is unknown; excludes target anchors'),
                ('CRR_REASON_CATEGORIES','.','String','Broad unresolved-evidence categories shared with region annotations'),
                ('CRR_BASIS',1,'String','Observed conflict underlying an additional region annotation; QUERY_OWNERSHIP_CONFLICT does not imply a retry was attempted'),
                ('CRR_BOUNDARY',1,'String','LOCALIZED proposed boundaries, UNRESOLVED failed localization, or NOT_ATTEMPTED annotation-only scope; none asserts a resolved structure'),
                ('CRR_MIN_MAPQ',1,'Integer','Minimum MAPQ across target anchors and branch blocks in the failed retry'),
                ('CRR_REASONS','.','String','Observed context and unretained-transition issues plus existing template rejection details; retry scope is not a failure reason'),
                ('CRR_TARGET_GAP_BP',1,'Integer','Signed target reference gap after proposed clipping; negative denotes overlap; not a confirmed deletion length'),
                ('CRR_UNASSIGNED_QUERY_BP',1,'Integer','Sum of SV-sized query gaps suggesting inserted sequence in the proposed path; not a confirmed novel insertion length'),
                ('CRR_HAPLOTYPE',1,'String','Input haplotype of the region observation; not a genotype')])
            info_defs.extend([('QUERY_START',1,'Integer','0-based assembly support start'),('QUERY_END',1,'Integer','0-based exclusive assembly support end')])
            info_defs=[item for item in info_defs if item[0] not in ('SEQ','SEQID','SEQLEN','SEQFILE','SEQSHA256')]
            info_defs.extend([('SOURCE_SIMILARITY',1,'Float','Global edit similarity of incoming sequence and independently observed donor loss'),('IMPRECISE',0,'Flag','Breakpoints are uncertain: tied interchromosomal cuts or unverified junctions of a local inversion candidate'),
                              ('BOUNDARY_METHOD',1,'String','Evidence supporting this adjacency'),
                              ('SWITCH_LOCI',2,'String','Flanking alignment boundaries in assembly order as chrom:1-based-base:R/L; R/L denotes the right/left edge of the retained reference segment; adjacency unverified'),
                              ('SWITCH_REASON',1,'String','Reason a selected-path interchromosomal transition could not establish a paired junction'),
                              ('BREAKEND_SIDE',1,'String','Right or left edge of the retained reference segment at an independently supported single breakend'),
                              ('EDGE_CLASS',1,'String','Rearrangement adjacency or local allele projection')])

            info_defs = header_definitions(info_defs, info_level, view)
            info_lines = [f'##INFO=<ID={i_id},Number={i_num},Type={i_type},Description="{i_desc}">\n' for (i_id, i_num, i_type, i_desc) in info_defs]
            f.writelines(info_lines)
            filter_defs = [('PASS', 'All filters passed'), ('OVERSIZE', 'Variant exceeds its configured size policy: duplication --max-sv or INS/DEL --max-indel-size')]
            filter_defs = [item for item in filter_defs if item[0] in ('PASS', 'OVERSIZE')]
            for (fid, fdesc) in filter_defs:
                f.write(f'##FILTER=<ID={fid},Description="{fdesc}">\n')
            f.write('##FILTER=<ID=PARTIAL,Description="Incomplete structure or dependence on inferred overlap boundaries; see PARTIAL_REASON and linked structural evidence">\n')
            f.write(f'##FILTER=<ID={INV_JUNCTION_FILTER},Description="Local sequence favors inversion; the two allele junctions have not been independently established">\n')
            f.write('##FILTER=<ID=UNVERIFIED_SWITCH,Description="Selected alignments switch chromosome; neither breakend independently established; no asserted adjacency">\n')
            f.write('##FILTER=<ID=SINGLE_BREAKEND,Description="Local breakend corroborated by another assembly contig; mate for this observation unknown">\n')
            f.write('##FILTER=<ID=CRR,Description="Candidate rearrangement region from loose source grouping; annotation only; excluded from independent variant counts">\n')
            f.write('##FORMAT=<ID=GT,Number=1,Type=String,Description="Genotype; phased alleles follow Hap1 then Hap2 within PS; a missing allele is not reference">\n')
            if SVConfig.GENOTYPING != 'presence':
                f.write('##FORMAT=<ID=PS,Number=1,Type=Integer,Description="Chromosome-local phase set supported by one physical Hap1/Hap2 contig pair">\n')
                f.write('##FORMAT=<ID=FT,Number=1,Type=String,Description="Genotype evidence filter: NO_REFERENCE_SUPPORT, AMBIGUOUS_COVERAGE, NONREFERENCE_COMPONENT, or NO_ALT_SUPPORT; assembly mode retains dosage estimates">\n')
            f.write('#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\t'+SVConfig.SAMPLE_NAME+'\n')
            type_counter_all = defaultdict(int)
            emitted_ids = set()

            def record_generator():
                for sv, current_type_idx in numbered_candidates(sv_list, header_contigs):
                    try:
                        raw_record = sv.to_vcf_record(current_type_idx, alt_allele=True, reference=fasta)
                        record_tuple = scope_record_ids(raw_record, view)
                        if record_tuple[2] in emitted_ids:
                            raise ValueError('Duplicate VCF record ID in '+view+': '+record_tuple[2])
                        emitted_ids.add(record_tuple[2])
                        if record_sink is not None:
                            record_sink(record_evidence(sv,record_tuple,view,raw_record[2]))
                        record_tuple = compact_record(record_tuple, view, info_level)
                        type_counter_all[sv.type] += 1
                        yield ('\t'.join(map(str, record_tuple)) + '\n')
                    except Exception as e:
                        logger.error(f'Writing VCF record failed for SV at {sv.chrom}:{sv.pos} | Error: {e}')
                        raise
            f.writelines(record_generator())
        logger.info(f'Record counts by type: {dict(type_counter_all)}')
    except IOError as e:
        logger.error(f"Failed to open or write to output VCF file '{output_path}': {e}")
        raise
