"""Contig tasks: alignment support, global DP, backbone and structure detection."""
from collections import Counter
from concurrent.futures import ProcessPoolExecutor, wait, FIRST_COMPLETED
from dataclasses import asdict
import hashlib
import json
import multiprocessing
import os
import time
from pathlib import Path
from asmsv_next.alignment import AlignedSegment
from asmsv_next.config import SVConfig
from asmsv_next.dp import solve_path,select_backbone,edge_terms
from asmsv_next.input_io import bam_groups,fasta_handle
from asmsv_next.runtime import abort_pool,worker_lifetime
from asmsv_next.structures import filter_candidates_by_mask
from asmsv_next.sequence_transport import SequenceTransport


def initialize_worker(config,parent_pid):
    worker_lifetime(parent_pid)
    for key,value in config.items():
        setattr(SVConfig,key,value)


def describe(block):
    return dict(query=[block.qs,block.qe],reference=[block.ref_name,block.ref_start,block.ref_end,block.strand],
        mapq=block.mapq,mapq_factor=block.mapq_factor,
        E_effective=block.as_score,
        summary=asdict(block.summary),rejection_reasons=block.rejection_reasons,
        quality_flags=block.quality_flags,reward_rescued=block.reward_rescued,
        alignment_id=block.score_root.raw.alignment_id,
        source_query=[block.score_root.raw.qs,block.score_root.raw.qe],
        difference_source=block.score_root.difference_source,
        source=asdict(block.score_root.raw.source))


def call_contig(name,records,sequence,length,haplotype,trace_dir=None):
    try:
        return _call_contig_body(name,records,sequence,length,haplotype,trace_dir)
    finally:
        sequence.close_shared()


def _call_contig_body(name,records,sequence,length,haplotype,trace_dir=None):
    t0=time.perf_counter()
    cpu0=time.process_time()
    reference=fasta_handle(SVConfig.REFERENCE_FASTA) if SVConfig.REFERENCE_FASTA else None
    originals=[] if trace_dir else None
    valid=[]
    difference_sources=Counter()
    reasons=Counter()
    for record in records:
        block=AlignedSegment(record)
        difference_sources[block.score_root.difference_source]+=1
        reasons.update(block.rejection_reasons)
        if block.is_valid:
            valid.append(block)
        if trace_dir:
            originals.append(block)
    input_count,eligible_count=len(records),len(valid)
    t1=time.perf_counter()
    result=solve_path(valid,length)
    chain=list(result.blocks)
    t2=time.perf_counter()
    indices,strand=select_backbone(chain,length)
    t3=time.perf_counter()
    selected_roots={b.score_root.raw.alignment_id for b in chain}
    # A single same-chromosome branch can now be proposed as the incoming
    # source. Retain competing placements for its sequence and flanks too.
    check_sources = len(chain) > len(indices) or len({b.ref_name for b in chain}) > 1
    alternatives = tuple(b for b in valid if b.score_root.raw.alignment_id not in selected_roots) if check_sources else ()
    del valid
    structural=None
    from asmsv_next.structural_detection import detect_structures
    structural=detect_structures(chain,strand,indices,name,sequence,reference,haplotype,alternatives=alternatives)
    calls=structural.calls+structural.projections
    cigar_seconds=structural.cigar_seconds
    t4=time.perf_counter()-cigar_seconds
    stats=dict(haplotype=haplotype,query=name,length=length,input_blocks=input_count,eligible_blocks=eligible_count,
        chain_blocks=len(chain),backbone_blocks=len(indices),branch_blocks=len(chain)-len(indices),
        candidates=len(calls),dp_score=result.score,evaluated_predecessors=result.evaluated_predecessors,
        tied=result.tied,rejections=dict(reasons),query_sequence='FASTA' if sequence.fasta_path else 'BAM')
    stats['difference_sources']=dict(difference_sources)
    stats['sequence_backend']='SHARED' if sequence.shared_name else 'FASTA' if sequence.fasta_path else 'COPY'
    # Retain the historical "aq" timing key for run-manifest compatibility.
    stats['stage_seconds']=dict(aq=t1-t0,global_dp=t2-t1,backbone_dp=t3-t2,
        split_detection=t4-t3-structural.region_seconds-structural.overlap_seconds-structural.open_inversion_seconds,cigar_detection=cigar_seconds,
        overlap_resolution=structural.overlap_seconds,open_inversion=structural.open_inversion_seconds,
        region_annotation=structural.region_seconds)
    if structural:
        stats.update(cigar_scans=structural.cigar_scans,structure_contexts=len(structural.contexts),
            recovered_open_inversions=len(structural.local_frames),
            resolved_cpx=sum(c.type=='CPX' for c in calls),
            unresolved_contexts=sum(c['resolution']!='RESOLVED' for c in structural.contexts),
            unresolved_regions=len(structural.regions))
        if SVConfig.STRUCTURE_DIR:
            key=hashlib.sha256((haplotype+'\0'+name).encode()).hexdigest()[:20]
            from asmsv_next.genotype_evidence import contig_evidence
            evidence_started=time.perf_counter()
            genotyping=contig_evidence(structural.effective_chain,structural.reference_backbone,name) if SVConfig.GENOTYPING!='presence' else {}
            stats['stage_seconds']['genotype_evidence']=time.perf_counter()-evidence_started
            spool_started=time.perf_counter()
            data = dict(query=name, haplotype=haplotype, contexts=structural.contexts,
                        atoms=structural.atoms, regions=structural.regions)
            if SVConfig.GENOTYPING != 'presence':
                stats['_genotyping'] = genotyping
            if SVConfig.DETAILED_EVIDENCE:
                data.update(schema='asmsv-structure-v2', region_schema='asmsv-regions-v1',
                    blocks=[dict(index=i,alignment_id=b.score_root.raw.alignment_id,query=[b.qs,b.qe],
                        reference=[b.ref_name,b.ref_start,b.ref_end,b.strand]) for i,b in enumerate(chain)],
                    backbone_indices=sorted(indices), events=structural.events, genotyping=genotyping)
                if structural.open_inversion_audits:
                    data['open_inversion_recovery']=structural.open_inversion_audits
                    data['reference_backbone_indices']=structural.reference_backbone
                if structural.overlap_audits:
                    data['overlap_resolution']=structural.overlap_audits
                    data['detection_views']=[dict(index=i,alignment_id=b.score_root.raw.alignment_id,query=[b.qs,b.qe],
                        reference=[b.ref_name,b.ref_start,b.ref_end,b.strand]) for i,b in enumerate(structural.effective_chain)
                        if (b.qs,b.qe)!=(chain[i].qs,chain[i].qe)]
                if SVConfig.GENOTYPING=='presence':
                    data['genotyping_disabled']=True
            target=Path(SVConfig.STRUCTURE_DIR,f'{haplotype}_{key}.json')
            tmp=target.with_suffix('.tmp')
            tmp.write_text(json.dumps(data,ensure_ascii=False,allow_nan=False)+'\n')
            os.replace(tmp,target)
            stats['stage_seconds']['evidence_spool']=time.perf_counter()-spool_started
    if trace_dir:
        trace_started=time.perf_counter()
        key=hashlib.sha256((haplotype+'\0'+name).encode()).hexdigest()[:20]
        data=dict(stats={k:v for k,v in stats.items() if k!='_genotyping'},preset=SVConfig.CALLER_PRESET.to_dict(),raw_blocks=[describe(b) for b in originals],blocks=[describe(b) for b in originals],
            chain=[describe(b) for b in chain],backbone_indices=sorted(indices),
            transitions=[dict(left=a.score_root.raw.alignment_id,right=b.score_root.raw.alignment_id,
                terms=edge_terms(a,b)) for a,b in zip(chain,chain[1:])],
            candidates=[dict(type=c.type,chrom=c.chrom,pos=c.pos,end=c.end,length=c.sv_len,
                query_interval=[c.q_start,c.q_end] if c.q_start or c.q_end else None,
                reference_gap=c.reference_gap,
                source=c.info.get('SOURCE'),subtype=c.info.get('SUBTYPE')) for c in calls])
        if structural.open_inversion_audits:
            data['open_inversion_recovery']=structural.open_inversion_audits
            data['reference_backbone_indices']=structural.reference_backbone
        Path(trace_dir,f'{haplotype}_{key}.json').write_text(json.dumps(data,ensure_ascii=False,indent=2,allow_nan=False)+'\n')
        stats['stage_seconds']['trace_write']=time.perf_counter()-trace_started
    stats['worker_wall_seconds']=time.perf_counter()-t0
    stats['worker_cpu_seconds']=time.process_time()-cpu0
    return calls,stats


def run_haplotypes(inputs, workers, mask=None, trace_dir=None, runtime_stats=None):
    """Use one bounded pool across inputs so the next haplotype can fill free workers."""
    inputs = tuple(inputs)
    runtime = runtime_stats if runtime_stats is not None else {}
    config = {k:v for k,v in vars(SVConfig).items() if k.isupper()}
    transport = SequenceTransport(SVConfig.SEQUENCE_TRANSPORT)
    calls = {label: [] for _,label,_ in inputs}
    summaries = {label: [] for _,label,_ in inputs}
    starts = {}
    pending = {}
    pool = ProcessPoolExecutor(max_workers=workers,mp_context=multiprocessing.get_context('spawn'),
                               initializer=initialize_worker,initargs=(config,os.getpid()))

    def drain():
        wait_started = time.perf_counter()
        done,_ = wait(pending,return_when=FIRST_COMPLETED)
        # Attribute a wait to the first completed input, never to both inputs.
        label = pending[next(iter(done))][0]
        runtime[label]['wait_seconds'] += time.perf_counter()-wait_started
        for future in done:
            label,shared_name = pending.pop(future)
            collect_started = time.perf_counter()
            try:
                result,stats = future.result()
                calls[label].extend(result)
                summaries[label].append(stats)
            finally:
                transport.release(shared_name)
            runtime[label]['collect_seconds'] += time.perf_counter()-collect_started
            runtime[label]['elapsed_seconds'] = time.perf_counter()-starts[label]

    try:
        for path,label,query_fasta in inputs:
            starts[label] = time.perf_counter()
            timing = runtime.setdefault(label,{})
            timing.update(read_prepare_seconds=0.,submit_seconds=0.,wait_seconds=0.,collect_seconds=0.,elapsed_seconds=0.)
            payloads = iter(bam_groups(path,label,query_fasta,sequence_transform=transport.prepare))
            while True:
                read_started = time.perf_counter()
                try:
                    payload = next(payloads)
                except StopIteration:
                    timing['read_prepare_seconds'] += time.perf_counter()-read_started
                    break
                timing['read_prepare_seconds'] += time.perf_counter()-read_started
                started = time.perf_counter()
                future = pool.submit(call_contig,*payload,trace_dir)
                pending[future] = (label,payload[2].shared_name)
                del payload
                timing['submit_seconds'] += time.perf_counter()-started
                # With a FASTA-backed query only a small extra task is queued;
                # large BAM-only sequences keep the original pending limit.
                if len(pending) >= workers + bool(query_fasta and workers>1):
                    drain()
        while pending:
            drain()
    except BaseException:
        abort_pool(pool,pending)
        raise
    finally:
        pool.shutdown(wait=True)
        transport.close()
    results = []
    for _,label,_ in inputs:
        started = time.perf_counter()
        items = calls[label]
        items.sort(key=lambda c:(tuple(sorted(c.read_names)),c.chrom,c.pos,c.type,c.sv_len,c.end,c.id))
        if mask and mask.is_active:
            items = filter_candidates_by_mask(items,mask)
        runtime[label]['sort_filter_seconds'] = time.perf_counter()-started
        results.append((items,sorted(summaries[label],key=lambda x:x['query'])))
    return results


def run_haplotype(path,label,workers,mask=None,query_fasta=None,trace_dir=None,runtime_stats=None):
    runtime = {label:runtime_stats} if runtime_stats is not None else {}
    return run_haplotypes([(path,label,query_fasta)],workers,mask,trace_dir,runtime)[0]
