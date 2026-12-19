"""Opt-in local ownership recovery before finite branch-template matching.

The selected DP path is unchanged. Only detection views are clipped; immutable
alignment roots and all equal-score cut intervals remain available for audit.
This is a candidate-generating model, not a proof of breakpoint uniqueness.
"""
import math
import time

from asmsv_next.config import SVConfig
from asmsv_next.constants import MAPQ_FULL_WEIGHT_MIN
from asmsv_next.sequence_check import MAX_LINEAR_BASES, reverse_complement


def local_aq(block, start, end):
    # No per-slice epsilon floor: that would reward creating extra slices.
    if start == end:
        return 0.0
    return block.score_root.index.score(start, end).node_reward * block.mapq_factor


def cut_intervals(a, b, k):
    from asmsv_next.structural_detection import mapped_parts
    lo, hi = b.qs, a.qe
    left = [(max(lo, s+k), min(hi, e)) for s, e, _, _ in mapped_parts(a, exact=True) if e-s >= k]
    right = [(max(lo, s), min(hi, e-k)) for s, e, _, _ in mapped_parts(b, exact=True) if e-s >= k]
    left = [p for p in left if p[0] <= p[1]]
    right = [p for p in right if p[0] <= p[1]]
    i = j = 0
    result = []
    while i < len(left) and j < len(right):
        start, end = max(left[i][0], right[j][0]), min(left[i][1], right[j][1])
        if start <= end:
            result.append((start, end))
        if left[i][1] < right[j][1]:
            i += 1
        else:
            j += 1
    return result


def choose_cut(a, b, k):
    lo, hi = b.qs, a.qe
    if not a.qs <= lo < hi <= b.qe:
        return None, 'NESTED_QUERY_INTERVALS'
    if hi-lo > MAX_LINEAR_BASES:
        return None, 'OVERLAP_BUDGET'
    intervals = cut_intervals(a, b, k)
    if not intervals:
        return None, 'NO_EXACT_CUT_ANCHORS'
    if len(intervals) > SVConfig.SEED_MAX_BLOCKS:
        return None, 'CUT_INTERVAL_BUDGET'
    def score(c):
        return local_aq(a, lo, c) + local_aq(b, c, hi)
    scored = []
    for start, end in intervals:
        # Zero-query CIGAR deletions can change the score at a run boundary.
        # Evaluate endpoints separately from the exact-match interior.
        scored.append((start, start, score(start)))
        if end > start:
            scored.append((end, end, score(end)))
        if end-start > 1:
            x, y = start+1, end-1
            sx, sy = score(x), score(y)
            if not math.isclose(sx, sy, abs_tol=1e-5, rel_tol=0):
                return None, 'NONCONSTANT_EXACT_INTERVAL'
            scored.append((x, y, sx))
    if not all(math.isfinite(v) for _, _, v in scored):
        return None, 'UNKNOWN_LOCAL_SCORE'
    best = max(v for _, _, v in scored)
    maxima = []
    for start, end, value in sorted(scored):
        if not math.isclose(value, best, abs_tol=1e-5, rel_tol=0):
            continue
        if maxima and start <= maxima[-1][1]+1:
            maxima[-1][1] = max(maxima[-1][1], end)
        else:
            maxima.append([start, end])
    # The denominator is the SAME shared query interval for both blocks.
    rho_a = local_aq(a, lo, hi)/(hi-lo)
    rho_b = local_aq(b, lo, hi)/(hi-lo)
    cut = maxima[-1][1] if rho_a > rho_b else maxima[0][0]
    return dict(query_overlap=[lo, hi], overlap_bp=hi-lo,
                left_AQ_per_overlap_base=rho_a, right_AQ_per_overlap_base=rho_b,
                cut=cut, best_score=best, best_cut_intervals=maxima,
                best_cut_span=maxima[-1][1]-maxima[0][0],
                best_cut_count=sum(y-x+1 for x, y in maxima),
                tie_policy='HIGHER_OVERLAP_DENSITY_THEN_LEFTMOST'), None


def exact_anchor(block, start, end, sequence, reference):
    from asmsv_next.structural_detection import mapped_parts
    parts = list(mapped_parts(block, (start, end), exact=True))
    if len(parts) != 1 or parts[0][:2] != (start, end):
        return False
    _, _, rs, re = parts[0]
    try:
        ref = reference.fetch(block.ref_name, rs, re).upper()
    except (KeyError, ValueError):
        return False
    if block.strand == '-':
        ref = reverse_complement(ref)
    query = sequence[start:end].upper()
    return len(query) == end-start and set(query) <= set('ACGT') and query == ref


def inversion_sequence_check(block, anchor_strand, sequence, reference):
    """Reject a no-inversion interpretation that is equally good or better."""
    import edlib
    if max(block.qe-block.qs, block.ref_end-block.ref_start) > MAX_LINEAR_BASES:
        return dict(accepted=False, reason='SEQUENCE_BUDGET')
    query = sequence[block.qs:block.qe].upper()
    ref = reference.fetch(block.ref_name, block.ref_start, block.ref_end).upper()
    if max(len(query), len(ref)) > MAX_LINEAR_BASES:
        return dict(accepted=False, reason='SEQUENCE_BUDGET')
    if not query or not ref or not set(query+ref) <= set('ACGT'):
        return dict(accepted=False, reason='UNKNOWN_BASES')
    inverse = ref if block.strand == '+' else reverse_complement(ref)
    forward = ref if anchor_strand == '+' else reverse_complement(ref)
    # The retained alignment provides an upper bound, avoiding an unbounded
    # alignment against unrelated sequences. M (unknown differences) is not
    # used for rescue: only resolved EQX evidence is accepted below.
    bound = sum(n for op, n in block.cigar if op in (1, 2, 8))
    d_inv = edlib.align(query, inverse, mode='NW', task='distance', k=bound)['editDistance']
    if d_inv < 0:
        return dict(accepted=False, reason='CIGAR_SEQUENCE_DISAGREEMENT', edit_bound=bound)
    d_forward = edlib.align(query, forward, mode='NW', task='distance', k=d_inv)['editDistance']
    return dict(accepted=d_forward < 0, reason='INVERSE_BETTER' if d_forward < 0 else 'REFERENCE_EQUIVALENT_OR_BETTER',
                inverse_edit_distance=d_inv, forward_edit_distance=d_forward,
                forward_distance_limit=d_inv, negative_distance_means='GREATER_THAN_LIMIT')


def exact_unchanged_window(blocks, sequence, reference):
    """Cheap no-change veto for annotation-only routes; never run an aligner.

    Compare the entire anchored window, not a truth-selected inner slice.
    Failure to establish equality is uncertainty, not proof of an SV.
    """
    from asmsv_next.structural_detection import map_port
    a, c = blocks[0], blocks[-1]
    q0, q1 = a.qs, c.qe
    r0, r1 = map_port(a, q0), map_port(c, q1)
    if (r0 is None or r1 is None or not 0 < q1-q0 <= MAX_LINEAR_BASES
            or (1 if a.strand == '+' else -1)*(r1-r0) != q1-q0
            or any(x.qs < q0 or x.qe > q1 for x in blocks)):
        return False
    observed = sequence[q0:q1].upper()
    original = reference.fetch(a.ref_name, min(r0,r1), max(r0,r1)).upper()
    if a.strand == '-':
        original = reverse_complement(original)
    return set(observed) <= set('ACGT') and observed == original


def recover_chain(chain, strand, backbone, name, sequence, reference, haplotype):
    from asmsv_next.structural_detection import Detector, map_port
    views = list(chain)
    audits = []
    if reference is None or sequence is None:
        return views, audits
    k = SVConfig.CALLER_PRESET.aq.min_anchor
    for left, right in zip(sorted(backbone), sorted(backbone)[1:]):
        if right <= left+1:
            continue
        members=list(range(left+1,right))
        indices=[left]+members+[right]
        blocks=[views[i] for i in indices]
        a,c=blocks[0],blocks[-1]
        if not any(x.qe>y.qs for x,y in zip(blocks,blocks[1:])):
            continue
        # Keep the previous exact-homology normalization when it already works.
        probe = Detector(blocks, strand, [0,len(blocks)-1], name, sequence, reference, haplotype)
        context = {'issues': []}
        probe.normalized_members(0,len(blocks)-1,list(range(1,len(blocks)-1)),context)
        if 'QUERY_OWNERSHIP_CONFLICT' not in context['issues']:
            continue
        # Use the ordinary template/separator flow first. A conflict in a
        # hypothetical unsplit window must not override resolved subcontexts.
        # This probe only asks whether the ordinary local flow stops at query
        # ownership. Reuse its local index; constructing a whole-contig source
        # index for every preliminary probe is unnecessary. The actual retry
        # below still uses the complete chain for source-retention checks.
        ordinary = probe
        ordinary.check_source_paths=False
        ordinary.branch(0, len(blocks)-1, list(range(1, len(blocks)-1)))
        if not any('QUERY_OWNERSHIP_CONFLICT' in c['issues'] and c['resolution'] != 'RESOLVED'
                   for c in ordinary.contexts):
            continue
        audit = dict(left_backbone=left,right_backbone=right,member_block_indices=members,
                     original_query=[[x.qs,x.qe] for x in blocks],original_MAPQ=[x.mapq for x in blocks],
                     original_reference=[[x.ref_name,x.ref_start,x.ref_end,x.strand] for x in blocks],
                     pairs=[],accepted=False, high_quality=False,
                     initial_issues=sorted({i for c in ordinary.contexts for i in c['issues']}))
        audit['recovery_scope'] = 'INV_ONLY' if SVConfig.OVERLAP_RESOLUTION == 'inv-only' else 'ALL_TEMPLATES'
        audits.append(audit)
        started = time.perf_counter()
        try:
            # Existing full-weight MAPQ threshold. MAPQ alone is never proof.
            if any(x.mapq < MAPQ_FULL_WEIGHT_MIN or x.mapq == 255 for x in blocks):
                audit['reason'] = 'LOW_OR_UNKNOWN_MAPQ'
                continue
            # This flag authorizes annotation only, never a successful call.
            audit['high_quality'] = all(x.summary.positional and x.summary.has_evaluated_bases for x in blocks)
            audit['minimum_MAPQ'] = min(x.mapq for x in blocks)
            if len(members)>SVConfig.SEED_MAX_BLOCKS:
                audit['reason']='MEMBER_BUDGET'
                continue
            if a.ref_name!=c.ref_name or a.strand!=c.strand:
                audit['reason']='INCOMPATIBLE_TARGET_ANCHORS'
                continue
            if any(any(run.op == 0 for run in x.score_root.index.local_runs(x.qs, x.qe)) for x in blocks):
                audit['reason'] = 'UNRESOLVED_MATCH_DIFFERENCES'
                continue
            if SVConfig.OVERLAP_RESOLUTION == 'inv-only' and not all(
                    x.ref_name == a.ref_name and x.strand != a.strand for x in blocks[1:-1]):
                # Scope is declared by alignment geometry, never by truth or
                # a favorable benchmark match. No cuts or full sequence search.
                audit['annotation_only'] = True
                if exact_unchanged_window(blocks, sequence, reference):
                    audit['reason'] = 'REFERENCE_IDENTICAL_COMPLETE_WINDOW'
                    continue
                audit['recovery_action'] = 'NOT_ATTEMPTED_NON_INV_GEOMETRY'
                audit['reason'] = 'QUERY_OWNERSHIP_CONFLICT'
                continue
            ranges = [[x.qs,x.qe] for x in blocks]
            for j,(x,y) in enumerate(zip(blocks,blocks[1:])):
                if x.qe <= y.qs:
                    continue
                # Preserve the existing normalization of a shared exact
                # occurrence. Only a genuine ownership conflict needs AQ.
                if probe.exact_overlap(x,y,y.qs,x.qe):
                    ranges[j+1][0]=x.qe
                    continue
                pair, reason = choose_cut(x, y, k)
                if reason:
                    audit['reason'] = reason
                    break
                pair['left_block_index']=indices[j]
                pair['right_block_index']=indices[j+1]
                pair['reference_overlap_bp'] = max(0,min(x.ref_end,y.ref_end)-max(x.ref_start,y.ref_start)) if x.ref_name==y.ref_name else 0
                audit['pairs'].append(pair)
                cut = pair['cut']
                if not (exact_anchor(x, cut-k, cut, sequence, reference) and exact_anchor(y, cut, cut+k, sequence, reference)):
                    audit['reason'] = 'ANCHOR_SEQUENCE_DISAGREEMENT'
                    break
                ranges[j][1] = cut
                ranges[j+1][0] = cut
            if audit.get('reason'):
                continue
            if any(e-s < k for s,e in ranges):
                audit['reason'] = 'INSUFFICIENT_RETAINED_SEQUENCE'
                continue
            clipped = [x.split_at_query_coords(s,e) for x,(s,e) in zip(blocks,ranges)]
            if not all(clipped):
                audit['reason'] = 'INVALID_CLIPPED_VIEW'
                continue
            audit.update(boundary_localized=True,
                         proposed_query=[[x.qs, x.qe] for x in clipped],
                         proposed_reference=[[x.ref_name, x.ref_start, x.ref_end, x.strand] for x in clipped])
            # A generic no-SV veto also protects non-inversion templates.
            # The allowance comes only from mismatches and sub-report-size
            # indels on retained branch pieces, never from the overlap length.
            q0,q1=clipped[0].qe,clipped[-1].qs
            r0,r1=map_port(clipped[0],q0),map_port(clipped[-1],q1)
            if r0 is None or r1 is None or q1<q0:
                audit['reason']='UNMAPPED_TARGET_PORT'
                continue
            audit['proposed_target_ports'] = [r0, r1]
            if max(q1-q0,abs(r1-r0))>MAX_LINEAR_BASES:
                audit['reason']='SEQUENCE_BUDGET'
                continue
            sigma=1 if a.strand=='+' else -1
            if sigma*(r1-r0)>=0:
                import edlib
                observed=sequence[q0:q1].upper()
                unchanged=reference.fetch(a.ref_name,min(r0,r1),max(r0,r1)).upper()
                if a.strand=='-':
                    unchanged=reverse_complement(unchanged)
                if not set(observed+unchanged)<=set('ACGT'):
                    audit['reason']='UNKNOWN_BASES'
                    continue
                bound=sum(n for x in clipped[1:-1] for op,n in x.cigar if op==8 or op in (1,2) and n<SVConfig.MIN_SV_SIZE)
                distance=edlib.align(observed,unchanged,mode='NW',task='distance',k=bound)['editDistance']
                audit['reference_equivalence_check']=dict(edit_allowance=bound,edit_distance=distance,negative_means='GREATER_THAN_ALLOWANCE')
                # edlib may return the exact distance for an empty string even
                # when it exceeds k, instead of the usual -1 sentinel.
                if 0<=distance<=bound:
                    audit['reason']='REFERENCE_EQUIVALENT_WITHIN_SMALL_EDIT_ALLOWANCE'
                    continue
            # Keep all backbone source coverage: DUP retention can be supported
            # by a different selected block, not just the two local anchors.
            trial_chain=list(views)
            for i,x in zip(indices,clipped):
                trial_chain[i]=x
            trial=Detector(trial_chain,strand,backbone,name,sequence,reference,haplotype)
            trial.check_source_paths=False
            trial.branch(left,right,members)
            structural_atoms=[x for x in trial.atoms.values() if x.candidate.info.get('INS_ORIGIN')=='TEMPLATED']
            audit['template_types']=sorted({p.type for p in trial.parents}|{x.candidate.type for x in structural_atoms})
            audit['template_frames']=sorted({ctx['frame'] for ctx in trial.contexts})
            if SVConfig.OVERLAP_RESOLUTION == 'inv-only' and (
                    structural_atoms or any(p.info.get('FRAME') != 'INV' for p in trial.parents)):
                audit['reason'] = 'NON_INV_TEMPLATE_CRR_ONLY'
                audit['template_issues'] = sorted({i for ctx in trial.contexts for i in ctx['issues']})
                continue
            if (not (trial.parents or structural_atoms) or
                    any(ctx['resolution']!='RESOLVED' for ctx in trial.contexts)):
                audit['reason'] = 'EXISTING_TEMPLATE_REJECTED'
                audit['template_issues'] = sorted({i for ctx in trial.contexts for i in ctx['issues']})
                continue
            if len(members)==1 and any(p.info.get('FRAME')=='INV' for p in trial.parents):
                audit['sequence_check']=inversion_sequence_check(clipped[1],a.strand,sequence,reference)
                if not audit['sequence_check']['accepted']:
                    audit['reason']=audit['sequence_check']['reason']
                    continue
            for i, block in zip(indices, clipped):
                views[i] = block
            audit.update(accepted=True, reason='STRUCTURE_TEMPLATE_CANDIDATE', effective_query=[[x.qs,x.qe] for x in clipped],
                         effective_reference=[[x.ref_name, x.ref_start, x.ref_end, x.strand] for x in clipped])
        finally:
            audit['seconds'] = time.perf_counter()-started
    return views, audits


def annotate_candidates(detector):
    """Accept template-checked CPX calls while retaining inferred-boundary audits."""
    for audit in getattr(detector, 'overlap_audits', []):
        if not audit['accepted']:
            continue
        contexts=[c for c in detector.contexts if c['left_backbone'] is not None and c['right_backbone'] is not None
                  and audit['left_backbone']<=c['left_backbone']<c['right_backbone']<=audit['right_backbone']]
        # Adjacent contexts can share backbone blocks. Full detection must
        # still accept each trial after every proposed cut is in place.
        audit['final_template_accepted']=bool(contexts) and all(c['resolution']=='RESOLVED' for c in contexts)
        if not audit['final_template_accepted']:
            continue
        info = dict(OVERLAP_RESOLUTION='LOCAL_AQ',
                    OVERLAP_QUERY_BP=sum(p['overlap_bp'] for p in audit['pairs']),
                    OVERLAP_REF_BP=sum(p['reference_overlap_bp'] for p in audit['pairs']),
                    OVERLAP_CUT_SPAN=max(p['best_cut_span'] for p in audit['pairs']),
                    BOUNDARY_STATUS='INFERRED')
        for ctx in contexts:
            cid = ctx['context_id']
            parents=[p for p in detector.parents if cid in str(p.info.get('CONTEXT_ID','')).split(',')]
            accepted_cpx=bool(parents) and all(p.type=='CPX' for p in parents)
            # Region/context PARTIAL retains uncertainty in boundary evidence;
            # it is not the FILTER of a template-accepted composite allele.
            ctx.update(resolution='PARTIAL', overlap_resolution=audit, evidence_scope='LOCAL_AQ_BOUNDARY_MODEL')
            ctx.update(template_resolution='RESOLVED',boundary_status='INFERRED',
                       call_filter='PASS' if accepted_cpx else 'PARTIAL')
            ctx['issues'] = sorted(set(ctx['issues']+['OVERLAP_BOUNDARY_INFERRED']))
            call_info=dict(info,RESOLUTION='RESOLVED' if accepted_cpx else 'PARTIAL')
            if ctx['frame']=='TEMPLATED_INSERTION':
                ctx['source_join_atoms']=[a.atom_id for a in detector.atoms.values()
                    if cid in a.contexts and a.candidate.info.get('INS_ORIGIN')=='TEMPLATED']
            for candidate in detector.parents+detector.projections+[a.candidate for a in detector.atoms.values()
                    if a.parent or a.candidate.info.get('INS_ORIGIN')=='TEMPLATED']:
                if cid in str(candidate.info.get('CONTEXT_ID', '')).split(','):
                    candidate.info.update(call_info)
                    if not accepted_cpx:
                        candidate.filter = ';'.join(sorted((set(candidate.filter.split(';'))-{'PASS','.'})|{'PARTIAL'}))
            for event in detector.events:
                if event.get('context_id')==cid or cid in event.get('context_ids',[]):
                    event['info'].update(call_info)
