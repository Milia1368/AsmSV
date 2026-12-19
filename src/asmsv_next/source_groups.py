"""Candidate source runs and bounded, separately staged within-run edits."""
from re import findall

import edlib

from asmsv_next.config import SVConfig
from asmsv_next.overlap_resolution import exact_anchor
from asmsv_next.sequence_check import check_sequence, exact_flank_model
from asmsv_next.source_path import competing


def _exact_runs(query, ref, reverse):
    """Exact query/reference runs on one end-to-end minimum-edit path."""
    q = r = 0
    runs = []
    cigar = edlib.align(query[::-1] if reverse else query, ref[::-1] if reverse else ref,
                        mode='NW', task='path')['cigar']
    for n, op in findall(r'(\d+)([=XID])', cigar):
        length = int(n)
        if op == '=':
            if reverse:
                runs.append((len(query)-q-length, len(query)-q, len(ref)-r-length))
            else:
                runs.append((q, q+length, r))
        if op != 'D':
            q += length
        if op != 'I':
            r += length
    return list(reversed(runs)) if reverse else runs


def _stable_anchors(query, ref, k):
    left = _exact_runs(query, ref, False)
    right = _exact_runs(query, ref, True)
    i = j = 0
    anchors = []
    while i < len(left) and j < len(right):
        a, b, r = left[i]
        c, d, s = right[j]
        lo, hi = max(a,c), min(b,d)
        if hi-lo >= k and r-a == s-c:
            word = query[lo:hi]
            if query.find(word) == query.rfind(word) and ref.find(word) == ref.rfind(word):
                anchors.append((lo,hi,r+lo-a,r+hi-a))
        if b <= d:
            i += 1
        if d <= b:
            j += 1
    return anchors


def _changes(model, minimum):
    changes = []
    for change in model.changes:
        qs,qe = change['query']
        rs,re = change['reference']
        kind = change['type']
        if kind == 'GAP':
            if qs != qe and rs != re:
                return None
            kind = 'INS' if qs != qe else 'DEL'
        if kind not in ('INS','DEL','DELINS'):
            return None
        if max(qe-qs,re-rs) >= minimum:
            changes.append((kind,qs,qe,rs,re))
    return changes


def _anchored_edits(query, ref, k, minimum):
    """Resolve separable pure indels. Keep the other ambiguous spans explicit."""
    anchors = _stable_anchors(query, ref, k)
    if not anchors:
        return [], [(0,len(query),0,len(ref))], 0
    qs = rs = 0
    edits, unknown = [], []
    for qe,next_q,re,next_r in [*anchors, (len(query),len(query),len(ref),len(ref))]:
        q, r = query[qs:qe], ref[rs:re]
        # With cost below the reporting length, a minimum-edit path cannot
        # contain an insertion or deletion at or above that length.
        if max(len(q),len(r)) >= minimum and q != r:
            model = exact_flank_model(q,r,k=k)
            changes = _changes(model, minimum) if model is not None else None
            if changes is not None:
                edits.extend((kind,qs+a,qs+b,rs+c,rs+d) for kind,a,b,c,d in changes)
            elif (model is not None or
                  edlib.align(q,r,mode='NW',task='distance',k=minimum-1)['editDistance'] < 0):
                unknown.append((qs,qe,rs,re))
        qs,rs = next_q,next_r
    return edits,unknown,len(anchors)


def _review_gap(detector, left, right, qgap, rgap):
    a,b = (detector.chain[d['block_index']] for d in (left,right))
    qs,qe = left['query'][1],right['query'][0]
    chrom,start,end,strand = left['source']
    step = 1 if strand=='+' else -1
    port = end if step==1 else start
    def rspan(lo,hi):
        return sorted((port+step*lo,port+step*hi))
    rs,re = rspan(0,rgap)
    review = dict(blocks=[left['block_index'],right['block_index']],query=[qs,qe],
                  reference=[chrom,rs,re,strand],status='UNRESOLVED', edits=[])
    k,minimum = detector.k,SVConfig.MIN_SV_SIZE
    if (detector.reference is None or qs-k < left['query'][0] or qe+k > right['query'][1]
            or not exact_anchor(a,qs-k,qs,detector.sequence,detector.reference)
            or not exact_anchor(b,qe,qe+k,detector.sequence,detector.reference)):
        review['reason']='INSUFFICIENT_EXACT_ANCHOR'
        return review
    if competing(detector,qs,qe,[a,b]):
        review['reason']='SOURCE_GROUPING_AMBIGUOUS'
        return review
    ref = detector.refseq(chrom,rs,re,strand)
    query = detector.sequence[qs:qe].upper()
    if ref is None or len(query)!=qgap or query.strip('ACGT') or ref.strip('ACGT'):
        review['reason']='SOURCE_GAP_SEQUENCE_UNAVAILABLE'
        return review
    model = exact_flank_model(query,ref,k=k)
    if model is None:
        model = check_sequence(query,ref,k=k,max_bases=SVConfig.SEED_MAX_BASES,
            max_blocks=SVConfig.SEED_MAX_BLOCKS,min_gap=SVConfig.GAP_TOLERANCE,
            max_ref_gap=SVConfig.MIN_TRA_SIZE,realign=SVConfig.REPLACEMENT_REALIGN,preset=SVConfig.CALLER_PRESET)
    edits = None if model.issues else _changes(model, minimum)
    review['method']=model.method
    if edits is None:
        review['reason']=','.join(model.issues) or 'SOURCE_GAP_MODEL_UNRESOLVED'
        if (min(qgap,rgap)<k or qgap+rgap>SVConfig.SEED_MAX_BASES
                or model.status=='EXACT_INV' or 'SEED_BUDGET' in model.issues):
            return review
        edits,unknown,anchors = _anchored_edits(query,ref,k,minimum)
        # This template models forward edits within an oriented source. A
        # recognized nested inversion must not be absorbed as small differences
        # by a second, forward-only alignment.
        for change in model.changes:
            x,y = change['query']
            if change['type'] != 'INV' or y-x < minimum:
                continue
            u,v = change['reference']
            edits = [edit for edit in edits if edit[2]<=x or edit[1]>=y]
            if not any(a<=x and y<=b and c<=u and v<=d for a,b,c,d in unknown):
                unknown.append((x,y,u,v))
        review.update(method='BIDIRECTIONAL_EXACT_ANCHORS',internal_anchors=anchors)
        if unknown:
            review['unresolved_spans']=[dict(query=[qs+x,qs+y],reference=rspan(u,v)) for x,y,u,v in unknown]
        else:
            review.pop('reason')
    for kind,x,y,u,v in edits:
        if competing(detector, qs+x-k, qs+y+k, [a,b]):
            review['reason']='SOURCE_GROUPING_AMBIGUOUS'
            review.setdefault('unresolved_spans',[]).append(dict(query=[qs+x,qs+y],reference=rspan(u,v)))
        else:
            review['edits'].append((kind,chrom,*rspan(u,v),qs+x,qs+y,strand))
    if 'reason' not in review:
        review['status']='RESOLVED'
    elif review['edits']:
        review['status']='PARTIAL'
    return review


def group_source_blocks(detector, descriptions, context):
    """Group by geometry first. Incomplete internal evidence never certifies a parent."""
    groups = []
    previous = None
    for segment in descriptions:
        chrom,start,end,strand = segment['source']
        if previous and (chrom,strand)==(previous['source'][0],previous['source'][3]):
            qgap = segment['query'][0]-previous['query'][1]
            rgap = start-previous['source'][2] if strand=='+' else previous['source'][1]-end
            if min(qgap,rgap)>=0 and (max(qgap,rgap)<SVConfig.MIN_SV_SIZE or max(qgap,rgap)<=SVConfig.SEED_MAX_BASES):
                groups[-1].append((segment,qgap,rgap))
                previous=segment
                continue
        groups.append([(segment,0,0)])
        previous=segment

    runs,bridges,edits,details = [],[],[],[]
    issue = None
    for group in groups:
        first = group[0][0]
        source = list(first['source'])
        span = [first['query'][0],group[-1][0]['query'][1]]
        checks = []
        for i,(segment,qgap,rgap) in enumerate(group[1:],1):
            source[1]=min(source[1],segment['source'][1])
            source[2]=max(source[2],segment['source'][2])
            if max(qgap,rgap)<SVConfig.MIN_SV_SIZE:
                continue
            check=_review_gap(detector,group[i-1][0],segment,qgap,rgap)
            checks.append(check)
            if check['status']=='RESOLVED':
                bridges.append(dict(query=check['query'],reference_gap=rgap,edits=len(check['edits'])))
                edits.extend(check['edits'])
            elif issue is None:
                issue = ('SOURCE_GROUPING_AMBIGUOUS' if check['reason']=='SOURCE_GROUPING_AMBIGUOUS'
                         else 'SOURCE_GAP_UNRESOLVED')
        runs.append(dict(source=source,query=span))
        if checks:
            details.append(dict(blocks=[s['block_index'] for s,_,_ in group], reference=source, query=span,
                                gaps=checks))
    if details:
        context['source_cluster_evidence']=details
        rivals={d['block_index'] for d in descriptions
                if competing(detector,*d['query'],[detector.chain[d['block_index']]])}
        if rivals:
            issue='SOURCE_GROUPING_AMBIGUOUS'
        for detail in details:
            detail['competing_blocks']=sorted(rivals.intersection(detail['blocks']))
            detail['counts_as_variant']=False
        if bridges:
            context['verified_source_gaps']=bridges
    return runs,bridges,edits,issue
