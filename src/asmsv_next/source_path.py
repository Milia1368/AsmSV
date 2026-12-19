"""Local interpretation of single-donor paths, in physical contig order."""
from copy import deepcopy
from dataclasses import dataclass
import hashlib

from asmsv_next.config import SVConfig
from asmsv_next.sequence_check import common_prefix, reverse_complement
from asmsv_next.structures import SVCandidate

def competing(detector, lo, hi, accepted):
    """Another admitted alignment spans the probe at a distinct reference locus."""
    from asmsv_next.structural_detection import map_port
    if hi <= lo:
        return False
    for alt in detector.alternatives:
        if alt.qs > lo or alt.qe < hi:
            continue
        if any(alt.ref_name == b.ref_name and alt.strand == b.strand
               and map_port(alt,lo) == map_port(b,lo) and map_port(alt,hi) == map_port(b,hi)
               for b in accepted):
            continue
        score = alt.score_root.index.score(lo,hi)
        competing_reward=score.node_reward
        own_rewards=[b.score_root.index.score(lo,hi).node_reward for b in accepted if b.qs<=lo and hi<=b.qe]
        if competing_reward is not None and competing_reward>=max((n for n in own_rewards if n is not None), default=0):
            return True
    return False


def midpoint_cut(intervals):
    """Nearest supported integer to the outer midpoint; use the lower coordinate on a tie."""
    twice_center = intervals[0][0] + intervals[-1][1]
    center = twice_center // 2
    nearest = (min(end, max(start, center)) for start, end in intervals)
    return min(nearest, key=lambda q: (abs(2*q - twice_center), q))


def overlap_cut(detector, a, b, lower, upper):
    """Retain only a hybrid supported on both sides outside the shared sequence."""
    from asmsv_next.overlap_resolution import choose_cut, exact_anchor
    from asmsv_next.structural_detection import map_port
    k = detector.k
    from asmsv_next.constants import MAPQ_FULL_WEIGHT_MIN
    if (detector.reference is None or any(x.mapq==255 or x.mapq<MAPQ_FULL_WEIGHT_MIN or not x.summary.positional for x in (a,b))):
        return None
    result, _ = choose_cut(a,b,k)
    if not result:
        return None
    cut = midpoint_cut(result['best_cut_intervals'])
    lo,hi = result['query_overlap']
    if lo-k < lower or hi+k > upper:
        return None
    if not (exact_anchor(a,cut-k,cut,detector.sequence,detector.reference)
            and exact_anchor(b,cut,cut+k,detector.sequence,detector.reference)):
        return None
    # Require bases unique to each occurrence to favor their own locus over
    # continuing the other locus. Both probes sit outside the entire overlap.
    for own,other,start,end,edge in ((a,b,lo-k,lo,lo),(b,a,hi,hi+k,hi)):
        port = map_port(other,edge)
        if port is None or not exact_anchor(own,start,end,detector.sequence,detector.reference):
            return None
        strand = 1 if other.strand == '+' else -1
        rs,re = sorted((port+strand*(start-edge),port+strand*(end-edge)))
        query=detector.sequence[start:end].upper()
        alternative=detector.refseq(other.ref_name,rs,re,other.strand)
        if (alternative and alternative.strip('ACGT') or competing(detector,start,end,[own]) or query==alternative):
            return None
    return dict(cut=cut, imprecise=result['best_cut_count'] > 1,
                query_overlap=result['query_overlap'], best_score=result['best_score'])


def _allele(detector, kind, chrom, rs, re, qs, qe, strand, context, origin):
    sequence=detector.sequence[qs:qe].upper()
    if strand=='-':
        sequence=reverse_complement(sequence)
    info=dict(SOURCE=origin)
    if sequence:
        info['SEQ']=sequence
    if kind=='DELINS':
        info.update(INS_LEN=qe-qs,DEL_LEN=re-rs,NET_LEN=qe-qs-(re-rs))
    c=SVCandidate(kind,chrom,rs,abs((qe-qs)-(re-rs)),detector.name,info,end=re)
    c.q_start,c.q_end=qs,qe
    return detector.atom(c,(qs,qe),[[rs,re]],[[kind,qs,qe,rs,re,strand,chrom,origin]],context=context)



def copy_gap_component(detector, edit, context):
    atom = _allele(detector, *edit, context, 'SOURCE_GAP')
    # Pending copy edits must never become standalone calls at the original locus.
    atom.candidate.info['ALLELE_CONTEXT'] = 'INCOMING_SEGMENT'
    return atom


def flank_extensions(detector, before, after, target, first_source, last_source):
    """Exact ownership proposed from the two target anchors and two source ends."""
    def source_flank(segment, length, before_source):
        chrom, start, end, strand = segment
        if (strand == '+') == before_source:
            lo, hi = start-length, start
        else:
            lo, hi = end, end+length
        return detector.refseq(chrom, lo, hi, strand) or ''

    k = detector.k
    dn_left = common_prefix(before[::-1], source_flank(first_source, len(before), True)[::-1])
    dn_right = common_prefix(after, source_flank(last_source, len(after), False))
    left_n = common_prefix(before, target)
    right_n = common_prefix(after[::-1], target[::-1])
    # An extension must be anchored. Coincidental single bases in a long
    # connector do not move its port.
    if dn_left<k and dn_left!=len(before):
        dn_left=0
    if dn_right<k and dn_right!=len(after):
        dn_right=0
    if left_n<k and left_n!=len(before):
        left_n=0
    if right_n<k and right_n!=len(after):
        right_n=0
    return left_n, right_n, dn_left, dn_right


def exact_ports(detector, bounds, ports):
    from asmsv_next.overlap_resolution import exact_anchor
    for index, outgoing in ports:
        start, end = bounds[index]
        lo, hi = (end-detector.k, end) if outgoing else (start, start+detector.k)
        if (detector.reference is None or lo < start or hi > end
                or not exact_anchor(detector.chain[index], lo, hi, detector.sequence, detector.reference)):
            return False
    return True


def matches_continuation(detector, connector, chrom, port, direction, outgoing, k):
    """Does an unassigned junction sequence also support continuing a mapped arm?"""
    if len(connector) < k:
        return False
    from asmsv_next.sequence_check import shared_seed
    other = port + direction * len(connector) * (1 if outgoing else -1)
    lo, hi = sorted((port, other))
    lo = max(0, lo)
    hi = min(detector.reference.get_reference_length(chrom), hi)
    ref = detector.refseq(chrom, lo, hi, '+' if direction == 1 else '-')
    return bool(ref and shared_seed(connector, ref, k))


def resolve_two_source_target(detector, context, runs, descriptions, bounds, left, right, t0, t1, gap_edits):
    """Resolve a forward target gap only when all three joins have two exact ends."""
    a = detector.chain[left]
    direction = 1 if a.strand == '+' else -1
    q0, q1 = bounds[left][1], bounds[right][0]
    first, second = runs
    ls, le = first['query'][0], second['query'][1]
    seam = first['query'][1]
    if seam != second['query'][0] or any(c['imprecise'] for c in context.get('source_overlap_cuts', ())):
        context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
        return
    if max(t1-t0, ls-q0, q1-le) > SVConfig.SEED_MAX_BASES:
        context['issues'].append('TARGET_RESIDUAL_BUDGET')
        return
    members = [d['block_index'] for d in descriptions]
    pivot = next(i for i,d in enumerate(descriptions) if d['query'][0] == seam)
    ports = ((left,True), (members[0],False), (members[pivot-1],True),
             (members[pivot],False), (members[-1],True), (right,False))
    if not exact_ports(detector, bounds, ports):
        context['issues'].append('INSUFFICIENT_EXACT_ANCHOR')
        return
    k = detector.k
    if (any(competing(detector, *d['query'], [detector.chain[d['block_index']]]) for d in descriptions)
            or any(competing(detector, lo, hi, []) for lo,hi in ((q0,ls),(le,q1)) if hi-lo>=k)):
        context['issues'].append('SOURCE_GROUPING_AMBIGUOUS')
        return
    start, end = sorted((direction*t0, direction*t1))
    target = detector.refseq(a.ref_name, start, end, a.strand)
    if target is None or target.strip('ACGT'):
        context['issues'].append('REFERENCE_GAP')
        return
    if detector.sequence[q0:q1].upper().strip('ACGT'):
        context['issues'].append('ASSEMBLY_GAP')
        return
    for run in runs:
        qs, qe = run['query']
        if any(probe in target for probe in (detector.sequence[qs:qs+k].upper(),
                                             detector.sequence[qe-k:qe].upper())):
            context['issues'].append('COLLINEAR_TARGET_ALTERNATIVE')
            return
    before, after = detector.sequence[q0:ls].upper(), detector.sequence[le:q1].upper()
    tl,tr,sl,sr = flank_extensions(detector, before, after, target, first['source'], second['source'])
    if tl+tr > len(target) or tl+sl != len(before) or tr+sr != len(after):
        context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
        return
    runs = deepcopy(runs)
    runs[0]['query'][0] -= sl
    runs[1]['query'][1] += sr
    for run, extension, incoming in ((runs[0],sl,True), (runs[1],sr,False)):
        src = run['source']
        if (src[3] == '+') == incoming:
            src[1] -= extension
        else:
            src[2] += extension
        if src[0] == a.ref_name and src[1] < end and start < src[2]:
            context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
            return
    rleft, rright = direction*(t0+tl), direction*(t1-tr)
    qspan = (ls-sl, le+sr)
    edges = detector.template_junctions(context, runs, a.ref_name, rleft, rright, a.strand, qspan)
    if len(edges)!=3:
        context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
        return
    # Assign each internal edit to exactly one incoming occurrence, even
    # when the same reference chromosome supplies more than one segment.
    children = []
    for d in descriptions:
        for key in detector.cache[d['block_index']]:
            atom=detector.atoms[key]
            if not d['query'][0]<=atom.query[0]<=atom.query[1]<=d['query'][1]:
                context['issues'].append('SOURCE_EDIT_AT_BOUNDARY')
                return
            children.append(atom)
    if not detector.safe_children(children, context):
        return
    def owner(qs,qe,chrom,rs,re):
        hits=[i for i,r in enumerate(runs) if r['query'][0]<=qs<=qe<=r['query'][1]
              and r['source'][0]==chrom and r['source'][1]<=rs<=re<=r['source'][2]]
        return hits[0] if len(hits)==1 else None
    owners=[owner(*atom.query,atom.candidate.chrom,atom.candidate.pos,atom.candidate.end) for atom in children]
    owners.extend(owner(qs,qe,chrom,rs,re) for _,chrom,rs,re,qs,qe,_ in gap_edits)
    if None in owners:
        context['issues'].append('SOURCE_EDIT_AT_BOUNDARY')
        return
    children.extend(copy_gap_component(detector,edit,context) for edit in gap_edits)
    for atom,i in zip(children,owners):
        atom.candidate.info['SOURCE_SEGMENT_INDEX'] = i+1 if direction==1 else len(runs)-i
    children.sort(key=lambda atom: (atom.candidate.info['SOURCE_SEGMENT_INDEX'],atom.candidate.chrom,
                                     atom.candidate.pos,atom.candidate.end,atom.candidate.type))
    context['junctions'] = edges
    context['target_boundary_check'] = dict(reference_gap=t1-t0, target_extension=[tl,tr],
        source_extension=[sl,sr], remaining_target=sorted((rleft,rright)))
    r0,r1=sorted((rleft,rright))
    if r1-r0 >= SVConfig.MIN_SV_SIZE:
        children.append(_allele(detector,'DEL',a.ref_name,r0,r1,qspan[0],qspan[0],a.strand,context,'SOURCE_TARGET'))
    parent=detector.make_multisource(context, runs, a.ref_name, r0, r1, qspan, children, target_loss=r1-r0)
    if parent:
        for atom in children:
            index=atom.candidate.info.get('SOURCE_SEGMENT_INDEX')
            if index is None:
                continue
            i=index-1 if direction==1 else len(runs)-index
            retained=context['source_states'][i]=='RETAINED'
            atom.candidate.info['ALLELE_CONTEXT']='ADDED_DUPLICATE' if retained else 'INCOMING_SEGMENT'


def exact_insertion(detector, chrom, strand, qstart, qend, oriented_start, oriented_end):
    """Project a whole assembly interval to one pure insertion in query orientation."""
    from asmsv_next.sequence_check import exact_flank_model
    direction = 1 if strand == '+' else -1
    lo, hi = sorted((direction * oriented_start, direction * oriented_end))
    reference = detector.refseq(chrom, lo, hi, strand)
    query = detector.sequence[qstart:qend].upper()
    if reference is None or len(query) - len(reference) < SVConfig.MIN_SV_SIZE:
        return None
    model = exact_flank_model(query, reference, k=detector.k)
    if model is None or len(model.changes) != 1:
        return None
    change = model.changes[0]
    start, end = change['reference']
    if change['type'] != 'GAP' or start != end:
        return None
    qs, qe = change['query']
    return direction * (oriented_start + start), qstart + qs, qstart + qe


def overlapping_target_insertion(detector, bounds, left, right, members, q0, q1, t0, t1):
    """Require independent exact target flanks outside their shared reference bases."""
    from asmsv_next.overlap_resolution import exact_anchor
    from asmsv_next.structural_detection import map_port
    overlap = t0 - t1
    if not 0 < overlap < detector.k:
        return None
    pad = detector.k + overlap
    a, b = detector.chain[left], detector.chain[right]
    direction = 1 if a.strand == '+' else -1
    if (q0-pad < bounds[left][0] or q1+pad > bounds[right][1]
            or not exact_ports(detector, bounds, ((members[0], False), (members[-1], True)))
            or not exact_anchor(a, q0-pad, q0, detector.sequence, detector.reference)
            or not exact_anchor(b, q1, q1+pad, detector.sequence, detector.reference)
            or map_port(a, q0-pad) != direction*(t0-pad)
            or map_port(b, q1+pad) != direction*(t1+pad)):
        return None
    return exact_insertion(detector, a.ref_name, a.strand, q0-pad, q1+pad, t0-pad, t1+pad)


def _source_children(detector, context, members, bounds):
    """Collect edits only when each belongs to one unambiguous source block."""
    children = []
    for idx in members:
        block = detector.chain[idx]
        qs, qe = bounds[idx]
        if competing(detector, qs, qe, [block]):
            context['issues'].append('SOURCE_ALIGNMENT_AMBIGUOUS')
            return
        for key in detector.cache[idx]:
            atom = detector.atoms[key]
            if not qs <= atom.query[0] <= atom.query[1] <= qe:
                context['issues'].append('SOURCE_EDIT_AT_BOUNDARY')
                return
            children.append(atom)
    return children


@dataclass(frozen=True, slots=True)
class _Flanks:
    """Physical cuts in assembly order. Reverse-strand reference cuts descend."""

    original_query: tuple[int, int]
    oriented_target: tuple[int, int]
    query: tuple[int, int]
    source_query: tuple[int, int]
    target_ports: tuple[int, int]
    source_ports: tuple[int, int]
    target_extension: tuple[int, int]
    source_extension: tuple[int, int]
    separated: tuple[tuple[int, int, int, int], ...]


def _flank_model(query, reference, k, minimum):
    """Separate a target edit from a source junction using a unique exact run."""
    if min(len(query), len(reference)) < k:
        return None
    seed = query[-k:]
    pos = reference.find(seed)
    if pos < 0 or reference.find(seed, pos + 1) >= 0:
        return None
    end = pos + k
    n = common_prefix(query[::-1], reference[:end][::-1])
    if n >= k and max(len(query) - n, end - n) >= minimum:
        return len(query) - n, end - n, end
    return None


def _refine_flanks(detector, context, a, descriptions, members, query, oriented_target, local, overlap_allele):
    from asmsv_next.structural_detection import map_port

    q0, q1 = query
    t0, t1 = oriented_target
    first, last = descriptions[0], descriptions[-1]
    direction = 1 if a.strand == '+' else -1
    step = 1 if first['source'][3] == '+' else -1
    k, minimum = detector.k, SVConfig.MIN_SV_SIZE
    ls, le = first['query'][0], last['query'][1]
    # Restore exact target extensions before assigning connector DNA or target loss.
    if max(t1 - t0, ls - q0, q1 - le) > SVConfig.SEED_MAX_BASES:
        context['issues'].append('TARGET_RESIDUAL_BUDGET')
        return
    target = '' if overlap_allele else detector.refseq(a.ref_name, *sorted((direction * t0, direction * t1)), a.strand)
    if target is None or set(target) - set('ACGT'):
        context['issues'].append('REFERENCE_GAP')
        return
    before, after = detector.sequence[q0:ls].upper(), detector.sequence[le:q1].upper()
    if local:
        if any(base not in 'ACGT' for base in detector.sequence[q0:q1].upper()):
            context['issues'].append('ASSEMBLY_GAP')
            return
        if any(competing(detector, lo, hi, []) for lo, hi in ((q0, ls), (le, q1)) if hi - lo >= k):
            context['issues'].append('SOURCE_GROUPING_AMBIGUOUS')
            return
        # A source end matching the target interval cannot distinguish a
        # second locus from a continuation of the target in this orientation.
        if target and any(
            probe in target
            for probe in (detector.sequence[ls : ls + k].upper(), detector.sequence[le - k : le].upper())
        ):
            context['issues'].append('COLLINEAR_TARGET_ALTERNATIVE')
            return
    source0 = step * map_port(detector.chain[members[0]], ls)
    source1 = step * map_port(detector.chain[members[-1]], le)
    left_n, right_n, dn_left, dn_right = flank_extensions(
        detector, before, after, target, first['source'], last['source']
    )
    if left_n + dn_left > len(before) or right_n + dn_right > len(after) or left_n + right_n > len(target):
        context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
        return
    if target and len(target) == q1 - q0 and detector.sequence[q0:q1].upper() == target:
        context['issues'].append('COLLINEAR_TARGET_ALTERNATIVE')
        return
    ls -= dn_left
    le += dn_right
    source0 -= dn_left
    source1 += dn_right
    before = detector.sequence[q0:ls].upper()
    after = detector.sequence[le:q1].upper()

    middle = target[left_n : len(target) - right_n]
    left_model = _flank_model(before[left_n:], middle, k, minimum)
    right_model = _flank_model(after[: len(after) - right_n][::-1], middle[::-1], k, minimum)
    left_use = left_n + (left_model[2] if left_model else 0)
    right_use = right_n + (right_model[2] if right_model else 0)
    if left_use + right_use > len(target):
        context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
        return
    qlo = ls if left_model else q0 + left_n
    qhi = le if right_model else q1 - right_n
    separated = []
    if left_model:
        nq, nr, _ = left_model
        separated.append((q0 + left_n, q0 + left_n + nq, t0 + left_n, t0 + left_n + nr))
    if right_model:
        nq, nr, _ = right_model
        separated.append((q1 - right_n - nq, q1 - right_n, t1 - right_n - nr, t1 - right_n))
    flanks = _Flanks(
        original_query=query,
        oriented_target=oriented_target,
        query=(qlo, qhi),
        source_query=(ls, le),
        target_ports=(direction * (t0 + left_use), direction * (t1 - right_use)),
        source_ports=(step * source0, step * source1),
        target_extension=(left_n, right_n),
        source_extension=(dn_left, dn_right),
        separated=tuple(separated),
    )
    if local:
        remaining = target[left_use : len(target) - right_use]
        if not _check_local_flanks(detector, context, a, first['source'], flanks, remaining):
            return None
    return flanks


def _check_local_flanks(detector, context, a, source, flanks, remaining_target):
    from asmsv_next.sequence_check import shared_seed

    k, minimum = detector.k, SVConfig.MIN_SV_SIZE
    chrom, _, _, strand = source
    direction = 1 if a.strand == '+' else -1
    step = 1 if strand == '+' else -1
    t0, t1 = flanks.oriented_target
    qlo, qhi = flanks.query
    ls, le = flanks.source_query
    left, right = flanks.target_ports
    enter, leave = flanks.source_ports
    if max(abs(right - left), qhi - qlo) < minimum:
        context['issues'].append('BELOW_MIN_SOURCE_ALLELE')
        return False
    for (lo, hi), left_arm, right_arm in (
        ((qlo, ls), (a.ref_name, left, direction), (chrom, enter, step)),
        ((le, qhi), (chrom, leave, step), (a.ref_name, right, direction)),
    ):
        connector = detector.sequence[lo:hi].upper()
        if (
            (min(len(remaining_target), len(connector)) >= k and shared_seed(connector, remaining_target, k))
            or matches_continuation(detector, connector, *left_arm, True, max(k, minimum))
            or matches_continuation(detector, connector, *right_arm, False, max(k, minimum))
        ):
            context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
            return False
    start, end = sorted(flanks.source_ports)
    target_start, target_end = sorted((direction * t0, direction * t1))
    if start < target_end and target_start < end:
        context['issues'].append('TARGET_FLANK_OWNERSHIP_CONFLICT')
        return False
    return True


def _source_junctions(detector, context, a, source, edges, flanks):
    """Stage both joins without changing the original evidence on rejection."""
    from asmsv_next.structural_detection import identifier

    local = edges is None
    qlo, qhi = flanks.query
    ls, le = flanks.source_query
    left, right = flanks.target_ports
    source_left, source_right = flanks.source_ports
    if local:
        segment = dict(query=[ls, le], source=[source[0], *sorted(flanks.source_ports), source[3]])
        edges = detector.template_junctions(context, [segment], a.ref_name, left, right, a.strand, (qlo, qhi))
        if len(edges) != 2:
            context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
            return None
    else:
        edges = deepcopy(edges)
    for edge, qpair, target_cut, source_cut, enter in (
        (edges[0], [qlo, ls], left, source_left, True),
        (edges[1], [le, qhi], right, source_right, False),
    ):
        if not local and qpair == edge['query_support']:
            continue
        edge['left' if enter else 'right']['position'] = target_cut
        edge['right' if enter else 'left']['position'] = source_cut
        connector = detector.sequence[qpair[0] : qpair[1]].upper()
        edge.update(
            query_support=qpair,
            inserted_sequence=connector,
            sequence_length=len(connector),
            sequence_sha256=hashlib.sha256(connector.encode()).hexdigest(),
            junction_id=identifier('JUNC', context['context_id'], edge['left'], edge['right'], qpair),
        )
    return edges


def _emit_source(detector, context, a, flanks, children, *, retained, local, overlap_allele):
    from asmsv_next.nomenclature import duplication_metadata
    from asmsv_next.structural_detection import identifier

    k, minimum = detector.k, SVConfig.MIN_SV_SIZE
    direction = 1 if a.strand == '+' else -1
    q0, q1 = flanks.original_query
    t0, t1 = flanks.oriented_target
    chrom, start, end, strand = context['source_intervals'][0]
    qlo, qhi = flanks.query
    ls, le = flanks.source_query
    rlo, rhi = sorted(flanks.target_ports)
    separated = flanks.separated
    incoming = list(children)
    orient = 'DIRECT' if strand == a.strand else 'INVERTED'
    info = dict(
        SOURCE_CHR=chrom,
        SOURCE_START=start,
        SOURCE_END=end,
        SOURCE_ORIENT=orient,
        SOURCE_STATE='RETAINED' if retained else 'UNKNOWN',
        TARGET_CHR=a.ref_name,
        TARGET_POS=rlo,
        INS_ORIGIN='TEMPLATED',
    )
    connectors = []
    for qs, qe, p in ((qlo, ls, flanks.target_ports[0]), (le, qhi, flanks.target_ports[1])):
        if qe - qs >= minimum:
            connectors.append(_allele(detector, 'INS', a.ref_name, p, p, qs, qe, a.strand, context, 'SOURCE_JUNCTION'))
    if separated:
        context['separated_target_edits'] = [list(x) for x in separated]
    # Preserve the copy when the remaining target change is below the SV
    # reporting threshold. The physical junctions still retain their two ports.
    target_loss = rhi - rlo
    report_loss = target_loss >= minimum if local and retained else target_loss > 0
    if not children and not connectors and (not retained or report_loss):
        # The target allele can be represented directly, including replacement.
        normalized = overlap_allele
        if not local and not normalized and rhi > rlo:
            start_in_query, end_in_query = sorted((direction * rlo, direction * rhi))
            normalized = exact_insertion(detector, a.ref_name, a.strand, qlo, qhi, start_in_query, end_in_query)
        if normalized:
            rlo, qlo, qhi = normalized
            rhi = rlo
            method = 'EXACT_PADDED_FLANKS' if overlap_allele else 'EXACT_TARGET_FLANKS'
            info.update(TARGET_POS=rlo, TARGET_ANCHOR_DELTA=t1 - t0, BOUNDARY_METHOD=method)
            if overlap_allele:
                context['gap_normalization'] = dict(
                    method=method,
                    padding=k + t0 - t1,
                    original_query=[q0, q1],
                    original_reference=[a.ref_name, direction * t0, direction * t1, a.strand],
                )
        kind = 'INS' if rlo == rhi else 'DELINS'
        atom = _allele(detector, kind, a.ref_name, rlo, rhi, qlo, qhi, a.strand, context, 'SOURCE_PATH')
        atom.candidate.info.update(info, RESOLUTION='RESOLVED', TEMPLATE_COUNT=1)
        if not retained and not local:
            payload = detector.sequence[ls:le].upper()
            atom.candidate.source_payload = payload if a.strand == '+' else reverse_complement(payload)
        atom.candidate.id = identifier('SV.' + kind, atom.atom_id)
        atom.candidate.info['EVENT'] = atom.candidate.id
        context.update(
            frame='TEMPLATED_INSERTION',
            resolution='RESOLVED',
            decomposition='SINGLE',
            event_id=atom.candidate.id,
            source_join_atoms=[atom.atom_id],
        )
        return
    if retained:
        info.update(
            duplication_metadata(
                chrom,
                start,
                end,
                a.ref_name,
                rlo,
                orient,
                precise=not local or (qlo == ls and le == qhi and rlo == rhi),
            )
        )
    children.extend(connectors)
    if report_loss:
        children.append(_allele(detector, 'DEL', a.ref_name, rlo, rhi, qlo, qlo, a.strand, context, 'SOURCE_TARGET'))
    frame = 'DUP' if retained else ('TEMPLATED_INSERTION' if local else 'INTERCHROMOSOMAL_INSERTION')
    context['frame'] = frame
    ins, deleted = detector.edit_lengths(children)
    info.update(FRAME=frame, INS_LEN=ins, DEL_LEN=deleted, NET_LEN=qhi - qlo - (rhi - rlo))
    if retained:
        info.update(DUP_TEMPLATE_LEN=end - start, DUP_SEQUENCE_LEN=le - ls)
    if not children:
        parent = detector.make_parent('DUP', chrom, start, end, (ls, le), context, info=info)
    else:
        parent = detector.make_parent('CPX', a.ref_name, rlo, rhi, (qlo, qhi), context, children, info)
    if parent:
        if not retained and not local:
            payload = detector.sequence[ls:le].upper()
            parent.source_payload = payload if a.strand == '+' else reverse_complement(payload)
        for atom in incoming:
            atom.candidate.info['ALLELE_CONTEXT'] = 'ADDED_DUPLICATE' if retained else 'INCOMING_SEGMENT'
        for atom in connectors:
            atom.candidate.info['ALLELE_CONTEXT'] = 'SOURCE_JUNCTION'
        for atom in children:
            if atom.candidate.info['SOURCE'] == 'SOURCE_TARGET':
                atom.candidate.info['ALLELE_CONTEXT'] = 'REFERENCE'
        detector.insertion_projection(parent, a.ref_name, rlo, (qlo, qhi), context, a.strand)
        detector.projections[-1].info['SOURCE'] = 'SOURCE_PATH_PROJECTION'


def resolve(detector, context, descriptions, bounds, members, left, right, edges, *, source_edits):
    """Interpret the two target boundaries jointly for one oriented source run."""
    from asmsv_next.structural_detection import map_port

    a, b = detector.chain[left], detector.chain[right]
    first = descriptions[0]
    chrom, _, _, strand = first['source']
    context['frame'] = 'SOURCE_PATH'
    direction = 1 if a.strand == '+' else -1
    q0, q1 = bounds[left][1], bounds[right][0]
    t0, t1 = (direction * map_port(block, q) for block, q in ((a, q0), (b, q1)))
    local = edges is None
    if (not local and len(edges) != 2) or any(c['imprecise'] for c in context.get('source_overlap_cuts', ())):
        context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
        return
    overlap_allele = None
    if t1 < t0:
        # Only try a closed, unedited foreign segment with both physical joins.
        # The literal allele span and the observed adjacency ports are independent.
        if (
            not local
            and chrom != a.ref_name
            and len(members) == 1
            and all(e.get('adjacency_status') == 'OBSERVED' and not e.get('imprecise') for e in edges)
            and not source_edits
            and not detector.cache[members[0]]
            and (q0, q1) == tuple(first['query'])
        ):
            overlap_allele = overlapping_target_insertion(detector, bounds, left, right, members, q0, q1, t0, t1)
        if overlap_allele is None:
            context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
            return
    outer_ports = ((left, True), (members[0], False), (members[-1], True), (right, False))
    if local and not exact_ports(detector, bounds, outer_ports):
        context['issues'].append('INSUFFICIENT_EXACT_ANCHOR')
        return
    children = _source_children(detector, context, members, bounds)
    if children is None:
        return
    flanks = _refine_flanks(detector, context, a, descriptions, members, (q0, q1), (t0, t1), local, overlap_allele)
    if flanks is None:
        return
    edges = _source_junctions(detector, context, a, first['source'], edges, flanks)
    if edges is None:
        return
    start, end = sorted(flanks.source_ports)
    retained = detector.retained(chrom, start, end, flanks.source_query)
    if overlap_allele and retained:
        context['issues'].append('SOURCE_BOUNDARY_UNRESOLVED')
        return
    if not detector.safe_children(children, context):
        return
    for qs, qe, u, v in flanks.separated:
        atomic, ok = detector.sequence_gap(qs, qe, a.ref_name, u, v, direction, context)
        if not ok or not atomic or not detector.safe_children(atomic, context):
            context['issues'].append('TARGET_SEPARATION_UNRESOLVED')
            return
    children.extend(copy_gap_component(detector, edit, context) for edit in source_edits)
    if local:
        context['target_boundary_check'] = dict(
            reference_gap=t1 - t0,
            target_extension=list(flanks.target_extension),
            source_extension=list(flanks.source_extension),
            remaining_target=sorted(flanks.target_ports),
        )
    context.update(source_intervals=[[chrom, start, end, strand]], junctions=edges)
    _emit_source(detector, context, a, flanks, children, retained=retained, local=local, overlap_allele=overlap_allele)
