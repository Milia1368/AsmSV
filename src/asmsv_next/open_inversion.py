"""Resolve closed inversion evidence inside an otherwise open selected path."""
from bisect import bisect_right
from collections import defaultdict

from asmsv_next.config import SVConfig
from asmsv_next.constants import MAPQ_FULL_WEIGHT_MIN
from asmsv_next.dp import legal


def recover_open_inversions(chain, strand, backbone, name, sequence, reference, haplotype, cigar_evidence=None):
    """Return nonconflicting local frames, using only selected alignment evidence."""
    from asmsv_next.structural_detection import Detector, mapped_parts

    backbone = sorted(backbone)
    if reference is None or sequence is None or not backbone or len(chain) < 3:
        return [], []
    if backbone[0] == 0 and backbone[-1] == len(chain)-1:
        return [], []
    groups = defaultdict(list)
    for index, block in enumerate(chain):
        groups[block.ref_name, block.strand].append(index)
    audits = []
    candidates = []
    for indices in groups.values():
        for left, right in zip(indices, indices[1:]):
            if right <= left+1 or not (left < backbone[0] or right > backbone[-1]):
                continue
            a, b = chain[left], chain[right]
            members = list(range(left+1, right))
            if a.strand == strand or not legal(a, b, collinear=True):
                continue
            if any(chain[i].ref_name != a.ref_name or chain[i].strand == a.strand for i in members):
                continue
            audit = dict(left_anchor=left, right_anchor=right, member_block_indices=members,
                         target_strand=a.strand, accepted=False, reason='TEMPLATE_UNRESOLVED')
            audits.append(audit)
            blocks = chain[left:right+1]
            if any(not x.is_valid or not MAPQ_FULL_WEIGHT_MIN <= x.mapq < 255
                   or not x.summary.positional for x in blocks):
                audit['reason'] = 'LOW_OR_UNLOCATED_ALIGNMENT_SUPPORT'
                continue
            if any(not any(q1-q0 >= SVConfig.CALLER_PRESET.aq.min_anchor
                           for q0, q1, _, _ in mapped_parts(x, exact=True)) for x in (a, b)):
                audit['reason'] = 'MISSING_EXACT_ANCHOR'
                continue
            # Trial objects own their atoms and contexts. Failed trials cannot
            # reparent an event in the final detector.
            if cigar_evidence is not None:
                for block in blocks:
                    cigar_evidence.setdefault(block, None)
            probe = Detector(chain, strand, backbone, name, sequence, reference, haplotype,
                             cigar_evidence=cigar_evidence)
            probe.branch(left, right, members)
            contexts = probe.contexts
            audit['issues'] = sorted({issue for c in contexts for issue in c['issues']})
            if (len(contexts) != 1 or contexts[0]['frame'] != 'INV'
                    or contexts[0]['resolution'] != 'RESOLVED'
                    or not probe.parents
                    or any(c.info.get('FRAME') != 'INV' or c.filter != 'PASS' for c in probe.parents)):
                continue
            if len(contexts[0].get('junctions', [])) < 2:
                audit['reason'] = 'INCOMPLETE_BOUNDARIES'
                continue
            audit['reason'] = 'VERIFIED_INVERSION_FRAME'
            candidates.append(audit)
    return select_local_frames(candidates, backbone), audits


def select_local_frames(candidates, backbone):
    """Reject overlaps, then propagate support through adjacent windows once."""
    candidates = sorted(candidates, key=lambda c: (c['left_anchor'], c['right_anchor']))
    compatible = []
    previous_end = -1
    for index, candidate in enumerate(candidates):
        left, right = candidate['left_anchor'], candidate['right_anchor']
        conflict = previous_end > left or (index+1 < len(candidates)
                                          and candidates[index+1]['left_anchor'] < right)
        previous_end = max(previous_end, right)
        if conflict:
            candidate['reason'] = 'COMPETING_LOCAL_FRAMES'
        else:
            compatible.append(candidate)
    # A source insertion may itself contain an invertible local pattern. Only
    # reframe groups that surround the original backbone; an isolated pattern
    # elsewhere in an open branch has no established reference target.
    accepted = []
    start = 0
    while start < len(compatible):
        end = start+1
        while end < len(compatible) and compatible[end-1]['right_anchor'] == compatible[end]['left_anchor']:
            end += 1
        group = compatible[start:end]
        supported = False
        for candidate in group:
            index = bisect_right(backbone, candidate['left_anchor'])
            supported = supported or (index < len(backbone) and backbone[index] < candidate['right_anchor'])
        for candidate in group:
            if supported:
                candidate['accepted'] = True
                accepted.append(candidate)
            else:
                candidate['reason'] = 'NO_BACKBONE_BRACKET'
        start = end
    return accepted


def detection_tasks(chain_length, backbone, recoveries):
    """Partition the original traversal at accepted local frames, without double calls."""
    backbone = sorted(backbone)
    if not backbone:
        if chain_length:
            yield None, None, list(range(chain_length))
        return
    if not recoveries:
        if backbone[0] > 0:
            yield None, backbone[0], list(range(backbone[0]))
        for left, right in zip(backbone, backbone[1:]):
            yield left, right, list(range(left+1, right))
        if backbone[-1] < chain_length-1:
            yield backbone[-1], None, list(range(backbone[-1]+1, chain_length))
        return
    original = []
    if backbone[0] > 0:
        original.append((None, backbone[0]))
    original.extend(zip(backbone, backbone[1:]))
    if backbone[-1] < chain_length-1:
        original.append((backbone[-1], None))
    intervals = sorted((a['left_anchor'], a['right_anchor']) for a in recoveries)
    if any(not 0 <= left < right < chain_length for left, right in intervals) or any(
            end > start for (_, end), (start, _) in zip(intervals, intervals[1:])):
        raise ValueError('Local inversion frames must be valid, nonoverlapping chain intervals')
    tasks = [(left, right, list(range(left+1, right))) for left, right in intervals]
    ends = [end for _, end in intervals]
    for left, right in original:
        lo, hi = 0 if left is None else left, chain_length-1 if right is None else right
        spans = []
        index = bisect_right(ends, lo)
        while index < len(intervals) and intervals[index][0] < hi:
            start, end = intervals[index]
            if lo < start:
                spans.append((lo, start))
            lo = max(lo, end)
            index += 1
        if lo < hi:
            spans.append((lo, hi))
        for lo, hi in spans:
            anchor_left = left if lo == left else None
            anchor_right = right if hi == right else None
            members = list(range(lo+(anchor_left is not None), hi+(anchor_right is None)))
            tasks.append((anchor_left, anchor_right, members))
    yield from sorted(tasks, key=lambda t: t[0] if t[0] is not None else t[2][0])
