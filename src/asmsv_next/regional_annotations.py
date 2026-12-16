"""Candidate region summaries from selected-path groups and certified joins."""
import json
from pathlib import Path

from asmsv_next.config import SVConfig
from asmsv_next.constants import INV_JUNCTION_FILTER
from asmsv_next.structural_detection import identifier
from asmsv_next.structures import SVCandidate


def candidate_groups(region, reference_gap=100000, query_gap=20000, minimum=30,
                     boundary_policy='coarse'):
    """Group adjacent collinear occurrences while retaining every internal gap.

    The interval hull describes a candidate source range, never sequence coverage.
    Target/sequence ambiguity is retained inside a coarse annotation group;
    it does not certify adjacency. ``checked`` replays the initial policy for
    sensitivity analysis, without changing any connection evidence.
    """
    members = [o for o in region['observed_path'] if o['role'] == 'MEMBER']
    rejected = {(e['left_occurrence'], e['right_occurrence']): e['reason']
                for e in region['unretained_transitions']}
    groups = []
    for occurrence in members:
        gap = None
        if groups:
            previous = groups[-1]['occurrences'][-1]
            a, b = previous['reference'], occurrence['reference']
            qgap = occurrence['query'][0] - previous['query'][1]
            # As in legacy condense_orphan_blocks, measure continuity from
            # the current group's rightmost query extent, not a contained
            # last block. Preserve the physical consecutive-block gap below.
            group_qgap = occurrence['query'][0] - max(o['query'][1] for o in groups[-1]['occurrences'])
            rgap = b[1] - a[2] if a[3] == '+' else a[1] - b[2]
            reason = rejected.get((previous['occurrence_id'], occurrence['occurrence_id']))
            eligible = (a[0] == b[0] and a[3] == b[3] and group_qgap <= query_gap
                        and 0 <= rgap <= reference_gap)
            if boundary_policy == 'checked':
                eligible = eligible and qgap >= 0 and reason in (None, 'TWO_SIDED_RESIDUAL')
            elif boundary_policy != 'coarse':
                raise ValueError('Unknown region grouping boundary policy')
            if eligible:
                gap = dict(query_gap=qgap, group_query_gap=group_qgap, reference_gap=rgap,
                           left_occurrence=previous['occurrence_id'],
                           right_occurrence=occurrence['occurrence_id'],
                           status=reason or ('QUERY_OVERLAP' if qgap < 0 else 'NO_REJECTION'),
                           counts_as_junction=False)
        if gap is None:
            groups.append(dict(occurrences=[occurrence], internal_gaps=[]))
        else:
            groups[-1]['occurrences'].append(occurrence)
            groups[-1]['internal_gaps'].append(gap)
    ports = [b['port'] for b in region['boundaries'].values() if b['port']]
    target = ports[0]['chrom'] if ports else None
    anchor = next((o for o in region['observed_path'] if o['role'] != 'MEMBER'), None)
    target_strand = anchor['reference'][3] if anchor else None
    target_span = next((v for v in region['reference_intervals'] if v['role'] == 'TARGET'), None)
    supported = [e for e in region['junctions'] if e.get('adjacency_status') == 'OBSERVED']
    for group in groups:
        occurrences = group.pop('occurrences')
        ids = {o['occurrence_id'] for o in occurrences}
        chrom = occurrences[0]['reference'][0]
        strand = occurrences[0]['reference'][3]
        start = min(o['reference'][1] for o in occurrences)
        end = max(o['reference'][2] for o in occurrences)
        types = set()
        if target is not None and chrom != target:
            types.add('TRA:INTER')
        elif (target is not None and target_span and target_span['chrom'] == chrom
              and (end <= target_span['start'] or start >= target_span['end'])):
            types.add('TRA:INTRA')
        if target_strand and strand != target_strand:
            types.add('INV')
        for gap in group['internal_gaps']:
            difference = gap['query_gap'] - gap['reference_gap']
            # Conflicting/unknown sequence assignments do not establish an edit.
            if (gap['query_gap'] >= 0 and gap['query_gap'] == gap['group_query_gap']
                    and gap['status'] in ('NO_REJECTION', 'TWO_SIDED_RESIDUAL')
                    and abs(difference) >= minimum):
                types.add('INS' if difference > 0 else 'DEL')
        # A second physical query occurrence indicates a reference revisit.
        # This is a DUP candidate signal, not a source-retention assertion.
        for own in occurrences:
            for other in region['observed_path']:
                if other['occurrence_id'] in ids or other['reference'][0] != chrom:
                    continue
                if max(own['query'][0], other['query'][0]) < min(own['query'][1], other['query'][1]):
                    continue
                overlap = min(own['reference'][2], other['reference'][2]) - max(own['reference'][1], other['reference'][1])
                if overlap >= minimum:
                    types.add('DUP')
        group.update(group_id=identifier('GROUP', region['region_id'], sorted(ids)),
                     occurrence_ids=[o['occurrence_id'] for o in occurrences],
                     block_indices=[o['block_index'] for o in occurrences],
                     query=[min(o['query'][0] for o in occurrences), max(o['query'][1] for o in occurrences)],
                     reference=[chrom, start, end, strand], candidate_types=sorted(types or {'SOURCE_PATH'}),
                     junction_ids=sorted(e['junction_id'] for e in supported
                         if e.get('left_occurrence') in ids or e.get('right_occurrence') in ids),
                     source_state='UNKNOWN', counts_as_variant=False)
    return groups


def region_annotation_fields(region):
    """Separate branch MAPQ, unresolved evidence, and optional retry diagnostics."""
    from asmsv_next.unresolved_regions import reason_categories
    branch = [o.get('mapq') for o in region['observed_path'] if o['role'] == 'MEMBER']
    known = bool(branch) and all(isinstance(q, int) and 0 <= q < 255 for q in branch)
    quality = dict(branch_blocks=len(branch), evaluated_blocks=sum(
        isinstance(q, int) and 0 <= q < 255 for q in branch), threshold=59,
        minimum_mapq=min(branch) if known else None,
        high_quality_alignments=known and min(branch) >= 59)
    details = set(region.get('reasons', []))
    details.update(e['reason'] for e in region.get('unretained_transitions', []))
    fallback = region.get('overlap_attempt', {})
    details.update(fallback.get('template_issues', []))
    if fallback.get('reason') and fallback['reason'] != 'NON_INV_CRR_ONLY':
        details.add(fallback['reason'])
    details.discard('NON_INV_CRR_ONLY')
    details = sorted(details or {'INCOMPLETE_INTERPRETATION'})
    fields = dict(CRR_REASON_CATEGORIES=','.join(reason_categories(details)), CRR_REASONS=','.join(details))
    if quality['minimum_mapq'] is not None:
        fields['CRR_BRANCH_MIN_MAPQ'] = quality['minimum_mapq']
    if quality['high_quality_alignments']:
        fields['CRR_STATUS'] = 'HIGH_QUALITY_ALIGNMENTS'
    return fields, quality


def clipped_inversion_core(region, fallback):
    """Intersection of a clipped reverse member with the interval between its anchors."""
    if (region['resolution'] != 'PARTIAL' or not fallback
            or fallback.get('basis') != 'QUERY_OWNERSHIP_CONFLICT'
            or fallback.get('boundary_status') != 'LOCALIZED'
            or fallback.get('applied_to_detection') is not False
            or fallback.get('reason') != 'EXISTING_TEMPLATE_REJECTED'
            or fallback.get('template_issues') != ['TARGET_REPLACEMENT_WITH_SOURCE_PATH']
            or fallback.get('unassigned_query_bp') != 0):
        return None
    path = fallback.get('proposed_path', [])
    if [o['role'] for o in path] != ['LEFT_ANCHOR', 'MEMBER', 'RIGHT_ANCHOR']:
        return None
    if any(o.get('mapq') is None or not 59 <= o['mapq'] < 255 or o['query'][0] >= o['query'][1]
           for o in path):
        return None
    if any(a['query'][1] != b['query'][0] for a, b in zip(path, path[1:])):
        return None
    left, member, right = [o['reference'] for o in path]
    if not (left[0] == member[0] == right[0] and left[3] == right[3] != member[3]):
        return None
    start, end = (left[2], right[1]) if left[3] == '+' else (right[2], left[1])
    a, b = member[1:3]
    if not (a < start < b < end or start < a < end < b):
        return None
    from asmsv_next.config import SVConfig
    core_start, core_end = max(a,start), min(b,end)
    if core_end-core_start < SVConfig.MIN_SV_SIZE:
        return None
    return left[0], core_start, core_end


def region_candidate(region, contig_lengths, include_regions=True):
    """Emit at most one main record per observation, respecting INV size policy."""
    local = region.get('local_inversion_candidate')
    if local:
        chrom, start, end = local['reference']
        if 0 < start < end <= contig_lengths[chrom] and end - start >= SVConfig.min_inv_size():
            hap = region['haplotype']
            region_id = region['region_id']
            candidate = SVCandidate('INV', chrom, start, end - start, region['query_name'],
                dict(IMPRECISE=True, RECHECK_METHOD='LOCAL_BIDIRECTIONAL_ALIGNMENT',
                     SUPPORT_HAPLOTYPE=hap, REGION_ID=region_id), end=end, filter_str=INV_JUNCTION_FILTER)
            candidate.id = 'INV.' + region_id.removeprefix('REGION.')
            candidate.sources.add(hap)
            return candidate
    if not include_regions:
        return None
    fallback = region.get('overlap_attempt')
    groups = fallback['candidate_groups'] if fallback else region.get('candidate_groups', [])
    edges = [e for e in region['junctions'] if e.get('adjacency_status') == 'OBSERVED']
    if not groups and not local:
        return None
    switch_only = not (local or fallback or any(e.get('noncollinear') for e in edges))
    if switch_only:
        from asmsv_next.switch_evidence import interchromosomal_switches
        if next(interchromosomal_switches(region), None) is None:
            return None
    target = next((v for v in region['reference_intervals'] if v['role'] == 'TARGET'), None)
    if target is None:
        target = next((v for v in region['reference_intervals'] if v['role'] == 'BOUNDARY_PORT'), None)
    if target is None:
        return None
    chrom, start, end = target['chrom'], target['start'], target['end']
    length = contig_lengths[chrom]
    if length < 1:
        return None
    position = min(start + 1, length)
    end = max(position, min(end, length))
    types = fallback['candidate_types'] if fallback else sorted({kind for group in groups for kind in group['candidate_types']})
    if local:
        types = sorted(set(types) | {'INV'})
    descriptions = []
    for group in groups:
        source, begin, stop, strand = group['reference']
        descriptions.append(f"{source}:{begin+1}-{stop}:{strand}:" + '+'.join(group['candidate_types']))
    info = dict(ROLE='REGION', REGION_ID=region['region_id'], RESOLUTION=region['resolution'],
                CRR_TYPES=','.join(types),
                CRR_HAPLOTYPE=region['haplotype'], QUERY_START=region['query_span'][0],
                QUERY_END=region['query_span'][1])
    if descriptions:
        info['CRR_GROUPS'] = ','.join(descriptions)
    if local:
        core_chrom, core_start, core_end = local['reference']
        info.update(CRR_INV_CORE=f'{core_chrom}:{core_start+1}-{core_end}',
                    CRR_INV_BASIS='LOCAL_SEQUENCE_SOURCE_UNTESTED')
    fields, _ = region_annotation_fields(region)
    info.update(fields)
    if switch_only:
        info.update(CRR_BASIS='INTERCHROMOSOMAL_SWITCH', CRR_BOUNDARY='UNRESOLVED',
                    CRR_TYPES=','.join(sorted(set(types) | {'TRA:INTER'})))
    if edges:
        info['CRR_JUNCTIONS'] = ','.join(sorted(e['junction_id'] for e in edges))
    if fallback:
        core = clipped_inversion_core(region, fallback)
        if core:
            chrom_core, start_core, end_core = core
            info.update(CRR_INV_CORE=f'{chrom_core}:{start_core+1}-{end_core}',
                        CRR_INV_BASIS='CLIPPED_PATH_SOURCE_UNRESOLVED')
        info.update(CRR_BASIS=fallback['basis'], CRR_BOUNDARY=fallback['boundary_status'],
                    CRR_MIN_MAPQ=fallback['minimum_mapq'])
        if fallback['target_gap_bp'] is not None:
            info['CRR_TARGET_GAP_BP'] = fallback['target_gap_bp']
            info['CRR_UNASSIGNED_QUERY_BP'] = fallback['unassigned_query_bp']
    candidate = SVCandidate('REGION', chrom, position, 0, region['query_name'], info,
                            end=end, filter_str='CRR')
    candidate.id = identifier('CRR', region['region_id'])
    return candidate


def unmasked_region_record(region, contigs, mask, include_regions=True):
    record = region_candidate(region, contigs, include_regions)
    if record is not None:
        start = record.pos - 1 if record.type == 'REGION' else record.pos
        if not mask.is_overlapped(record.chrom, start, record.end):
            return record
    return None


def collect_region_candidates(structure_dir, contig_lengths, mask):
    records = []
    for path in sorted(Path(structure_dir).glob('*.json')):
        for region in json.loads(path.read_text()).get('regions', []):
            candidate = unmasked_region_record(region, contig_lengths, mask)
            if candidate is not None:
                records.append(candidate)
    return records
