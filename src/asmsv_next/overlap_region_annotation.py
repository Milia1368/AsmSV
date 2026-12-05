"""Annotation-only fallback after a high-quality query-conflict retry.

Proposed coordinates never replace observed evidence or certify junctions.
This module cannot create atoms, CPX parents, BNDs, or genotype support.
"""
from asmsv_next.config import SVConfig


def failed_overlap_annotation(detector, context, region):
    audit = next((a for a in getattr(detector, 'overlap_audits', [])
                  if a['left_backbone'] == context['left_backbone']
                  and a['right_backbone'] == context['right_backbone']), None)
    if (not audit or audit['accepted'] or not audit.get('high_quality')
            or 'QUERY_OWNERSHIP_CONFLICT' not in context['issues']):
        return None
    # A sequence-supported no-change explanation is not an unresolved SV.
    if audit['reason'] in ('REFERENCE_EQUIVALENT_WITHIN_SMALL_EDIT_ALLOWANCE',
                           'REFERENCE_EQUIVALENT_OR_BETTER',
                           'REFERENCE_IDENTICAL_COMPLETE_WINDOW',
                           'INCOMPATIBLE_TARGET_ANCHORS'):
        return None
    from asmsv_next.regional_annotations import candidate_groups
    minimum = SVConfig.MIN_SV_SIZE
    localized = bool(audit.get('boundary_localized') and audit.get('proposed_target_ports'))
    path = [dict(o) for o in region['observed_path']]
    if localized:
        from asmsv_next.structural_detection import identifier
        indices = [audit['left_backbone']] + audit['member_block_indices'] + [audit['right_backbone']]
        positions = {index: j for j, index in enumerate(indices)}
        for o in path:
            j = positions[o['block_index']]
            o.update(query=audit['proposed_query'][j], reference=audit['proposed_reference'][j])
            o['original_occurrence_id'] = o['occurrence_id']
            o['occurrence_id'] = identifier('MODEL_OCC', region['region_id'], o['block_index'],
                                            o['query'], o['reference'])
            # Original ports are deliberately NOT presented as adjusted ports.
            o.pop('entry', None)
            o.pop('exit', None)
    anchor = next((o for o in path if o['role'] == 'LEFT_ANCHOR'), None)
    right = next((o for o in path if o['role'] == 'RIGHT_ANCHOR'), None)
    if (not anchor or not right or anchor['reference'][0] != right['reference'][0]
            or anchor['reference'][3] != right['reference'][3]):
        return None
    target_gap = None
    target = next((v for v in region['reference_intervals'] if v['role'] == 'TARGET'), None)
    if localized:
        r0, r1 = audit['proposed_target_ports']
        target_gap = (1 if anchor['reference'][3] == '+' else -1) * (r1-r0)
        target = dict(chrom=anchor['reference'][0], start=min(r0, r1), end=max(r0, r1), role='TARGET')
    # These groups describe a proposed interpretation, not the original path.
    projection = dict(region, observed_path=path, junctions=[] if localized else region['junctions'],
                      unretained_transitions=[] if localized else region['unretained_transitions'])
    if target:
        projection['reference_intervals'] = [target]
    groups = candidate_groups(projection, SVConfig.REGION_REF_GAP, SVConfig.REGION_QUERY_GAP, minimum)
    if not groups:
        return None
    signals = []
    if localized:
        # Query bases not assigned to any retained proposed block are a
        # candidate inserted interval; their origin need not be novel DNA.
        for a, b in zip(path, path[1:]):
            start, end = a['query'][1], b['query'][0]
            if end-start < minimum:
                continue
            x, y = a['reference'], b['reference']
            rg = y[1]-x[2] if x[3] == '+' else x[1]-y[2]
            if x[0] == y[0] and x[3] == y[3] and abs(end-start-rg) < minimum:
                continue
            signals.append(dict(type='INS', basis='UNASSIGNED_QUERY', query=[start, end], length=end-start))
        if target_gap is not None and target_gap >= minimum:
            # Subtract member source spans: an inverted segment spanning the
            # target is not itself a deletion of that whole target interval.
            uncovered = [(target['start'], target['end'])]
            for o in path:
                if o['role'] != 'MEMBER' or o['reference'][0] != target['chrom']:
                    continue
                s, t = o['reference'][1:3]
                uncovered = [(u, v) for a, b in uncovered
                             for u, v in ((a, min(b, s)), (max(a, t), b)) if u < v]
            for start, end in uncovered:
                if end-start >= minimum:
                    signals.append(dict(type='DEL', basis='TARGET_NOT_COVERED_BY_MEMBER_SPANS',
                                        reference=[target['chrom'], start, end], length=end-start))
    # Existing CIGAR edits are retained as links; no second extraction or
    # independent event is generated. A copy-local edit is not source loss.
    for atom_id in region['members']['atom_ids']:
        atom = detector.atoms[atom_id]
        if atom.block_index not in context['member_block_indices']:
            continue
        kind = atom.candidate.type
        for basic in (('DEL', 'INS') if kind == 'DELINS' else (kind,)):
            if basic in ('INS', 'DEL'):
                signals.append(dict(type=basic, basis='REPORTED_MEMBER_EDIT', atom_id=atom_id))
    types = sorted({k for g in groups for k in g['candidate_types']} | {s['type'] for s in signals})
    if len(types) > 1 and 'SOURCE_PATH' in types:
        types.remove('SOURCE_PATH')
    return dict(policy='asmsv-overlap-crr-v1', basis='QUERY_OWNERSHIP_CONFLICT',
                evidence_scope='LOCAL_AQ_BOUNDARY_PROPOSAL' if localized else 'SELECTED_PATH',
                boundary_status='LOCALIZED' if localized else 'NOT_ATTEMPTED' if audit.get('annotation_only') else 'UNRESOLVED',
                minimum_mapq=audit['minimum_MAPQ'], reason=audit['reason'],
                recovery_scope=audit.get('recovery_scope'),
                recovery_action=audit.get('recovery_action', 'ATTEMPTED'),
                template_issues=audit.get('template_issues', []),
                audit_backbone_indices=[audit['left_backbone'], audit['right_backbone']],
                proposed_path=path if localized else [], candidate_groups=groups,
                candidate_types=types, candidate_signals=signals,
                target_gap_bp=target_gap,
                unassigned_query_bp=sum(s['length'] for s in signals if s['basis'] == 'UNASSIGNED_QUERY'),
                applied_to_detection=False, counts_as_variant=False)
