"""Presentation-only REF/ALT schematics from already reported local structures.

These are large-edit cartoons, not base-level allele reconstruction. Incomplete
placement is explicit; no detector decision or benchmark endpoint is changed.
"""
from copy import deepcopy


def edit_context(atom):
    info = atom.get('info', {})
    return info.get('ALLELE_CONTEXT', info.get('EDIT_CONTEXT'))


def normalized_key(query, strand):
    return query[0] if strand == '+' else -query[1]


def edit_list(structure):
    result = []
    for atom in structure.get('atoms', []):
        kind = atom['type']
        if kind in ('DEL', 'DELINS'):
            result.append(dict(id=atom['atom_id'], type='DEL', chrom=atom['chrom'],
                               start=atom['pos'], end=atom['end'], length=atom['end']-atom['pos'],
                               query=atom['query'], context=edit_context(atom)))
        if kind in ('INS', 'DELINS'):
            result.append(dict(id=atom['atom_id'], type='INS', chrom=atom['chrom'],
                               start=atom['pos'], end=atom['pos'], length=atom['query'][1]-atom['query'][0],
                               query=atom['query'], context=edit_context(atom)))
    return result


def partition(chrom, start, end, edits):
    cuts = {start, end}
    for edit in edits:
        if edit['chrom'] == chrom:
            cuts.update(p for p in (edit['start'], edit['end']) if start < p < end)
    cuts = sorted(cuts)
    bins, sequence_number, deletion_number = [], 0, 0
    for left, right in zip(cuts, cuts[1:]):
        deleted = [e for e in edits if e['type']=='DEL' and e['chrom']==chrom
                   and e['start'] <= left and right <= e['end']]
        if deleted:
            deletion_number += 1
            label = 'D' if sum(e['type']=='DEL' for e in edits)==1 else 'D'+str(deletion_number)
        else:
            label = chr(65 + sequence_number) if sequence_number < 26 else 'S'+str(sequence_number+1)
            sequence_number += 1
        bins.append(dict(label=label, kind='segment', chrom=chrom, start=left, end=right,
                         length=right-left, direction='+', deletion_ids=[e['id'] for e in deleted]))
    if len(bins) == 1 and not bins[0]['deletion_ids']:
        bins[0]['label'] = 'S'
    return bins


def insertion(edit, label='X'):
    return dict(kind='insertion', label=label, length=edit['length'], direction=None,
                edit_id=edit['id'], context=edit['context'])


def altered_tokens(bins, edits, direction, query_strand='+'):
    tokens = deepcopy(bins if direction == '+' else list(reversed(bins)))
    deletions = {e['id'] for e in edits if e['type']=='DEL'}
    for token in tokens:
        token['direction'] = direction
        if deletions.intersection(token['deletion_ids']):
            token['kind'] = 'missing'
    insertions = sorted((e for e in edits if e['type']=='INS'),
                        key=lambda e:normalized_key(e['query'], query_strand))
    for number, edit in enumerate(insertions):
        cut = edit['start']
        boundary = next((i for i, b in enumerate(tokens) if b.get('kind') != 'insertion'
                         and (b['start'] if direction=='+' else b['end'])==cut), None)
        if boundary is None and tokens and cut == (bins[-1]['end'] if direction=='+' else bins[0]['start']):
            boundary = len(tokens)
        if boundary is None:
            raise ValueError('INSERTION_PLACEMENT_UNAVAILABLE')
        tokens.insert(boundary, insertion(edit, 'X' if len(insertions)==1 else 'X'+str(number+1)))
    return tokens


def group(role, title, tokens, direction='+', **extra):
    return dict(kind='group', role=role, title=title, tokens=tokens, direction=direction, **extra)


def target_orientation(context, frame):
    """Recover a checked inversion's orientation from its original backbone gap."""
    strand = context.get("target_strand")
    if frame == "INV" and context.get("exact_inverse_model"):
        ref = context.get("backbone_gap", {}).get("reference", [])
        sources = context.get("source_intervals", [])
        if len(ref) == 4 and len(sources) == 1:
            chrom, start, end, orientation = sources[0]
            if (ref[0] != chrom or not ref[1] <= start < end <= ref[2]
                    or ref[3] not in ("+", "-") or orientation not in ("+", "-")
                    or orientation == ref[3] or strand not in (None, ref[3])):
                raise ValueError("CONFLICTING_INVERSION_DIRECTION")
            strand = ref[3]
    return strand


def aligned_flank(part, context, strand):
    """Only display bases covered by an explicit collinear homology interval."""
    spans = []
    for check in context.get("sequence_checks", []):
        ref = check.get("reference", [])
        if (check.get("status") not in ("EXPLAINED", "HOMOLOGY_RESTORED")
                or len(ref) != 4 or ref[0] != part["chrom"] or ref[3] != strand):
            continue
        for q0, q1, r0, r1 in check.get("homologies", []):
            if q1-q0 != r1-r0 or not 0 <= r0 < r1 <= ref[2]-ref[1]:
                continue
            spans.append((ref[1]+r0, ref[1]+r1) if strand == "+"
                         else (ref[2]-r1, ref[2]-r0))
    covered = part["start"]
    for start, end in sorted(spans):
        if start > covered:
            break
        covered = max(end, covered)
    return covered >= part["end"]


def inversion_tokens(bins, edits, start, end, event, context, strand):
    """Invert the source only. Flanking edits follow forward target coordinates."""
    segments = event.get("segments", [])
    reverse = "-" if strand == "+" else "+"
    if not segments or any(seg["source"][3] != reverse for seg in segments):
        raise ValueError("INVERSION_ORIENTATION_UNAVAILABLE")
    qmin = min(seg["query"][0] for seg in segments)
    qmax = max(seg["query"][1] for seg in segments)
    left = [b for b in bins if b["end"] <= start]
    right = [b for b in bins if b["start"] >= end]
    inner = [b for b in bins if start <= b["start"] and b["end"] <= end]
    for part in left + right:
        if not part["deletion_ids"] and not aligned_flank(part, context, strand):
            raise ValueError("UNEXPLAINED_REFERENCE_FLANK")
    sides = ([], [], [])
    for edit in edits:
        lo, hi = edit["start"], edit["end"]
        if edit["type"] == "INS":
            q0, q1 = edit["query"]
            if q1 <= qmin:
                side = 0 if strand == "+" else 2
            elif q0 >= qmax:
                side = 2 if strand == "+" else 0
            elif qmin <= q0 < q1 <= qmax:
                side = 1
            else:
                raise ValueError("INSERTION_PLACEMENT_UNAVAILABLE")
            if (side == 0 and lo > start or side == 2 and lo < end
                    or side == 1 and not start <= lo <= end):
                raise ValueError("INSERTION_POSITION_CONFLICT")
        elif hi <= start:
            side = 0
        elif lo >= end:
            side = 2
        elif start <= lo < hi <= end:
            side = 1
        else:
            raise ValueError("DELETION_CROSSES_INVERSION_BOUNDARY")
        sides[side].append(edit)

    def flank(parts, changes):
        if parts:
            return altered_tokens(parts, changes, "+", strand)
        return [insertion(e) for e in sorted(changes, key=lambda e: normalized_key(e["query"], strand))]

    return (flank(left, sides[0]) + altered_tokens(inner, sides[1], "-", strand)
            + flank(right, sides[2]))


def two_source_layout(result, event, sources, strand, edits, atoms):
    """Keep independent reference loci separate and orient visits in target order."""
    if len(sources) != 2 or strand not in ("+", "-"):
        raise ValueError("TWO_SOURCE_ORIENTATION_UNAVAILABLE")
    # Intervals follow the contig. Component indices already follow the target.
    ordered = sources if strand == "+" else list(reversed(sources))
    chrom, start, end = event["reference_span"]
    info = event["info"]
    q0, q1 = event["query_span"]
    if (int(info.get("TEMPLATE_COUNT", 2)) != 2 or start > end or q1 <= q0
            or int(info.get("TARGET_INS_LEN", info.get("INS_LEN", q1-q0))) != q1-q0
            or int(info.get("TARGET_DEL_LEN", info.get("DEL_LEN", end-start))) != end-start):
        raise ValueError("TARGET_LENGTH_CONFLICT")
    owners = {a["atom_id"]: a.get("info", {}).get("SOURCE_SEGMENT_INDEX") for a in atoms}
    if set(event.get("components", [])) - owners.keys():
        raise ValueError("SOURCE_COMPONENT_MISSING")
    by_source = {1: [], 2: []}
    for edit in edits:
        index = owners.get(edit["id"])
        if index is None and edit["type"] == "DEL" and (
                edit["chrom"], edit["start"], edit["end"]) == (chrom, start, end):
            continue
        if str(index) not in ("1", "2"):
            raise ValueError("SOURCE_EDIT_ASSIGNMENT_UNAVAILABLE")
        by_source[int(index)].append(edit)
    ref, alt = [], []
    for i, (name, lo, hi, sign) in enumerate(ordered, 1):
        if lo < 0 or hi <= lo or sign not in ("+", "-"):
            raise ValueError("INVALID_SOURCE_INTERVAL")
        local = by_source[i]
        if any(e["chrom"] != name or not lo <= e["start"] <= e["end"] <= hi for e in local):
            raise ValueError("EDIT_OUTSIDE_SOURCE")
        direction = "+" if strand == sign else "-"
        parts = partition(name, lo, hi, local)
        for part in parts:
            part["label"] = f"S{i}" if part["label"] == "S" else f"S{i}{part['label']}"
        ref.append(group("reference", f"Source {i}", parts, source=[name, lo, hi]))
        alt.append(group("incoming", f"Segment {i}", altered_tokens(parts, local, direction, strand),
                         direction))
    result.update(layout="two_source", ref=ref, alt=alt, target=[chrom, start, end],
                  incoming_length=q1-q0, target_loss=end-start,
                  annotations=["Sources are shown separately. ALT follows forward target order. "
                               "Unassigned bases between segments are omitted."])


def diagram_for_structure(structure):
    event, context = structure['event'], structure['context']
    info = event.get('info', {})
    result = dict(status='partial', frame=info.get('FRAME', context.get('frame')),
                  haplotype=event.get('haplotype'), query_name=event.get('query_name'),
                  context_id=event.get('context_id'), summaries=[], projections=[],
                  ref=[], alt=[], notes=[])
    edits = edit_list(structure)
    names = {'REFERENCE':'on the reference', 'ADDED_DUPLICATE':'within the added copy',
             'DUPLICATION_JUNCTION':'at the duplication junction', 'INCOMING_SEGMENT':'within the incoming segment',
             'SOURCE_JUNCTION':'at a source junction'}
    result['summaries'] = [dict(type=e['type'], length=e['length'],
                                context=e['context'], text=names.get(e['context'], 'see the component record'))
                           for e in sorted(edits,key=lambda e:(e['type']!='DEL',e['chrom'],e['start']))]
    result['projections'] = context.get('insertion_projections', [])
    try:
        sources = context.get('source_intervals', [])
        strand = target_orientation(context, result["frame"])
        result['target_strand'] = strand
        if result["frame"] == "MULTISOURCE":
            two_source_layout(result, event, sources, strand, edits, structure.get("atoms", []))
            result["status"] = "supported"
            return result
        if len(sources)!=1 or strand not in ('+', '-'):
            raise ValueError('SOURCE_OR_TARGET_ORIENTATION_UNAVAILABLE')
        chrom, start, end, _ = sources[0]
        frame = result['frame']
        if frame == 'DUP':
            if info.get('DUP_MODE')!='ADJACENT' or info.get('SOURCE_STATE')!='RETAINED':
                raise ValueError('ONLY_RETAINED_ADJACENT_COPY_LAYOUT_IS_SUPPORTED')
            target = info.get('TARGET_POS')
            if info.get('TARGET_CHR')!=chrom or target not in (start, end):
                raise ValueError('TARGET_IS_NOT_A_SOURCE_BOUNDARY')
            segments = event.get('segments', [])
            occurrence = info.get('DUP_OCCURRENCE')
            if len(segments)!=2 or occurrence not in (0, 1):
                raise ValueError('COPY_VISIT_IDENTITY_UNAVAILABLE')
            local = [e for e in edits if e['context']=='ADDED_DUPLICATE']
            junction = [e for e in edits if e['context']=='DUPLICATION_JUNCTION']
            if len(local)+len(junction)!=len(edits) or any(e['type']!='INS' for e in junction):
                raise ValueError('UNSUPPORTED_COPY_EDIT_CONTEXT')
            if any(e['chrom']!=chrom or not start <= e['start'] <= e['end'] <= end for e in local):
                raise ValueError('COPY_EDIT_OUTSIDE_SOURCE')
            bins = partition(chrom, start, end, local)
            result['ref'] = [group('reference', 'Reference source', bins, source=[chrom,start,end])]
            ordered = sorted(enumerate(segments), key=lambda p:normalized_key(p[1]['query'], strand))
            added_index = next(i for i,(original,_) in enumerate(ordered) if original==occurrence)
            if added_index != (0 if target==start else 1):
                raise ValueError('COPY_ORDER_AND_TARGET_DISAGREE')
            visits = []
            for original, segment in ordered:
                role = 'added' if original==occurrence else 'retained'
                direction = '+' if segment['source'][3]==strand else '-'
                if role=='retained' and direction!='+':
                    raise ValueError('RETAINED_SOURCE_NOT_COLLINEAR')
                parts = altered_tokens(bins, local if role=='added' else [], direction, strand)
                visits.append((normalized_key(segment['query'],strand), group(role,
                    'Added copy' if role=='added' else 'Retained copy', parts, direction,
                    query=segment['query'], measured_length=info.get('DUP_SEQUENCE_LEN') if role=='added' else None)))
            for number, edit in enumerate(junction):
                visits.append((normalized_key(edit['query'],strand), dict(insertion(edit,'X' if len(junction)==1 else 'X'+str(number+1)),
                    role='junction', title='Junction insertion')))
            result['alt'] = [v for _,v in sorted(visits,key=lambda v:v[0])]
            if info.get('DUP_ORIENT') in ('DIRECT','INVERTED'):
                expected = '+' if info['DUP_ORIENT']=='DIRECT' else '-'
                if next(g for g in result['alt'] if g.get('role')=='added')['direction']!=expected:
                    raise ValueError('COPY_ORIENTATION_DISAGREES')
        elif frame == 'INV':
            if any(e['context']!='REFERENCE' for e in edits):
                raise ValueError('UNSUPPORTED_INVERSION_EDIT_CONTEXT')
            span = event['reference_span']
            if span[0]!=chrom or not span[1] <= start < end <= span[2]:
                raise ValueError('INVERSION_REFERENCE_BOUNDARIES_UNAVAILABLE')
            if any(e['chrom']!=chrom or not span[1] <= e['start'] <= e['end'] <= span[2] for e in edits):
                raise ValueError('EDIT_OUTSIDE_REPORTED_FRAME')
            bins = partition(chrom, span[1], span[2], edits + [dict(type='CUT',chrom=chrom,start=start,end=end)])
            alt = inversion_tokens(bins, edits, start, end, event, context, strand)
            result['ref'] = [group('reference','Reference interval',bins,source=span)]
            result['alt'] = [group('inverted','Inversion and linked edits',alt,'-', measured_length=event['query_span'][1]-event['query_span'][0])]
        else:
            raise ValueError('FRAME_NOT_SUPPORTED_BY_SCHEMATIC')
        result['status']='supported'
    except (ValueError, KeyError, TypeError, IndexError, AttributeError) as exc:
        result['ref'], result['alt'] = [], []
        result['reason']=str(exc)
        result['notes'].append('See the reported intervals and junctions below for the available evidence.')
    return result


def native_copy_diagram(record, structure=None):
    """Source/target geometry is explicit even without two query visits in JSON."""
    info = dict(record['info'])
    context = structure.get('context', {}) if structure else {}
    event = structure.get('event', {}) if structure else {}
    if structure:
        info.update(event.get('info', {}))
    subtype = info.get('SUBTYPE', info.get('DUP_TYPE', ''))
    orientation = info.get('DUP_ORIENT')
    if not orientation and subtype in ('piDUP_FR', 'piDUP_RF'):
        orientation = 'INVERTED'
    result = dict(status='partial', frame='DUP', haplotype=event.get('haplotype', 'VCF'),
                  query_name=event.get('query_name'), context_id=event.get('context_id'),
                  ref=[], alt=[], summaries=[], projections=context.get('insertion_projections', []),
                  annotations=[], notes=[], native_type='DUP')
    try:
        chrom = info.get('SOURCE_CHR', record['chrom'])
        start, end = int(info.get('SOURCE_START', record['pos'])), int(info.get('SOURCE_END', record['end']))
        target_chrom, target = info['TARGET_CHR'], int(info['TARGET_POS'])
        if not start < end or orientation not in ('DIRECT', 'INVERTED'):
            raise ValueError('SOURCE_OR_COPY_ORIENTATION_UNAVAILABLE')
        direction = '+' if orientation=='DIRECT' else '-'
        bins = partition(chrom, start, end, [])
        reference = group('reference','Reference source', bins, source=[chrom,start,end])
        retained = group('retained','Retained copy',deepcopy(bins))
        added = group('added','Added copy',altered_tokens(bins,[],direction), direction)
        result.update(source=[chrom,start,end], target=[target_chrom,target], copy_direction=direction,
                      ref=[reference], annotations=[
                          'DUP · ' + ('inverted copy' if direction=='-' else 'direct copy') + ' at the target with the original source retained.'])
        if chrom==target_chrom and target in (start,end):
            result['alt'] = [added,retained] if target==start else [retained,added]
        else:
            # Separate loci, not a fabricated continuous source-to-target path.
            result.update(layout='source_target', alt=[retained,added])
        result['status']='supported'
    except (KeyError,ValueError,TypeError) as exc:
        result['reason']=str(exc)
    return result


def allele_cuts(record):
    if 'RIGHT_PADDED' in record['info']:
        return 0, record['end']-1
    return record['pos'], record['end']


def replacement_diagram(record):
    info=record['info']
    result=dict(status='partial',frame='DELINS',native_type='DELINS',haplotype='VCF',
                query_name=None,context_id=None,ref=[],alt=[],summaries=[],projections=[],notes=[],
                annotations=['The deletion and insertion describe one local replacement.'])
    try:
        deleted,inserted=int(info['DEL_LEN']),int(info['INS_LEN'])
        start,end=allele_cuts(record)
        if min(deleted,inserted)<=0 or end-start!=deleted:
            raise ValueError('REPLACEMENT_LENGTHS_DISAGREE')
        token=dict(label='D',kind='segment',chrom=record['chrom'],start=start,end=end,
                   length=deleted,direction='+',deletion_ids=['replacement'])
        edit=dict(id='replacement',length=inserted,context='REFERENCE')
        result.update(status='supported',ref=[group('reference','Replaced reference sequence',[token],
                                                    source=[record['chrom'],start,end])],
                      alt=[group('replacement','Local replacement',
                                 [dict(token,kind='missing'),insertion(edit)])],
                      summaries=[dict(type='DEL',length=deleted,text='reference sequence removed'),
                                 dict(type='INS',length=inserted,text='sequence introduced by the same replacement')])
    except (KeyError,ValueError,TypeError) as exc:
        result['reason']=str(exc)
    return result


def diagrams_for_event(event):
    if event['main']['type']=='DUP':
        return [native_copy_diagram(event['main'], st) for st in event.get('structures', [])] or [native_copy_diagram(event['main'])]
    if event['main']['type']=='DELINS':
        return [replacement_diagram(event['main'])]
    return [diagram_for_structure(st) for st in event.get('structures', [])]
