"""Read-only breakend projections of canonical structural evidence."""
from asmsv_next.structures import SVCandidate
from asmsv_next.structural_detection import junction,identifier
from asmsv_next.sequence_check import reverse_complement


def junction_candidates(bundle,aliases,structural_only=False,closure_ids=None):
    name=bundle['query']
    haplotype=bundle['haplotype']
    records=[]
    seen={}
    def emit(edge,context=None,parent=None,atom_id=None,partial=False,region=None,relation=None,overlap=None,structural=True):
        # Group complete adjacency pairs by exact geometry. Independent fuzzy
        # clustering of their two breakends can leave dangling MATEIDs.
        if structural_only and not structural:
            return
        ports=sorted((edge['left'],edge['right']),key=lambda p:(p['chrom'],p['position'],p['side']))
        inserted=edge.get('inserted_sequence','')
        if ports[0]!=edge['left']:
            inserted=reverse_complement(inserted)
        # Preserve previous IDs for sequence-free edges. Different known
        # junction alleles must not collapse solely because their ports agree.
        key=identifier('ADJ',ports,partial,inserted) if inserted else identifier('ADJ',ports,partial)
        if key in seen:
            for candidate in seen[key]:
                if structural:
                    candidate.info['EDGE_CLASS']='REARRANGEMENT'
                if edge.get('imprecise'):
                    candidate.info.update(IMPRECISE=True,BOUNDARY_STATUS='INFERRED',BOUNDARY_METHOD=edge['evidence'])
                for field,value in [('CONTEXT_ID',context),('PARENT_EVENT',aliases.get(parent,parent)),('ATOM_ID',atom_id),('REGION_ID',region)]:
                    if value:
                        combined=set(str(candidate.info.get(field,'')).split(','))|set(str(value).split(','))
                        candidate.info[field]=','.join(sorted(combined-{''}))
            return
        seen[key]=[]
        for suffix,local,remote,mate in [('a',ports[0],ports[1],'b'),('b',ports[1],ports[0],'a')]:
            position=local['position']+(local['side']=='L')
            pos2=remote['position']+(remote['side']=='L')
            info=dict(SOURCE='STRUCTURE_VIEW',ROLE='JUNCTION',JUNCTION_ID=key,
                CHR2=remote['chrom'],POS2=pos2,
                STRANDS=('+' if local['side']=='R' else '-')+('+' if remote['side']=='L' else '-'),
                RESOLUTION='PARTIAL' if partial else 'RESOLVED')
            info['EDGE_CLASS']='REARRANGEMENT' if structural else 'LOCAL_ALLELE'
            if edge.get('evidence'):
                info['BOUNDARY_METHOD']=edge['evidence']
            elif relation:
                info['BOUNDARY_METHOD']='SOURCE_LOSS_LINK'
            elif structural:
                info['BOUNDARY_METHOD']='STRUCTURAL_TEMPLATE'
            if edge.get('evidence')=='LOCAL_AQ_SOURCE_FLANKS':
                info['BOUNDARY_STATUS']='INFERRED'
            if edge.get('imprecise'):
                info['IMPRECISE']=True
            if context:
                info['CONTEXT_ID']=context
            if parent:
                info['PARENT_EVENT']=aliases.get(parent,parent)
            if atom_id:
                info['ATOM_ID']=atom_id
            if region:
                info['REGION_ID']=region
            if relation:
                info['RELOCATION_ID']=relation
            if overlap:
                info.update(OVERLAP_RESOLUTION='LOCAL_AQ',BOUNDARY_STATUS='INFERRED',OVERLAP_QUERY_BP=sum(p['overlap_bp'] for p in overlap['pairs']),
                    OVERLAP_REF_BP=sum(p['reference_overlap_bp'] for p in overlap['pairs']),
                    OVERLAP_CUT_SPAN=max(p['best_cut_span'] for p in overlap['pairs']))
            if inserted:
                outgoing=inserted if suffix=='a' else reverse_complement(inserted)
                info['BND_INSERTION']=outgoing if local['side']=='R' else reverse_complement(outgoing)
            if edge.get('query_support'):
                info['QUERY_START'],info['QUERY_END']=sorted(edge['query_support'])
            candidate=SVCandidate('BND',local['chrom'],position,0,name,info,
                filter_str='PARTIAL' if partial else 'PASS')
            candidate.id=key+'.'+suffix
            candidate.mateid=key+'.'+mate
            records.append(candidate)
            seen[key].append(candidate)
    represented=set()
    context_links={}
    for relation in bundle.get('relocations',[]):
        for edge in relation['junctions']:
            emit(edge,atom_id=relation['insertion_atom'],relation=relation['relation_id'])
        if relation.get('context_id'):
            for cid in relation['context_id'].split(','):
                context_links[cid]=relation['relation_id']
        if relation['junctions']:
            represented.add(relation['insertion_atom'])
    for context in bundle['contexts']:
        if set(context.get('source_join_atoms',[])) & represented:
            continue
        source_atoms = context.get('source_join_atoms', [])
        for edge in context.get('junctions',[]):
            owner = source_atoms[0] if len(source_atoms) == 1 and not context.get('event_id') and not edge.get('local_allele') else None
            emit(edge,context['context_id'],context.get('event_id'),atom_id=owner,
                 partial=context.get('call_filter')!='PASS' and context['resolution']!='RESOLVED',
                 region=context.get('region_id'),relation=context_links.get(context['context_id']),overlap=context.get('overlap_resolution'),
                 structural=not edge.get('local_allele') and edge.get('noncollinear',True))
        if context.get('junctions') and (context['resolution']=='RESOLVED' or context.get('overlap_resolution')):
            represented.update(context.get('source_join_atoms',[]))
    for atom in bundle['atoms']:
        if atom.get('inversion_junctions') and not atom.get('parent_event') and atom['info'].get('ALLELE_CONTEXT') != 'INCOMING_SEGMENT':
            for edge in atom['inversion_junctions']:
                emit(edge, context=edge['context_id'], atom_id=atom['atom_id'],
                     region=atom['info'].get('REGION_ID'), partial=bool(atom['info'].get('OVERLAP_RESOLUTION')))
        if atom.get('info',{}).get('ALLELE_CONTEXT')=='INCOMING_SEGMENT' or atom.get('parent_event') or atom['atom_id'] in represented or atom['type'] not in ('INS','DEL','DELINS'):
            continue
        closure=(closure_ids or {}).get(atom['atom_id'])
        if structural_only and not closure:
            continue
        parts=[p for p in atom['parts'] if p[0] in (1,2)]
        if not parts:
            qs,qe=atom['query']
            rs=min(p[0] for p in atom['reference_consumption'])
            re=max(p[1] for p in atom['reference_consumption'])
            parts=[[1 if atom['type']=='INS' else 2,qs,qe,rs,re]]
        for index,(_,qs,qe,rs,re) in enumerate(parts):
            left=dict(chrom=atom['chrom'],position=rs,side='R')
            right=dict(chrom=atom['chrom'],position=re,side='L')
            edge=junction(haplotype,name,atom['atom_id'],left,right,[qs,qe],str(index))
            overlap=next((c.get('overlap_resolution') for c in bundle['contexts']
                if c['context_id'] in atom.get('contexts',[]) and c.get('overlap_resolution')),None) if atom.get('info',{}).get('OVERLAP_RESOLUTION') else None
            emit(edge,atom_id=atom['atom_id'],region=atom.get('info',{}).get('REGION_ID'),partial=bool(overlap),overlap=overlap,structural=bool(closure),relation=closure)
    return records


def _ids(info, key):
    return {value for value in str(info.get(key, '')).split(',') if value}


def link_main_junctions(primary, paired, switches, contigs):
    """Link only emitted pairs and independently identified owners, after clustering and masking."""
    from collections import defaultdict
    from copy import copy
    from asmsv_next.vcf import numbered_candidates

    main = []
    owners_by_atom = defaultdict(set)
    for original, index in numbered_candidates(list(primary), contigs):
        # Other views can share the underlying allele. Keep per-view IDs and
        # annotations local to the main output.
        record = copy(original)
        record.info = original.info.copy()
        record.format_data = original.format_data.copy()
        record.id = original.record_id(index)
        main.append(record)
        for atom in _ids(record.info, 'ATOM_ID'):
            owners_by_atom[atom].add(record.id)
    main_ids = {c.id for c in main}
    owners_by_join = defaultdict(set)
    joins_by_owner = defaultdict(set)
    regions_with_evidence = {region for c in switches for region in _ids(c.info, 'REGION_ID')}
    for end in paired:
        key = end.info['JUNCTION_ID']
        owners = owners_by_join[key]
        owners.update(_ids(end.info, 'PARENT_EVENT') & main_ids)
        for atom in _ids(end.info, 'ATOM_ID'):
            owners.update(owners_by_atom.get(atom, ()))
        regions_with_evidence.update(_ids(end.info, 'REGION_ID'))
    for key, owners in owners_by_join.items():
        for owner in owners:
            joins_by_owner[owner].add(key)
    mirror_junction_owners(paired, owners_by_join, main_ids)
    for record in main:
        keys = joins_by_owner.get(record.id)
        if keys:
            record.info.update(JUNCTION_SCOPE='EVENT', EVENT_JUNCTIONS=','.join(sorted(keys)))
        elif _ids(record.info, 'REGION_ID') & regions_with_evidence:
            record.info['JUNCTION_SCOPE'] = 'REGION_ONLY'
        else:
            record.info['JUNCTION_SCOPE'] = 'ALLELE_ONLY'
    return main, owners_by_join


def mirror_junction_owners(records, owners_by_join, main_ids=None):
    for record in records:
        key = record.info['JUNCTION_ID']
        owners = _ids(record.info, 'PARENT_EVENT')
        if main_ids is not None:
            owners &= main_ids
        owners.update(owners_by_join.get(key, ()))
        if owners:
            record.info['PARENT_EVENT'] = ','.join(sorted(owners))
        else:
            record.info.pop('PARENT_EVENT', None)
