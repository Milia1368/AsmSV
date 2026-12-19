"""VCF presentation policy. Never changes candidate detection or genotyping."""
import hashlib
import json

from asmsv_next.constants import INV_JUNCTION_FILTER

RECORD_ID_POLICY = 'asmsv-view-scoped-ids-v1'

ANNOTATION_SCHEMA = 'asmsv-sv-annotation-v12'
OUTPUT_VIEWS = ('main', 'components', 'indels', 'junctions', 'rearrangement_junctions')


def scope_record_ids(record, view):
    """Qualify row IDs and local mate references without changing event identity.

    Main IDs remain the canonical EVENT/PARENT_EVENT targets. Companion IDs
    occupy separate namespaces, including explicit PROJ/ADJ IDs whose allele
    representation can differ between views. Never mutate the source candidate.
    """
    if view not in OUTPUT_VIEWS:
        raise ValueError('Unknown VCF output view: ' + view)
    if view == 'main':
        if any(record[2].startswith(v + '.') for v in OUTPUT_VIEWS if v != 'main'):
            raise ValueError('Main record uses a reserved companion namespace: ' + record[2])
        return record
    result = list(record)
    result[2] = view + '.' + record[2]
    fields = []
    for token in record[7].split(';'):
        if token.startswith('MATEID='):
            mates = token.split('=', 1)[1].split(',')
            token = 'MATEID=' + ','.join(view + '.' + mate if mate != '.' else '.' for mate in mates)
        fields.append(token)
    result[7] = ';'.join(fields)
    return tuple(result)


BASE={'SVTYPE','END','SVLEN','RIGHT_PADDED','IMPRECISE','BOUNDARY_METHOD','JUNCTION_ID','MATEID','RNAMES','RESOLUTION','REGION_ID','RELOCATION_ID',
    'OVERLAP_RESOLUTION','OVERLAP_QUERY_BP','OVERLAP_REF_BP','OVERLAP_CUT_SPAN','PARTIAL_REASON','BOUNDARY_STATUS','ANCHOR_SELECTION','TARGET_ANCHOR_DELTA'}
SWITCH_FIELDS={'SWITCH_LOCI','SWITCH_REASON','BREAKEND_SIDE'}
LOCAL_INV_FIELDS={'RECHECK_METHOD','SUPPORT_HAPLOTYPE'}
# The reference interval underlying a CPX may be much longer than its net gain or loss.
CPX_SPANS={'INV':'INV_SPAN', 'DUP':'DUP_TEMPLATE_LEN'}
BIOLOGY=BASE|{'JUNCTION_SCOPE','EVENT_JUNCTIONS','SOURCE_SIMILARITY','DUP_TYPE','DUP_ORIENT','CPX_TYPE','CPX_COMPONENTS','CPX_INTERVALS',
    'INS_ORIGIN','SOURCE_STATE','SOURCE_STATES','SOURCE_CHR','SOURCE_START','SOURCE_END','SOURCE_ORIENT',
    'TARGET_CHR','TARGET_POS','INS_LEN','DEL_LEN','EDIT_INS_LEN','EDIT_DEL_LEN',
    'JUNCTION_INS_LEN','EVENT','PARENT_EVENT','SOURCE_SEGMENT_INDEX','EDIT_CONTEXT'}
REGIONAL={'CRR_INV_CORE','CRR_INV_BASIS','CRR_TYPES','CRR_GROUPS','CRR_JUNCTIONS','CRR_HAPLOTYPE','ROLE','QUERY_START','QUERY_END',
    'CRR_STATUS','CRR_BRANCH_MIN_MAPQ',
    'CRR_BASIS','CRR_BOUNDARY','CRR_MIN_MAPQ','CRR_REASONS','CRR_TARGET_GAP_BP','CRR_UNASSIGNED_QUERY_BP'}
RENAMES={'SUBTYPE':'DUP_TYPE','PARENT_EVENT':'EVENT','ALLELE_CONTEXT':'EDIT_CONTEXT','SOURCE':'DETECTION_METHOD'}


def normalize_info(info,kind):
    result={RENAMES.get(key,key):value for key,value in info.items() if key not in ('PARENT_EVENT','CPX_FRAMEWORK')}
    if info.get('PARENT_EVENT'):
        parents=str(info['PARENT_EVENT']).split(',')
        if len(parents)==1:
            result['EVENT']=parents[0]
        else:
            result.pop('EVENT',None)
            result['PARENT_EVENT']=info['PARENT_EVENT']
    if kind == 'CPX' and info.get('FRAME') == 'MULTISOURCE':
        # For a two-source insertion the detector measures the entire tract
        # and the target loss. Its child edits describe a different interval.
        for key in ('INS_LEN', 'DEL_LEN'):
            if key in result:
                result['TARGET_' + key] = result.pop(key)
    elif kind in ('CPX','DUP','INV'):
        for key in ('INS_LEN','DEL_LEN'):
            if key in result:
                result['EDIT_'+key]=result.pop(key)
    return result


def select_info(info,record,view='main',level='minimal'):
    kind=info['SVTYPE']
    result=normalize_info(info,kind)
    if 'PARTIAL' in record[6].split(';') and info.get('OVERLAP_RESOLUTION')=='LOCAL_AQ':
        result.setdefault('PARTIAL_REASON','OVERLAP_BOUNDARY_INFERRED')
    if level=='full':
        return result
    if level!='minimal':
        raise ValueError('Unknown VCF annotation profile: '+level)
    role=info.get('ROLE')
    parent=info.get('PARENT_EVENT')
    if view=='indels':
        allowed=BASE|{'EVENT','PARENT_EVENT','NATIVE_SVTYPE','INDEL_PROJECTION'}
    elif view in ('junctions','rearrangement_junctions'):
        allowed=BASE|{'EVENT','PARENT_EVENT'}
        if role in ('SWITCH_EVIDENCE','SINGLE_BREAKEND'):
            allowed |= SWITCH_FIELDS|{'CRR_TYPES','CRR_HAPLOTYPE','QUERY_START','QUERY_END'}
    elif view=='components':
        allowed=BASE|{'EVENT','PARENT_EVENT','SOURCE_SEGMENT_INDEX','EDIT_CONTEXT','INS_LEN','DEL_LEN',
        'INS_ORIGIN','SOURCE_STATE','SOURCE_CHR','SOURCE_START','SOURCE_END','SOURCE_ORIENT'}
    else:
        allowed=BIOLOGY | (REGIONAL if role=='REGION' else set())
    if view=='main' and kind=='CPX':
        # A templated INS can have a source length without retained-copy evidence.
        if info.get('FRAME') == 'MULTISOURCE':
            allowed = allowed | {'TEMPLATE_COUNT', 'TARGET_INS_LEN', 'TARGET_DEL_LEN'}
        span = CPX_SPANS.get(info.get('FRAME'))
        if span:
            allowed = allowed | {span}
    if view=='main' and role=='REGION':
        allowed=allowed-{'ROLE'}
    if view=='main' and record[6]==INV_JUNCTION_FILTER:
        allowed=allowed|LOCAL_INV_FIELDS
    result={key:value for key,value in result.items() if key in allowed}
    if result.get('EVENT')==record[2] and not parent:
        result.pop('EVENT',None)
    if result.get('DUP_TYPE')=='DUP':
        result.pop('DUP_TYPE')
    if record[4]=='<DUP:TANDEM>':
        result.pop('DUP_TYPE',None)
        result.pop('DUP_ORIENT',None)
    elif result.get('DUP_TYPE') in ('piDUP_FR','piDUP_RF'):
        result.pop('DUP_ORIENT',None)
    if kind not in ('DUP','CPX'):
        if kind=='INS' and view in ('main','components') and info.get('DUP_ORIENT') and 'SOURCE_ORIENT' not in result:
            result['SOURCE_ORIENT']=info['DUP_ORIENT']
        result.pop('DUP_TYPE',None)
        result.pop('DUP_ORIENT',None)
    if kind not in ('INS','CPX','DELINS') or view not in ('main','components'):
        for key in ('INS_ORIGIN','SOURCE_STATE','SOURCE_CHR','SOURCE_START','SOURCE_END','SOURCE_ORIENT'):
            result.pop(key,None)
    elif kind=='INS' and result.get('INS_ORIGIN') in (None,'UNKNOWN'):
        result.pop('INS_ORIGIN',None)
        result.pop('SOURCE_STATE',None)
    elif result.get('INS_ORIGIN')=='DUPLICATION':
        result.pop('SOURCE_STATE',None)
    # Multi-source insertion origin is meaningful on a CPX, independent of type.
    if kind=='CPX' and info.get('INS_ORIGIN')=='TEMPLATED':
        result['INS_ORIGIN']='TEMPLATED'
    if 'UNKNOWN' not in str(result.get('SOURCE_STATES','')).split(','):
        result.pop('SOURCE_STATES',None)
    if not (kind=='DUP' and info.get('DUP_MODE')!='TANDEM' or kind=='CPX' and 'DUP' in str(info.get('CPX_COMPONENTS','')).split(',')):
        result.pop('TARGET_CHR',None)
        result.pop('TARGET_POS',None)
    if info.get('ALLELE_MODEL') == 'REPLACEMENT':
        for key in ('ALLELE_MODEL','INS_LEN','DEL_LEN'):
            result[key] = info[key]
    elif kind!='DELINS':
        result.pop('INS_LEN',None)
        result.pop('DEL_LEN',None)
    for key in ('EDIT_INS_LEN','EDIT_DEL_LEN','JUNCTION_INS_LEN'):
        if str(result.get(key,'0'))=='0':
            result.pop(key,None)
    if result.get('RESOLUTION')=='RESOLVED' or record[6]=='PARTIAL' and result.get('RESOLUTION')=='PARTIAL':
        result.pop('RESOLUTION',None)
    if view!='components' and not (role=='COMPONENT' and view not in ('indels','junctions')):
        result.pop('EDIT_CONTEXT',None)
    return result


def compact_record(record,view='main',level='minimal'):
    info={}
    for token in record[7].split(';'):
        if token and token!='.':
            key,sep,value=token.partition('=')
            info[key]=value if sep else None
    selected=select_info(info,record,view,level)
    result=list(record)
    result[7]=';'.join(key if value is None else key+'='+str(value) for key,value in selected.items()) or '.'
    return tuple(result)


def header_definitions(definitions,level,view='main'):
    result=[]
    seen=set()
    descriptions={
        'DUP_TYPE':'Named duplication subtype when not already specified by ALT',
        'RNAMES':'Names of supporting assembly contigs',
        'EDIT_CONTEXT':'REFERENCE, ADDED_DUPLICATE, DUPLICATION_JUNCTION, INCOMING_SEGMENT or SOURCE_JUNCTION',
        'EVENT':'One associated canonical main-record ID; not a mutational-history claim',
        'DETECTION_METHOD':'Internal detection layer; diagnostic profile only',
        'CPX_TYPE':'AsmSV outer structural pattern; lowercase del/ins flank uppercase INV/DUP; internal edits remain in CPX_COMPONENTS; COMPLEX is the unsummarized fallback, not a filter',
        'EDIT_INS_LEN':'Inserted bp in reported component edits, excluding source templates and the complete incoming tract',
        'EDIT_DEL_LEN':'Total bp deleted by reported component edits, including loss confined to an added copy'}
    allowed=BIOLOGY|REGIONAL|SWITCH_FIELDS|LOCAL_INV_FIELDS|{'ALLELE_MODEL','NATIVE_SVTYPE','INDEL_PROJECTION'}
    if view=='main':
        allowed.update(CPX_SPANS.values())
        allowed.add('TEMPLATE_COUNT')
        result.extend([
            ('TARGET_INS_LEN', 1, 'Integer', 'Length in bp of the complete assembled two-source tract at the target after internal edits'),
            ('TARGET_DEL_LEN', 1, 'Integer', 'Target reference loss in bp in the two-source model, zero for a pure insertion'),
        ])
    for key,number,kind,description in definitions:
        renamed=RENAMES.get(key,key)
        if level=='minimal' and renamed not in allowed:
            continue
        if renamed not in seen:
            result.append((renamed,1 if renamed=='EVENT' else number,kind,descriptions.get(renamed,description)))
            seen.add(renamed)
    for original in ('INS_LEN','DEL_LEN'):
        result.append(('EDIT_'+original,1,'Integer',descriptions['EDIT_'+original]))
    result.append(('PARENT_EVENT','.','String','Multiple distinct associated main-record IDs; EVENT is used for a unique parent'))
    return result


def record_evidence(candidate,record,view,base_record_id=None):
    """An exact ID index makes omitted diagnostics recoverable from JSONL."""
    info={key:value for key,value in candidate.info.items() if key!='SEQ'}
    if candidate.pos==0 and int(record[1])==1:
        info['RIGHT_PADDED']=True
    sequence=candidate.info.get('SEQ','')
    mates = next((token.split('=', 1)[1].split(',') for token in record[7].split(';')
                  if token.startswith('MATEID=')), [])
    return dict(record_kind='VCF_RECORD',view=view,record_id=record[2],
        base_record_id=base_record_id if base_record_id is not None else record[2],
        mate_ids=mates,svtype=candidate.type,
        chromosome=record[0],position=int(record[1]),end=candidate.end+int(info.get('RIGHT_PADDED',False)),length=candidate.sv_len,
        genotype=candidate.genotype,format_data=candidate.format_data.copy(),haplotype_support=sorted(candidate.sources),filter=record[6],info=info,sequence_length=len(sequence),
        sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
        allele_sha256=hashlib.sha256(json.dumps([record[3],record[4]],separators=(',',':')).encode()).hexdigest())
