"""Sequence-compatible source/target links among observed same-haplotype edits.

These relations assert an observed source deletion and matching inserted DNA.
Uniqueness is scoped to observed deletions, never to the entire genome or to a
unique mutational history. Original component calls and atoms are preserved.
"""
from bisect import bisect_right
from collections import defaultdict
import edlib
import hashlib
import json
from pathlib import Path
from asmsv_next.allele_normalization import shifted_insertion
from asmsv_next.sequence_check import reverse_complement
from asmsv_next.config import SVConfig
from asmsv_next.structural_detection import identifier,junction

MAX_LINK_BASES=2000000
MAX_BOUNDARY_SHIFT=15


def base_counts(sequence):
    """Exact rotation invariant on validated ACGT strings, in A/C/G/T order."""
    a, c, g = sequence.count('A'), sequence.count('C'), sequence.count('G')
    return a, c, g, len(sequence) - a - c - g


def rotation_key(sequence):
    """Booth's linear minimal rotation, used only to index possible matches."""
    doubled=sequence+sequence
    n=len(sequence)
    a,b,k=0,1,0
    while a<n and b<n and k<n:
        x,y=doubled[a+k],doubled[b+k]
        if x==y:
            k+=1
            continue
        if x>y:
            a+=k+1
            if a==b:
                a+=1
        else:
            b+=k+1
            if a==b:
                b+=1
        k=0
    start=min(a,b)
    return hashlib.sha256(doubled[start:start+n].encode()).hexdigest()


def matching_shifts(sequence,source):
    if sequence==source:
        return [0]
    if len(sequence)!=len(source):
        return []
    n=len(sequence)
    doubled=sequence+sequence
    answer=[]
    for shift in range(1,min(MAX_BOUNDARY_SHIFT,n-1)+1):
        if doubled[shift:shift+n]==source:
            answer.append(shift)
        if doubled[n-shift:2*n-shift]==source:
            answer.append(-shift)
    return sorted(set(answer),key=lambda x:(abs(x),x))


def deletion_variants(reference,deletion,sequence):
    """Bounded donor shifts proven to leave the full deleted allele equal."""
    yield deletion.pos,deletion.end,sequence,0
    n=len(sequence)
    chrom=deletion.chrom
    s,e=deletion.pos,deletion.end
    for distance in range(1,min(MAX_BOUNDARY_SHIFT,n-1)+1):
        for sign in (-1,1):
            delta=sign*distance
            if s+delta<0:
                continue
            a,b=(s,s+distance) if sign==1 else (s-distance,s)
            c,d=(e,e+distance) if sign==1 else (e-distance,e)
            first=reference.fetch(chrom,a,b).upper()
            last=reference.fetch(chrom,c,d).upper()
            if len(first)!=distance or len(last)!=distance or first!=last or any(x not in 'ACGT' for x in first):
                continue
            rotated=sequence[distance:]+last if sign==1 else first+sequence[:-distance]
            yield s+delta,e+delta,rotated,delta


def anchored_source_links(calls,haplotype,reference):
    """Compare only independently localized donor losses and incoming sequences.

    The source interval is carried by selected donor blocks. Reciprocal coverage
    bounds shifted or nested donor candidates before fetching DNA. The predicted
    orientation must meet the full-length similarity floor and beat its reverse.
    Physical joins already retain their observed ports and connector sequences.
    """
    losses=defaultdict(list)
    for c in calls:
        if c.info.get('ALLELE_MODEL')=='REPLACEMENT':
            continue
        if c.type=='DEL' and c.filter=='PASS' and c.info.get('ROLE') not in ('COMPONENT','PROJECTION'):
            losses[c.chrom].append(c)
    index={}
    for chrom,rows in losses.items():
        rows.sort(key=lambda c:c.pos)
        index[chrom]=([c.pos for c in rows],rows)
    pending=[]
    for c in calls:
        info=c.info
        seq=c.source_payload
        if (not seq or c.filter!='PASS' or info.get('SOURCE_STATE')!='UNKNOWN'
                or info.get('SOURCE_CHR')==c.chrom or seq.strip('ACGT')):
            continue
        chrom=info['SOURCE_CHR']
        if chrom not in index:
            continue
        start,end=info['SOURCE_START'],info['SOURCE_END']
        if min(end-start,len(seq))<=0 or max(end-start,len(seq))>MAX_LINK_BASES:
            continue
        starts,rows=index[chrom]
        # A passing interval cannot start farther away than 1/4 of source span.
        lo=bisect_right(starts,start-(end-start)//4-1)
        hi=bisect_right(starts,end)
        matches={}
        for d in rows[lo:hi]:
            n=d.end-d.pos
            shared=min(end,d.end)-max(start,d.pos)
            if shared*5<4*max(n,end-start) or min(n,len(seq))*5<4*max(n,len(seq)):
                continue
            dna=reference.fetch(chrom,d.pos,d.end).upper()
            if len(dna)!=n or dna.strip('ACGT'):
                continue
            other=reverse_complement(dna)
            if info['SOURCE_ORIENT']=='INVERTED':
                dna,other=other,dna
            width=max(len(seq),n)
            limit=width//5
            if seq==dna:
                edits=0
            elif width>SVConfig.SEED_MAX_BASES:
                # Exact equality is cheap at any supported length. Defer long
                # nonidentical comparisons beyond the residual alignment budget.
                info['SOURCE_ISSUE']='SOURCE_COMPARISON_BUDGET'
                matches[('budget',d.pos,d.end)]=None
                continue
            else:
                edits=edlib.align(seq,dna,mode='NW',task='distance',k=limit)['editDistance']
            if not 0<=edits<=limit:
                continue
            opposite=0 if seq==other else (-1 if edits==0 else edlib.align(seq,other,mode='NW',task='distance',k=edits)['editDistance'])
            matches[(d.pos,d.end)]=(d,1-edits/width) if opposite<0 else None
        if len(matches)!=1 or None in matches.values():
            if matches and 'SOURCE_ISSUE' not in info:
                info['SOURCE_ISSUE']='OBSERVED_DELETION_SOURCE_AMBIGUOUS'
            continue
        d,identity=next(iter(matches.values()))
        pending.append((c,d,identity))
    # Multiple distinct targets compete for the same observed loss.
    targets=defaultdict(set)
    for c,d,_ in pending:
        targets[d.chrom,d.pos,d.end].add((c.chrom,c.pos,c.end))
    relations=[]
    for c,d,identity in pending:
        if len(targets[d.chrom,d.pos,d.end])!=1:
            c.info['SOURCE_ISSUE']='MULTIPLE_TARGETS_FOR_OBSERVED_LOSS'
            continue
        atom=c.info.get('ATOM_ID') or c.id
        link=identifier('RELOC',haplotype,atom,d.info.get('ATOM_ID',d.id),d.chrom,d.pos,d.end,c.chrom,c.pos,c.info['SOURCE_ORIENT'])
        c.info.update(RELOCATION_ID=link,SOURCE_STATE='REMOVED',SOURCE_SIMILARITY=identity,
                      SOURCE_SEARCH_SCOPE='ANCHORED_HAPLOTYPE_DELETION')
        previous=set(d.info.get('RELOCATION_ID','').split(','))-{''}
        d.info['RELOCATION_ID']=','.join(sorted(previous|{link}))
        relations.append(dict(record_kind='RELOCATION',relation_id=link,haplotype=haplotype,
            scope='ANCHORED_HAPLOTYPE_DELETION',evidence='ALIGNED_SOURCE_AND_OBSERVED_DELETION',
            historical_mechanism='UNDETERMINED',source=[d.chrom,d.pos,d.end,c.info['SOURCE_ORIENT']],
            aligned_source=[d.chrom,c.info['SOURCE_START'],c.info['SOURCE_END']],
            target=[c.chrom,c.pos],target_queries=sorted(c.read_names),
            source_similarity=identity,insertion_atom=atom,deletion_atom=d.info.get('ATOM_ID'),
            context_id=c.info.get('CONTEXT_ID'),junctions=[]))
    return relations


def link_relocations(calls,haplotype,reference,structure_dir=None,*,by_contig=None):
    # Exact source matching (including rotations) preserves sequence length.
    # First identify eligible INS lengths; unrelated DELs need no FASTA read,
    # reverse complement or minimal-rotation index. Keep original call order.
    relations=anchored_source_links(calls,haplotype,reference)
    insertions=[]
    lengths=set()
    target_counts=set()
    for insertion in calls:
        if insertion.info.get('ALLELE_MODEL')=='REPLACEMENT':
            continue
        if insertion.source_payload is not None:
            continue
        if insertion.type!='INS' or insertion.filter!='PASS' or insertion.info.get('ROLE') in ('COMPONENT','PROJECTION'):
            continue
        if insertion.info.get('SOURCE_STATE')=='RETAINED' or insertion.info.get('TOPOLOGY')=='DUP':
            continue
        sequence=insertion.info.get('SEQ','').upper()
        if not 0<len(sequence)<=MAX_LINK_BASES or sequence.strip('ACGT'):
            continue
        counts=base_counts(sequence)
        insertions.append((insertion,sequence,counts))
        lengths.add(len(sequence))
        target_counts.add(counts)
    if not insertions and not relations:
        return []
    index=defaultdict(list)
    indexed_counts=set()
    for call in calls:
        if call.info.get('ALLELE_MODEL')=='REPLACEMENT':
            continue
        if call.type!='DEL' or call.filter!='PASS' or call.info.get('ROLE') in ('COMPONENT','PROJECTION'):
            continue
        if call.end-call.pos not in lengths:
            continue
        sequence=reference.fetch(call.chrom,call.pos,call.end).upper()
        if len(sequence)!=call.end-call.pos or sequence.strip('ACGT'):
            continue
        counts=base_counts(sequence)
        if counts in target_counts:
            indexed_counts.add(counts)
            index[(len(sequence),rotation_key(sequence))].append((call,sequence,'DIRECT'))
        if counts[::-1] in target_counts:
            indexed_counts.add(counts[::-1])
            inverse=reverse_complement(sequence)
            index[(len(sequence),rotation_key(inverse))].append((call,inverse,'INVERTED'))
    by_query=defaultdict(list)
    for relation in relations:
        for query in relation['target_queries']:
            by_query[query].append(relation)
    for insertion,sequence,counts in insertions:
        if counts not in indexed_counts:
            continue
        candidates=[]
        for deletion,original_source,orientation in index.get((len(sequence),rotation_key(sequence)),[]):
            # A same-locus replacement is not evidence of a distant relocation.
            if deletion.chrom==insertion.chrom and deletion.pos<=insertion.pos<=deletion.end:
                continue
            direct=original_source if orientation=='DIRECT' else reverse_complement(original_source)
            for start,end,dna,donor_shift in deletion_variants(reference,deletion,direct):
                source=dna if orientation=='DIRECT' else reverse_complement(dna)
                for shift in matching_shifts(sequence,source):
                    target=insertion.pos+shift
                    if shifted_insertion(reference,insertion.chrom,insertion.pos,sequence,target)!=source:
                        continue
                    candidates.append((deletion,source,orientation,target,shift,start,end,donor_shift))
                    break
        unique={}
        for match in sorted(candidates,key=lambda m:(abs(m[4])+abs(m[7]),abs(m[4]),m[4],m[7])):
            d,_,o,*_=match
            unique.setdefault((d.chrom,d.pos,d.end,o),match)
        if len(unique)!=1:
            if len(unique)>1:
                insertion.info.update(SOURCE_ISSUE='OBSERVED_DELETION_SOURCE_AMBIGUOUS',SOURCE_SEARCH_SCOPE='HAPLOTYPE_DELETION_CANDIDATES')
            continue
        deletion,source,orientation,target,shift,start,end,donor_shift=next(iter(unique.values()))
        link=identifier('RELOC',haplotype,insertion.info.get('ATOM_ID',insertion.id),deletion.info.get('ATOM_ID',deletion.id),deletion.chrom,start,end,insertion.chrom,target,orientation)
        insertion.info.update(RELOCATION_ID=link,SOURCE_STATE='REMOVED',INS_ORIGIN='TEMPLATED',
            SOURCE_CHR=deletion.chrom,SOURCE_START=start,SOURCE_END=end,SOURCE_ORIENT=orientation,
            SOURCE_SEARCH_SCOPE='HAPLOTYPE_DELETION_CANDIDATES',TARGET_CHR=insertion.chrom,TARGET_POS=target)
        previous=set(str(deletion.info.get('RELOCATION_ID','')).split(','))-{''}
        deletion.info['RELOCATION_ID']=','.join(sorted(previous|{link}))
        incoming=dict(chrom=deletion.chrom,position=start if orientation=='DIRECT' else end,side='L' if orientation=='DIRECT' else 'R')
        outgoing=dict(chrom=deletion.chrom,position=end if orientation=='DIRECT' else start,side='R' if orientation=='DIRECT' else 'L')
        edges=[junction(haplotype,','.join(sorted(insertion.read_names)),link,dict(chrom=insertion.chrom,position=target,side='R'),incoming),
               junction(haplotype,','.join(sorted(insertion.read_names)),link,outgoing,dict(chrom=insertion.chrom,position=target,side='L'))]
        relation=dict(record_kind='RELOCATION',relation_id=link,haplotype=haplotype,
            scope='HAPLOTYPE_DELETION_CANDIDATES',evidence='EXACT_SEQUENCE_AND_OBSERVED_SOURCE_DELETION',
            historical_mechanism='UNDETERMINED',source=[deletion.chrom,start,end,orientation],
            original_source=[deletion.chrom,deletion.pos,deletion.end],source_boundary_shift=donor_shift,
            target=[insertion.chrom,target],target_boundary_shift=shift,
            insertion_atom=insertion.info.get('ATOM_ID'),deletion_atom=deletion.info.get('ATOM_ID'),
            inserted_sequence_sha256=hashlib.sha256(sequence.encode()).hexdigest(),
            linked_sequence_sha256=hashlib.sha256(source.encode()).hexdigest(),junctions=edges)
        relations.append(relation)
        for query in insertion.read_names:
            by_query[query].append(relation)
    if by_contig is not None:
        by_contig.update(((haplotype,query),links) for query,links in by_query.items())
    if structure_dir and by_query:
        for path in Path(structure_dir).glob(haplotype+'_*.json'):
            bundle=json.loads(path.read_text())
            links=by_query.get(bundle['query'],[])
            if not links:
                continue
            bundle['relocations']=links
            # Derived links supersede a flattened insertion adjacency only in
            # the adjacency projection; the original atoms remain in JSON.
            path.write_text(json.dumps(bundle,ensure_ascii=False,allow_nan=False)+'\n')
    return relations
