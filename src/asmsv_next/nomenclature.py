"""Observable structure names and a consistent CPX annotation contract.

CPX/DELINS are declared caller extensions, not additional core VCF ALT types.
COPY is never an emitted variant class. Unknown nomenclature is independent of
whether the selected structure is fully resolved.
"""


def duplication_metadata(source_chrom,start,end,target_chrom,target,orientation,
                         precise=True):
    adjacent=source_chrom==target_chrom and target in (start,end)
    if adjacent and orientation=='DIRECT' and precise:
        mode,subtype='TANDEM','DUP:TANDEM'
    elif adjacent:
        mode='ADJACENT'
        subtype=('piDUP_FR' if target==end else 'piDUP_RF') if orientation=='INVERTED' and precise else 'DUP'
    else:
        mode,subtype='DISPERSED','dDUP'
    return dict(TOPOLOGY='DUP',DUP_MODE=mode,DUP_ORIENT=orientation,SUBTYPE=subtype,
        SOURCE_CHR=source_chrom,SOURCE_START=start,SOURCE_END=end,
        TARGET_CHR=target_chrom,TARGET_POS=target)


def complex_metadata(frame,sources,children):
    """Outer pattern in CPX_TYPE; full type inventory in CPX_COMPONENTS.

    Local inventories start with the frame and then coordinate-sorted edits.
    Internal edits never become flanking operations in the outer pattern.
    """
    components=['INV' if frame=='INV' else 'DUP'] if frame in ('INV','DUP') else []
    intervals=[]
    for source in sources:
        chrom,start,end=source[:3]
        if components and end>start:
            intervals.append(f'{components[0]}_{chrom}:{start+1}-{end}')
    for atom in sorted(children,key=lambda a:(a.candidate.chrom,a.candidate.pos,a.candidate.end,a.candidate.type)):
        kind=atom.candidate.type
        components.extend(['DEL','INS'] if kind=='DELINS' else [kind])
        if kind in ('DEL','DELINS'):
            for start,end in atom.reference_parts:
                if end>start:
                    intervals.append(f'DEL_{atom.candidate.chrom}:{start+1}-{end}')
    framework=complex_framework(frame,sources,children)
    subtype='COMPLEX'
    if framework:
        middle=framework.index(frame)
        # Keep a short structural class, not an arbitrarily long list of
        # flanking edits. Repeated edits remain in the full inventory.
        flanks=(framework[:middle],framework[middle+1:])
        if all(len(side)==len(set(side)) for side in flanks):
            subtype=''.join(k if k in ('INV','DUP') else k.lower() for k in framework)
    info=dict(CPX_TYPE=subtype,CPX_COMPONENTS=','.join(components))
    if intervals:
        info['CPX_INTERVALS']=','.join(intervals)
    return info


def complex_identity_type(frame,sources,children):
    """Frozen v1 EVENT fingerprint term, not an exported classification.

    Keep existing event IDs when a descriptive CPX_TYPE is improved. This
    legacy discriminator is used only by the identifier, never for detection,
    displayed annotations or structural validation.
    """
    subtype='COMPLEX'
    if frame=='INV' and len(sources)==1 and children and all(a.candidate.type=='DEL' for a in children):
        chrom,start,end=sources[0][:3]
        left=right=False
        internal=False
        for atom in children:
            if atom.candidate.chrom!=chrom:
                internal=True
                continue
            for a,b in atom.reference_parts:
                if b<=start:
                    left=True
                elif a>=end:
                    right=True
                else:
                    internal=True
        if not internal:
            subtype='delINVdel' if left and right else 'delINV' if left else 'INVdel' if right else 'COMPLEX'
    return subtype


def complex_framework(frame,sources,children):
    """Outer pattern used for CPX_TYPE, separate from its nested edits.

    INV flanks are ordered on the reference, independent of contig strand.
    The full component list remains the internal identity/genotyping contract;
    CPX_INTERVALS and child records retain all component geometry.
    """
    if frame not in ('INV','DUP') or len(sources)!=1:
        return None
    chrom,start,end=sources[0][:3]
    if frame=='DUP':
        # A copy-local loss must not look like a deletion of the source locus.
        # An explicit tandem-copy junction insertion remains an outer edit.
        junctions=[a for a in children if a.candidate.info.get('SOURCE')=='DUP_JUNCTION']
        left=sum(a.candidate.pos<=start for a in junctions)
        right=len(junctions)-left
        return ['INS']*left+['DUP']+['INS']*right
    left=[]
    right=[]
    for atom in children:
        c=atom.candidate
        if c.chrom!=chrom:
            return None
        if c.type not in ('INS','DEL','DELINS'):
            return None
        parts=[]
        if c.type in ('DEL','DELINS'):
            parts.extend((a,b,'DEL') for a,b in atom.reference_parts if b>a)
        if c.type in ('INS','DELINS'):
            parts.append((c.pos,c.pos,'INS'))
        for a,b,kind in parts:
            if b<=start:
                left.append((a,b,kind))
            elif a>=end:
                right.append((a,b,kind))
            elif not start<=a<=b<=end:
                # Do not invent a split for an edit crossing a frame boundary.
                return None
    def order(p):
        return p[0], 0 if p[2] == 'DEL' else 1, p[1]
    return [k for a,b,k in sorted(left,key=order)]+['INV']+[k for a,b,k in sorted(right,key=order)]
