"""Expose interchromosomal alignment switches without asserting a mate relationship."""
from collections import defaultdict

from asmsv_next.structural_detection import identifier
from asmsv_next.structures import SVCandidate


def interchromosomal_switches(region):
    rejected = region.get('unretained_transitions', ())
    if not rejected:
        return
    occurrences = {o['occurrence_id']: o for o in region['observed_path']}
    for transition in rejected:
        left = occurrences[transition['left_occurrence']]
        right = occurrences[transition['right_occurrence']]
        if left['reference'][0] != right['reference'][0]:
            yield transition, left, right


def alignment_end(occurrence, outgoing):
    port = occurrence['exit' if outgoing else 'entry']
    if port is not None:
        return port['chrom'], port['position'], port['side']
    chrom, start, end, strand = occurrence['reference']
    right = (strand == '+') == outgoing
    return chrom, end if right else start, 'R' if right else 'L'


class SwitchEvidence:
    """Keep compact rejected observations and index exact joins from independent contigs."""
    def __init__(self, contigs, mask):
        self.contigs = contigs
        self.mask = mask
        self.observations = []
        self.support = defaultdict(set)

    def position(self, port):
        chrom, cut, side = port
        return max(1, min(self.contigs[chrom], cut + (side == 'L')))

    def visible(self, ports):
        return all(self.contigs[p[0]] and not self.mask.is_overlapped(
            p[0], self.position(p)-1, self.position(p)) for p in ports)

    def collect(self, bundle):
        origin = (bundle['haplotype'], bundle['query'])
        for context in bundle.get('contexts', ()):
            for edge in context.get('junctions', ()):
                if (edge.get('evidence') != 'SELECTED_PATH_EXACT_PORTS'
                        or edge.get('adjacency_status') != 'OBSERVED' or not edge.get('noncollinear')):
                    continue
                ports = [(p['chrom'], p['position'], p['side']) for p in (edge['left'], edge['right'])]
                if self.visible(ports):
                    for p in ports:
                        self.support[p].add(origin)
        for region in bundle.get('regions', ()):
            for transition, left, right in interchromosomal_switches(region):
                ports = (alignment_end(left, True), alignment_end(right, False))
                if not self.visible(ports):
                    continue
                key = identifier('SWITCH', region['region_id'], transition['left_occurrence'],
                                 transition['right_occurrence'])
                self.observations.append((key, origin, region['region_id'], ports,
                    tuple(transition.get('terminal_exact', (False, False))),
                    transition['query'], transition['reason']))

    def records(self):
        for key, origin, region_id, ports, exact, span, reason in self.observations:
            # The two boundary coordinates are reported in assembly traversal order.
            loci = ','.join(f'{p[0]}:{self.position(p)}:{p[2]}' for p in ports)
            info = dict(SWITCH_LOCI=loci, SWITCH_REASON=reason, REGION_ID=region_id,
                        CRR_TYPES='TRA:INTER', CRR_HAPLOTYPE=origin[0],
                        QUERY_START=min(span), QUERY_END=max(span))
            supported = [i for i, p in enumerate(ports) if exact[i] and self.support.get(p,set()) - {origin}]
            if not supported:
                candidate = SVCandidate('REGION', ports[0][0], self.position(ports[0]), 0,
                    origin[1], dict(info, ROLE='SWITCH_EVIDENCE'), filter_str='UNVERIFIED_SWITCH')
                candidate.id = key
                yield candidate
            for i in supported:
                port = ports[i]
                candidate = SVCandidate('BND', port[0], self.position(port), 0, origin[1],
                    dict(info, ROLE='SINGLE_BREAKEND', BREAKEND_SIDE=port[2]), filter_str='SINGLE_BREAKEND')
                candidate.id = key + ('.left' if i == 0 else '.right')
                yield candidate
