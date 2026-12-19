"""Read each contig bundle once and spool unchanged evidence in output order."""

import json
from pathlib import Path
import time

from asmsv_next.output_views import junction_candidates
from asmsv_next.switch_evidence import SwitchEvidence
from asmsv_next.regional_annotations import unmasked_region_record


def _collect_junctions(data, aliases, mask, closures, structural_only):
    pairs = junction_candidates(data, aliases, structural_only=structural_only, closure_ids=closures)
    if not mask.is_active:
        return pairs
    excluded = {c.info['JUNCTION_ID'] for c in pairs if mask.is_overlapped(c.chrom, c.pos - 1, c.pos)}
    return [c for c in pairs if c.info['JUNCTION_ID'] not in excluded]


def prepare_evidence(
    structure_dir, aliases, contigs, mask, relocations, include_regions=True, include_junctions=False, detailed=True
):
    """Keep at most one decoded bundle; never cache whole-genome JSON in RAM.

    Relocations are overlaid at serialization time instead of rewriting worker
    bundles. The final EVENT_ALIASES / RELOCATION / VCF_RECORD / CONTIG ordering
    is preserved by appending the contig spool after the VCF record maps.
    """
    started = time.perf_counter()
    folder = Path(structure_dir)
    contig_spool = folder / 'contigs.spool.jsonl'
    region_spool = folder / 'regions.spool.jsonl'
    records = []
    junction_haps = {h: [] for h in ('hap1', 'hap2', 'structural_hap1', 'structural_hap2')}
    bundle_count = region_count = 0
    collection_seconds = 0.0
    switches = SwitchEvidence(contigs, mask)
    closures = {}
    for links in relocations.values():
        for link in links:
            if link.get('deletion_atom'):
                closures[link['deletion_atom']] = link['relation_id']
    with (
        contig_spool.open('w', buffering=4 * 1024 * 1024) as output,
        region_spool.open('w', buffering=4 * 1024 * 1024) as regions,
    ):
        for path in sorted(folder.glob('*.json')):
            data = json.loads(path.read_text())
            bundle_count += 1
            links = relocations.get((data['haplotype'], data['query']), [])
            if links:
                data['relocations'] = links
            data['record_kind'] = 'CONTIG'
            if detailed:
                output.write(json.dumps(data, ensure_ascii=False, allow_nan=False) + '\n')
            for region in data.get('regions', []):
                regions.write(json.dumps(region, ensure_ascii=False, allow_nan=False) + '\n')
                region_count += 1
                if include_regions or region.get('local_inversion_candidate'):
                    tick = time.perf_counter()
                    candidate = unmasked_region_record(region, contigs, mask, include_regions)
                    if candidate is not None:
                        records.append(candidate)
                    collection_seconds += time.perf_counter() - tick
            if include_junctions:
                switches.collect(data)
                # Build the structural subset from structural evidence alone.
                # A coincident ordinary indel may add provenance to the full view.
                h = data['haplotype']
                junction_haps['structural_' + h].extend(_collect_junctions(data, aliases, mask, closures, True))
                if detailed:
                    junction_haps[h].extend(_collect_junctions(data, aliases, mask, closures, False))
            # Drop the full decoded object before parsing the next bundle.
            del data
    junction_haps['switch_evidence'] = list(switches.records())
    stats = dict(
        policy='single-pass-contig-evidence',
        bundles_read=bundle_count,
        regions=region_count,
        seconds=time.perf_counter() - started,
        region_conversion_seconds=collection_seconds,
    )
    return contig_spool, region_spool, records, junction_haps, stats
