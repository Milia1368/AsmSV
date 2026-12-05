#!/usr/bin/env python3
"""Inspect existing CSV events or unresolved regions without changing calls.

Run from a source checkout or an environment with AsmSV installed.
The JSON output is an inspection summary, not a new detector/export schema.
"""
import argparse
import json
from pathlib import Path
import sys

source = Path(__file__).resolve().parents[2] / "src"
if source.is_dir():
    sys.path.insert(0, str(source))

from asmsv_next.cpx_export import (
    compact_record, companion, load_events, open_text, records, values,
)


def linked_rows(path, event=None, ids=(), region_id=None, junction_ids=()):
    if path is None:
        return []
    rows = []
    for fields, info, columns in records(path):
        parents = set(values(info.get("EVENT")) + values(info.get("PARENT_EVENT")))
        if ((event is not None and event in parents) or fields[2] in ids
                or region_id in values(info.get("REGION_ID"))
                or info.get("JUNCTION_ID") in junction_ids):
            rows.append(compact_record(fields, info, columns))
    return rows


def atomic_details(path, record_id, atom_ids):
    """Standalone DELINS IDs are VCF record IDs, not internal atom IDs."""
    if path is None:
        return []
    # Minimal VCFs omit ATOM_ID; the exact main-record index retains it.
    if not atom_ids:
        with open_text(path) as stream:
            for line in stream:
                record = json.loads(line)
                if (record.get("record_kind") == "VCF_RECORD"
                        and record.get("view") == "main"
                        and record.get("record_id") == record_id):
                    atom_ids.update(values(record.get("info", {}).get("ATOM_ID")))
                    break
    if not atom_ids:
        return []
    answer = []
    with open_text(path) as stream:
        for line in stream:
            bundle = json.loads(line)
            if bundle.get("record_kind") != "CONTIG":
                continue
            atoms = [a for a in bundle.get("atoms", []) if a["atom_id"] in atom_ids]
            if not atoms:
                continue
            contexts = {c for a in atoms for c in a.get("contexts", [])}
            answer.append(dict(
                query=bundle["query"], haplotype=bundle["haplotype"], atoms=atoms,
                contexts=[c for c in bundle["contexts"] if c["context_id"] in contexts]))
    return answer


def inspect_event(vcf, wanted, details):
    evidence = companion(vcf, ".events.jsonl")
    event = load_events(vcf, companion(vcf, ".components.vcf"),
                        evidence, selected=[wanted], scope="csv")[0]
    result = {k: v for k, v in event.items() if k not in ("fields", "structures")}
    result["reference_indels"] = linked_rows(companion(vcf, ".indels.vcf"), event=wanted)
    default_junctions = companion(vcf, ".rearrangement_junctions.vcf")
    junctions = default_junctions or companion(vcf, ".junctions.vcf")
    result["junction_view"] = ("rearrangement_junctions" if default_junctions else
                               "junctions" if junctions else None)
    direct = values(event["main"]["info"].get("EVENT_JUNCTIONS"))
    result["junction_records"] = linked_rows(junctions, event=wanted, junction_ids=direct)
    if details:
        result["structures"] = event["structures"]
        atom_ids = set(values(event["main"]["info"].get("ATOM_ID")))
        result["atomic_evidence"] = atomic_details(evidence, wanted, atom_ids)
    else:
        result["structures"] = [
            dict(haplotype=s["event"]["haplotype"], query=s["event"]["query_name"],
                 frame=s["context"].get("frame"), target_strand=s["context"].get("target_strand"),
                 sources=s["context"].get("source_intervals", []),
                 event_info=s["event"].get("info", {}),
                 segments=s["event"].get("segments", []),
                 junctions=s["event"].get("junctions", []))
            for s in event["structures"]]
    return result


def inspect_region(vcf, wanted):
    if wanted.startswith("CRR."):
        matches = linked_rows(vcf, ids={wanted})
        if len(matches) != 1 or matches[0]["type"] != "REGION":
            raise ValueError("Main CRR record not found: " + wanted)
        wanted = matches[0]["info"]["REGION_ID"]
    evidence = companion(vcf, ".regions.jsonl")
    region = None
    if evidence:
        with open_text(evidence) as stream:
            for line in stream:
                if wanted in line:
                    item = json.loads(line)
                    if item.get("record_kind") == "UNRESOLVED_REGION" and item.get("region_id") == wanted:
                        region = item
                        break
    bed = companion(vcf, ".regions.bed")
    projections = []
    if bed:
        with open_text(bed) as stream:
            columns = next(stream, "").lstrip("#").split()
            for line in stream:
                fields = line.rstrip("\r\n").split("\t")
                if len(fields) > 3 and fields[3] == wanted:
                    projections.append(dict(zip(columns, fields)))
    by_view = {}
    for row in (region or {}).get("vcf_records", []):
        by_view.setdefault(row["view"], set()).add(row["record_id"])
    result = dict(region_id=wanted, region=region, bed_projections=projections, records={})
    for view, suffix in (("main", ""), ("components", ".components.vcf"),
                         ("indels", ".indels.vcf"), ("rearrangement_junctions", ".rearrangement_junctions.vcf"),
                         ("junctions", ".junctions.vcf")):
        path = vcf if not suffix else companion(vcf, suffix)
        ids = by_view.get(view, set())
        rows = linked_rows(path, ids=ids, region_id=wanted)
        if rows:
            result["records"][view] = rows
        missing = ids - {r["id"] for r in rows}
        if missing:
            result.setdefault("unavailable_records", []).extend(
                dict(view=view, record_id=key) for key in sorted(missing))
    if not (region or projections or result["records"]):
        raise ValueError("Region not found in the supplied outputs: " + wanted)
    return result


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--vcf", required=True, type=Path)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--event", help="Canonical CSV report ID in the main VCF")
    group.add_argument("--region", help="REGION_ID or a main CRR record ID")
    parser.add_argument("--details", action="store_true", help="Include complete context/atom excerpts")
    args = parser.parse_args(argv)
    try:
        result = (inspect_event(args.vcf, args.event, args.details) if args.event else
                  inspect_region(args.vcf, args.region))
    except (OSError, ValueError, KeyError) as exc:
        parser.exit(2, str(exc) + "\n")
    print(json.dumps(result, ensure_ascii=False, indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
