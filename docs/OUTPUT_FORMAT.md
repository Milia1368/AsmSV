# AsmSV output format

AsmSV 1.8.5.dev1 writes VCF 4.2 with annotation schema `asmsv-sv-annotation-v9`. Each VCF header identifies the caller version, annotation profile, output view and field definitions. Start with the main VCF for an allele, the rearrangement VCF for a junction, or the regional BED for an incompletely resolved locus.

## Files

Suffixes are appended to the complete output name. With `-o calls.vcf`, for example, the edit file is `calls.vcf.components.vcf`.

Use `-o calls.vcf.gz` for a BGZF-compressed main VCF. Companion VCFs remain plain text, for example `calls.vcf.gz.components.vcf`. Use `tabix -p vcf calls.vcf.gz` for indexed access. When replacing an indexed main VCF at the same prefix, AsmSV rebuilds its existing TBI or CSI index.

| Output | Unit and use |
| --- | --- |
| `calls.vcf` | One main allele record for an independent SV or composite event. Regional annotations appear separately with `FILTER=CRR`. |
| `.components.vcf` | An explicit edit assigned to a parent event. A parent can have several components. Some structural features, such as the inversion underlying a CPX, are described on the parent itself. |
| `.indels.vcf` | An insertion or deletion expressed relative to the reference. For example, a tandem duplication can project to one insertion at its target. Edits confined to an added copy do not imply deletion or insertion at the original source locus. |
| `.rearrangement_junctions.vcf` | Supported physical rearrangement junctions and filtered observations of uncertain interchromosomal switches. See the three evidence classes below. |
| `.regions.bed` | One reference projection of an incompletely resolved region. The target, member alignments and sources may occupy separate rows, even on different chromosomes. Group rows by `REGION_ID` to count regions. |
| `.genotypes.json` | Counts of complete, partial, phased and filtered genotypes, with denominators by view. |
| `.run.json`, `.preset.json`, `.resources.json`, `.log` | Completion status, inputs, configuration, resource use and progress. |

With **`--write-evidence`** the caller also writes three companion files.

| Additional output | Use |
| --- | --- |
| `.events.jsonl` | Records linking emitted VCF rows to contigs, events, contexts, edits and alignments |
| `.regions.jsonl` | Region boundaries, source groups, individual junction checks and reasons for incomplete resolution |
| `.junctions.vcf` | Full paired-junction projection, including ordinary local indel adjacencies |

## Variant and annotation types

- **INS, DEL, INV** describe an inserted, deleted or inverted segment. A source-annotated INS may have a reference location and inverted orientation when the inserted segment aligns there.
- **DUP** requires independent evidence that the source copy remains. A direct, precisely adjacent added copy with no unexplained junction sequence uses `ALT=<DUP:TANDEM>` and `SVTYPE=DUP`. The source and target can be separate loci.
- **DELINS** describes replacement at one locus. Read the inserted and deleted lengths separately. Equal lengths give zero net change.
- **CPX** describes a supported joint structure, such as an inversion with an internal deletion or a two-source insertion. Read the parent for the framework and the components for individually localized edits.
- **REGION** with `FILTER=CRR` in the main VCF describes a candidate rearrangement region. Its genotype is `./.`. Count region annotations separately from SV alleles.
- **BND** appears in the junction files. Two reciprocal breakends encode one adjacency. Two supported adjacencies can delimit a single inserted segment.

## Record links and JSONL lookup

Start from the main record's **ID column**. An ID beginning with `EVENT.` can itself identify a top-level event. Component `INFO/EVENT` points to a single parent ID and `PARENT_EVENT` lists shared parents. The ID prefix alone does not establish parentage.

| Question | Lookup |
| --- | --- |
| Which edits belong to this allele? | Match the main ID to `EVENT` or a member of `PARENT_EVENT` in `.components.vcf`. |
| Which junctions belong to it? | With `JUNCTION_SCOPE=EVENT`, match the main allele's `EVENT_JUNCTIONS` to `JUNCTION_ID` in the rearrangement VCF. Use reciprocal `MATEID` values to pair the two rows. |
| What does `REGION_ONLY` mean? | Search for the same `REGION_ID`. There is junction or switch evidence in the region, but its assignment to this allele remains uncertain. |
| What does `ALLELE_ONLY` mean? | This allele has neither an event-specific junction nor a regional observation linked in the default rearrangement VCF. Interpret the allele using its own FILTER and GT. |
| What belongs to a CRR? | Match `INFO/REGION_ID` to BED column 4, region-linked VCF rows and optional JSONL `region_id`. The main row ID (`CRR.…`) and the region key (`REGION.…`) serve different purposes. |

A companion row has a view-specific ID. Use `MATEID` inside its own VCF, `JUNCTION_ID` across junction VCFs and `(view, record_id)` to look up a `VCF_RECORD` in the event JSONL. Use files from the same run.

### Reading uncertain interchromosomal switches

| Evidence | Record in the default rearrangement VCF | Counting |
| --- | --- | --- |
| Both ends of an adjacency are supported | Reciprocal BND rows with `MATEID` and a shared `JUNCTION_ID`. FILTER can be PASS or PARTIAL. | One junction per pair |
| Only one end is independently corroborated | `FILTER=SINGLE_BREAKEND`, `SVTYPE=BND`, ALT such as `G.` or `.G`, with no mate | One single-end observation |
| Adjacent alignments switch chromosomes but the physical join could not be verified | `FILTER=UNVERIFIED_SWITCH`, `SVTYPE=REGION`, `ALT=<REGION>`. `SWITCH_LOCI` gives both boundaries and `SWITCH_REASON` the reason. | One candidate switch |

A single cross-chromosome adjacency establishes a connection at one side. To interpret a complete relocation, examine its other junction and any independently supported donor loss. When comparing to paired-junction truth, specify the accepted filters and require reciprocal mates.

## Unresolved-region annotations

AsmSV records the reason and available local evidence for each incompletely resolved branch. The BED lists the intervals that can be projected onto the reference. The main VCF adds a CRR summary when the region has a candidate source group, a locatable target interval or backbone boundary, and at least one of three signals: a verified non-collinear adjacency, a qualifying conflict between high-quality alignments over the same assembly bases, or an unverified interchromosomal switch. Independently supported alleles in the region retain their own records and genotypes. [Worked HG002 example](CRR_EXAMPLE.md)

## Coordinates

VCF POS is 1-based. Most sequence alleles include a padding base. BED, query spans, `SOURCE_START/END` and structural JSON intervals are 0-based, half-open. `TARGET_POS` is an interbase cut. `CPX_INTERVALS` and source bounds inside `CRR_GROUPS` use **1-based inclusive** coordinates. Compare like coordinate systems before interpreting a one-base discrepancy.

At the first reference base, a literal INS, DEL or DELINS with a following reference base uses that base as right padding (`POS=1`, `RIGHT_PADDED`). For example, deletion of reference bases 1–50 uses bases 1–51 as REF and base 51 as ALT. An adjacency to a virtual chromosome end has a breakend at position 0 or chromosome length plus one. [VCF 4.2 specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf)

## Genotypes

`GT` gives the allele dosage, sample `FT` flags limitations in the genotype evidence, and `PS` delimits supported local phase. A PASS variant can carry a genotype warning. [Genotype fields and policies](ANNOTATION_FIELDS.md#genotypes)

## CSV browser and VERIX export

Use `asmSV-cpx` to browse composite alleles and their components. For a step-by-step example, supported layouts and the coordinate-export format, see [Visualization and export](VISUALIZATION.md). The [annotation reference](ANNOTATION_FIELDS.md) covers conditional fields, source and copy orientation, local edits, and optional evidence.
