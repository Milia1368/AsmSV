# AsmSV output format

AsmSV writes VCF 4.2 with annotation schema `asmsv-sv-annotation-v12`. Each VCF header identifies the caller version, annotation profile, output view and field definitions. Start with the main VCF for an allele, the rearrangement VCF for a junction, or the regional BED for an incompletely resolved locus.

## Files

Suffixes are appended to the complete output name. With `-o calls.vcf`, for example, the edit file is `calls.vcf.components.vcf`.

Use `-o calls.vcf.gz` for a BGZF-compressed main VCF. Companion VCFs remain plain text, for example `calls.vcf.gz.components.vcf`. Use `tabix -p vcf calls.vcf.gz` for indexed access. When replacing an indexed main VCF at the same prefix, AsmSV rebuilds its existing TBI or CSI index.

| Output | Unit and use |
| --- | --- |
| `calls.vcf` | Independent SVs and composite alleles, filtered inversion observations per input haplotype, and candidate regions with `FILTER=CRR`. |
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

AsmSV uses caller-defined classes including `CPX`, `DELINS` and `REGION`. Use `##asmsvView` and `##asmsvAnnotationProfile` to identify the file and its level of detail.

- **INS, DEL, INV** describe an inserted, deleted or inverted segment. A source-annotated INS may have a reference location and inverted orientation when the inserted segment aligns there.
- **DUP** requires independent evidence that the source copy remains. A direct, precisely adjacent added copy with no unexplained junction sequence uses `ALT=<DUP:TANDEM>` and `SVTYPE=DUP`. The source and target can be separate loci.
- **DELINS** describes replacement at one locus. Read the inserted and deleted lengths separately. Equal lengths give zero net change.
- **CPX** describes an inversion, duplication or source insertion with associated edits, or a two-source insertion. Read the parent for the outer structure and the component records for individual edits. [CPX types and component labels](ANNOTATION_FIELDS.md#cpx-types-and-component-labels)
- **REGION** with `FILTER=CRR` in the main VCF describes a candidate rearrangement region. Its genotype is `./.`. Count region annotations separately from SV alleles.
- **BND** appears in the junction files. Two reciprocal breakends encode one adjacency. Two supported adjacencies can delimit a single inserted segment.

### Interpreting allele lengths

AsmSV reports one ALT allele per record. Interpret `SVLEN` in base pairs together with `SVTYPE`.

| Record | Meaning of `SVLEN` | What to measure separately |
| --- | --- | --- |
| `INS`, `DEL` | Net gain (positive) or loss (negative) in bp | For a mixed allele, read both `INS_LEN` and `DEL_LEN`. |
| `DELINS` | `INS_LEN − DEL_LEN`, including zero | Both replaced and inserted lengths |
| `INV` | Positive reference span of the inversion, an AsmSV convention | A simple inversion changes orientation with zero net gain. |
| `DUP` | Positive gain in the reported model | Source interval, target position and copy orientation |
| `CPX` | Signed net length change of the reported structural model | Inversion span, duplication template and component edits, where applicable |
| `BND`, `REGION` | Omitted | Joined endpoints or the annotated interval |

An inversion of 249 bp with a 1,650 bp insertion at its left boundary gains 1,650 bp. The inverted segment remains in the allele. The parent record includes these INFO fields.

```text
SVTYPE=CPX;CPX_TYPE=insINV;SVLEN=1650;INV_SPAN=249;EDIT_INS_LEN=1650
```

For a 1,000 bp duplication with a 100 bp deletion confined to the new copy, `DUP_TEMPLATE_LEN=1000`, `EDIT_DEL_LEN=100` and `SVLEN=900`. The original copy remains intact.

To group CPX alleles by the length of the inverted segment or duplication template, use `INV_SPAN` or `DUP_TEMPLATE_LEN` on the parent. Both main VCF profiles provide these measurements for the corresponding structures. A balanced change can have `SVLEN=0`.

Use the reported `SVLEN` for the modeled net change of a CPX allele. Summing the reported edits can miss small sequence differences. [Length fields and two-source insertions](ANNOTATION_FIELDS.md#two-source-insertions)

### Sequence-resolved replacements

The default `--min-sv` is 30 bp and `--gap-tol` is 100 bp. The two thresholds have different roles.

- Between adjacent collinear backbone segments, if the query or reference gap is below `--gap-tol`, AsmSV evaluates the net change in length. A gain or loss of at least `--min-sv` supports an INS or DEL. If both alleles contain sequence after trimming, the native record preserves both with `ALLELE_MODEL=REPLACEMENT`.
- When both gaps reach `--gap-tol`, AsmSV examines the intervening sequences. In a resolved replacement, both trimmed sides must reach `--min-sv` for a DELINS. Other sequence evidence can resolve distinct edits instead. Independent CIGAR calls and structural templates have separate criteria.

For example, an unambiguous gap with 97 reference bases and nine assembly bases has a net loss of 88 bp. The native DEL can contain both sequences with `DEL_LEN=97;INS_LEN=9;SVLEN=-88`. In the indel view, the projected DEL represents an 88 bp loss. Eligible two-sided changes have at most one net-length INS or DEL projection per allele. Balanced replacements yield no such projection. Look for `INDEL_PROJECTION=NET_LENGTH` and, when available, `NATIVE_SVTYPE`. Use the original allele in the main or component VCF for sequence comparisons.

## Record links and JSONL lookup

Start from the main record's **ID column**. An ID beginning with `EVENT.` can itself identify a top-level event. Component `INFO/EVENT` points to a single parent ID and `PARENT_EVENT` lists shared parents. The ID prefix alone does not establish parentage.

| Question | Lookup |
| --- | --- |
| Which edits belong to this allele? | Match the main ID to `EVENT` or a member of `PARENT_EVENT` in `.components.vcf`. |
| Which junctions belong to it? | With `JUNCTION_SCOPE=EVENT`, match the main allele's `EVENT_JUNCTIONS` to `JUNCTION_ID` in the rearrangement VCF. Use reciprocal `MATEID` values to pair the two rows. |
| What does `REGION_ONLY` mean? | Search for the same `REGION_ID`. There is junction or switch evidence in the region, but its assignment to this allele remains uncertain. |
| What does `ALLELE_ONLY` mean? | This allele has neither an event-specific junction nor a regional observation linked in the default rearrangement VCF. Interpret the allele using its own FILTER and GT. |
| What belongs to a CRR? | Match `INFO/REGION_ID` to BED column 4, region-linked VCF rows and optional JSONL `region_id`. The main row ID (`CRR.…`) and the region key (`REGION.…`) serve different purposes. |

`CPX_COMPONENTS` lists component types. The parent itself can describe the inversion or duplication. A child DELINS can contribute both DEL and INS to the list. Several parents can share one component. To count explicit edits, inspect the linked component rows. To count physical junctions, require reciprocal mates and count each pair once.

A companion row has a view-specific ID. Use `MATEID` inside its own VCF, `JUNCTION_ID` across junction VCFs and `(view, record_id)` to look up a `VCF_RECORD` in the event JSONL. Use files from the same run.

## Interchromosomal rearrangements

For an assembly path `chr1 → chr2 → chr1`, the two chr1 flanks locate the target. AsmSV compares the intervening segment with its chr2 source to locate internal edits and checks the entry and exit junctions separately. With source-copy retention unknown, the main VCF can report a source-annotated `INS` or `DELINS`, or a `CPX` when associated edits require joint interpretation. A simple dispersed duplication requires independent coverage of the retained source copy. If the incoming allele can instead be matched to an independently detected donor deletion on the same haplotype, both records share a `RELOCATION_ID`. [Source-copy states](ANNOTATION_FIELDS.md#sources-orientation-and-copy-retention)

Look in `.rearrangement_junctions.vcf` for the physical connections. If both junctions of the insertion are supported, the file contains four BND rows, two reciprocal pairs. The two pairs locate the inserted segment at the target. Inferring a reciprocal translocation also requires evidence for the exchange at the other locus.

### Reading uncertain interchromosomal switches

| Evidence | Record in the default rearrangement VCF | Counting |
| --- | --- | --- |
| Both ends of an adjacency are supported | Reciprocal BND rows with `MATEID` and a shared `JUNCTION_ID`. FILTER can be PASS or PARTIAL. | One junction per pair |
| Only one end is independently corroborated | `FILTER=SINGLE_BREAKEND`, `SVTYPE=BND`, ALT such as `G.` or `.G`, with no mate | One single-end observation |
| Adjacent alignments switch chromosomes but the physical join could not be verified | `FILTER=UNVERIFIED_SWITCH`, `SVTYPE=REGION`, `ALT=<REGION>`. `SWITCH_LOCI` gives both boundaries and `SWITCH_REASON` the reason. | One candidate switch |

When comparing to paired-junction truth, specify the accepted filters and require reciprocal mates.

## Unresolved-region annotations

AsmSV records the reason and available local evidence for each incompletely resolved branch. The BED lists the intervals that can be projected onto the reference. The main VCF adds a CRR summary when the region has a candidate source group, a locatable target interval or backbone boundary, and at least one of three signals: a verified non-collinear adjacency, a qualifying conflict between high-quality alignments over the same assembly bases, or an unverified interchromosomal switch. Independently supported alleles in the region retain their own records and genotypes. [Worked HG002 example](CRR_EXAMPLE.md)

### Reverse-oriented cores inside candidate regions

Use `CRR_REASONS` to see why the structure remains unresolved. Full INFO also reports `CRR_REASON_CATEGORIES`. Search the main VCF for `INFO/CRR_INV_CORE` to retrieve the candidate interval and `INFO/CRR_INV_BASIS` for its evidence. The minimal and full VCF profiles both include these fields on qualifying `FILTER=CRR` records. Each distinct haplotype retains its region ID and `GT=./.`. The region's reference span may differ from the candidate core.

For an ambiguous clipped path, the core is the intersection of the reversed member and the interval between its two anchors. The CRR remains a regional observation.

### Filtered local inversions

When the assembly sequence between two anchors supports an inversion but the junctions remain uncertain, AsmSV can emit one `<INV>` observation per supporting haplotype with `FILTER=INV_JUNCTIONS_UNVERIFIED`, `IMPRECISE` and a missing diploid genotype. Use `SUPPORT_HAPLOTYPE` to identify the assembly and `REGION_ID` to retrieve the regional evidence. Both INFO profiles report `RECHECK_METHOD=LOCAL_BIDIRECTIONAL_ALIGNMENT`.

Count these observations separately from PASS alleles and CRR summaries. They remain visible with `--region-vcf off`. The inversion size threshold and BED mask still apply. The run manifest reports `filtered_inversion_observations` separately.

## Coordinates

VCF POS is 1-based. Most sequence alleles include a padding base. BED, query spans, `SOURCE_START/END` and structural JSON intervals are 0-based, half-open. `TARGET_POS` is a 0-based interbase cut. For example, the source interval `[100, 349)` spans 249 bp and corresponds to reference bases 101–349 in 1-based inclusive notation. An insertion at cut 500 lies between bases 500 and 501. `CPX_INTERVALS` and source bounds inside `CRR_GROUPS` use **1-based inclusive** coordinates. Compare like coordinate systems before interpreting a one-base discrepancy.

At the first reference base, a literal INS, DEL or DELINS with a following reference base uses that base as right padding (`POS=1`, `RIGHT_PADDED`). For example, deletion of reference bases 1–50 uses bases 1–51 as REF and base 51 as ALT. An adjacency to a virtual chromosome end has a breakend at position 0 or chromosome length plus one. [VCF 4.2 specification](https://samtools.github.io/hts-specs/VCFv4.2.pdf)

## Genotypes

`GT` gives the allele dosage, sample `FT` flags limitations in the genotype evidence, and `PS` delimits supported local phase. A PASS variant can carry a genotype warning. [Genotype fields and policies](ANNOTATION_FIELDS.md#genotypes)

## CSV browser and VERIX export

Use `asmSV-cpx` to browse composite alleles and their components. For a step-by-step example, supported layouts and the coordinate-export format, see [Visualization and export](VISUALIZATION.md). The [annotation reference](ANNOTATION_FIELDS.md) covers conditional fields, source and copy orientation, local edits, and optional evidence.
