# Annotation field reference

This reference groups fields by the biological question they answer. The header of each output VCF lists its field types and cardinalities. An omitted conditional field indicates that the annotation was unavailable, redundant or outside that view. Use the [output guide](OUTPUT_FORMAT.md) to choose the record first.

## Allele and length

| Fields | Interpretation |
| --- | --- |
| `SVTYPE`, `END` | Record class and 1-based inclusive reference end. Symbolic alleles usually use the preceding base as POS. |
| `SVLEN` | Length in bp. A simple INV uses its positive reference span. CPX and DELINS report the signed net change, which can be zero. [Length conventions by type](OUTPUT_FORMAT.md#interpreting-allele-lengths) |
| `INS_LEN`, `DEL_LEN` | Inserted and deleted lengths of a replacement. Their difference gives the net change. |
| `ALLELE_MODEL=REPLACEMENT` | A native INS or DEL retains both sequences of a mixed replacement. Read `INS_LEN` and `DEL_LEN` for the two lengths. [Gap and projection rules](OUTPUT_FORMAT.md#sequence-resolved-replacements) |
| `INDEL_PROJECTION`, `NATIVE_SVTYPE` | `NET_LENGTH` marks support from a net-length projection in the indels VCF. `NATIVE_SVTYPE` identifies the original type when the projected contributors agree. |
| `RIGHT_PADDED` | The allele starts at reference cut zero and uses a following reference base as padding. Remove the final base from REF and ALT to recover the edit. |
| `EDIT_INS_LEN`, `EDIT_DEL_LEN` | Reported insertion and deletion lengths accompanying an inversion, duplication or single-source insertion. A deletion in the added copy leaves the original copy intact. See [two-source insertions](#two-source-insertions). |
| `TARGET_INS_LEN`, `TARGET_DEL_LEN` | For a two-source CPX, the length of the assembled incoming tract after internal edits and the length of the reference sequence replaced at the target. |
| `INV_SPAN`, `DUP_TEMPLATE_LEN` | Reference length before editing of the inverted segment or duplication template. Exclude flanking deletions and extra junction sequence. Both main VCF profiles include the applicable field on INV- or DUP-based CPX records. |
| `REF`, `ALT` | Known insertion DNA is written in ALT with its padding base. For a sequence-resolved replacement, REF and ALT contain the reference and replacement alleles. Exclude their shared padding base when measuring lengths. Unknown alleles can remain symbolic. |
| `RNAMES`, `RESOLUTION`, `FILTER` | Supporting assembly contigs, extent of structural interpretation, and record-level filters. `PARTIAL` can describe a supported junction in an incomplete region. `OVERSIZE` retains the allele type. |

## Fields on a filtered local inversion

| Field | Meaning in the main VCF (minimal and full) |
| --- | --- |
| `FILTER=INV_JUNCTIONS_UNVERIFIED` | The core favors a local inversion. The two predicted allele junctions remain unverified as a pair. |
| `IMPRECISE` | The anchors bound the affected interval. The exact molecular cuts remain uncertain. |
| `RECHECK_METHOD=LOCAL_BIDIRECTIONAL_ALIGNMENT` | The caller compared the assembly interval against both orientations of its local reference. |
| `SUPPORT_HAPLOTYPE` | One input assembly haplotype per observation (Number=1, Type=String). Diploid GT is missing. |
| `REGION_ID` | Join key for BED and optional region JSONL. The VCF row uses `INV.<region digest>`; the diagnostic object uses `REGION.<region digest>`. |

See [filtered local inversions](OUTPUT_FORMAT.md#filtered-local-inversions) for counting and filtering guidance.

## Sources, orientation and copy retention

| Fields | Interpretation |
| --- | --- |
| `SOURCE_CHR`, `SOURCE_START`, `SOURCE_END` | Candidate reference source. Bounds are 0-based, half-open. |
| `TARGET_CHR`, `TARGET_POS` | Target chromosome and interbase insertion position. A duplication record and its INS projection can be at different loci. |
| `SOURCE_ORIENT`, `DUP_ORIENT` | Incoming sequence orientation relative to the target. An inverted source on an INS describes the incoming segment. |
| `SOURCE_STATE`, `INS_ORIGIN` | `RETAINED` indicates independent coverage of the original copy. `REMOVED` links the incoming sequence to an independently observed donor deletion on that haplotype. `UNKNOWN` leaves the original copy's fate open. `INS_ORIGIN` describes the insertion evidence (for example, TEMPLATED). |
| `DUP_TYPE` | `piDUP_FR` and `piDUP_RF` describe precisely adjacent inverted copies at the high and low source endpoints, respectively. `dDUP` denotes a dispersed copy. A simple direct tandem gain uses `ALT=<DUP:TANDEM>`. |
| `RELOCATION_ID`, `SOURCE_SIMILARITY` | Links a sequence-compatible incoming allele and independently detected donor deletion on the same haplotype. Where reported, the similarity measures agreement between the two sequences. See the optional relocation evidence in the event JSONL. |

## Composite parents and edits

| Fields | Interpretation |
| --- | --- |
| `CPX_TYPE` | Outer structural pattern. For example, `delINVdel` describes an inversion with flanking deletions. Additional internal edits can coexist. |
| `CPX_COMPONENTS` | Inventory of component types. Repeated entries are retained. The list alone does not give the order of bases along the ALT allele. |
| `CPX_INTERVALS` | Typed, 1-based inclusive reference/source intervals when available. An insertion may have no positive-length interval at its target. Read each interval's own type independently of its index in the component list. |
| `EVENT`, `PARENT_EVENT` | On a component, `EVENT` gives one main-record ID. If several parents share the component, `PARENT_EVENT` lists their IDs. Match these values to the main VCF ID column. |
| `EDIT_CONTEXT` | `REFERENCE` places an edit in a reference framework, `ADDED_DUPLICATE` in the added copy and `DUPLICATION_JUNCTION` at its junction. `INCOMING_SEGMENT` and `SOURCE_JUNCTION` describe the incoming sequence and its junction. |
| `SOURCE_SEGMENT_INDEX` | For an assigned internal edit of a two-source insertion, 1 or 2 identifies the incoming segment in forward target-reference order. This can reverse raw contig order. |
| `TEMPLATE_COUNT`, `SOURCE_STATES` | Number of explicitly represented incoming segments and their individual source-copy states in target order. Read them alongside the component's segment index. |

For example, a DEL with `EDIT_CONTEXT=ADDED_DUPLICATE` removes bases from the **added copy**. The source coordinates tell you where the deleted sequence aligns; the original copy can remain intact. If the caller can place an edit only partially, the optional JSONL can record it as evidence without assigning it to a confirmed composite parent.

### CPX types and component labels

| Supported composite structure | How to read `CPX_TYPE` on the parent record |
| --- | --- |
| Inversion with internal or flanking edits | `insINV` and `INVins` place an insertion at the lower and higher reference boundary, respectively. `delINVdel` indicates two flanking deletions. An edit confined to the inverted segment leaves the label `INV`. |
| Duplication with an edit in the added copy or at its junction | `insDUP` and `DUPins` identify a localized tandem-copy junction insertion. A deletion confined to the added copy leaves the label `DUP` and contributes a `DEL` to `CPX_COMPONENTS`. |
| Single-source insertion with associated edits in the incoming segment, at a junction or at the target | `TEMPLATED_INSERTION` and `INTERCHROMOSOMAL_INSERTION` identify same-chromosome and cross-chromosome source insertions, respectively. The component's `EDIT_CONTEXT` locates the accompanying edit. |
| Two source segments inserted successively at one target, with different source chromosomes or orientations | The parent has `CPX_TYPE=COMPLEX`. Read `CPX_INTERVALS` for the source intervals. `COMPLEX` can also describe other CPX alleles that lack a shorter structural label. |

For example, a 300 bp segment from another chromosome inserted with an additional 40 bp at the junction has `CPX_TYPE=INTERCHROMOSOMAL_INSERTION` and `CPX_COMPONENTS=INS,INS`. The first entry represents the incoming segment. The second represents the extra 40 bp, recorded in `.components.vcf` with `EDIT_CONTEXT=SOURCE_JUNCTION`. [Cross-chromosome records and junctions](OUTPUT_FORMAT.md#interchromosomal-rearrangements)

### Two-source insertions

A parent with `TEMPLATE_COUNT=2` describes two source segments joined at one target. The net length change is `TARGET_INS_LEN − TARGET_DEL_LEN`. A modeled insertion with no target loss has `TARGET_DEL_LEN=0`. A deletion at the target can also have a child record. Count that loss only once. Read the component rows for individual edits and `SOURCE_SEGMENT_INDEX` for their assignment to an incoming segment.

For example, suppose the first source spans 300 bp, the second spans 100 bp and the incoming copy of the first segment has a 100 bp deletion. With no loss at the target, the parent reports `TARGET_INS_LEN=300;TARGET_DEL_LEN=0;SVLEN=300`. The child DEL has `SOURCE_SEGMENT_INDEX=1`. Its effect is already included in the assembled length.

## Genotypes

| Fields or values | Interpretation |
| --- | --- |
| `GT` | Same ALT on both input haplotypes supports `1/1`. A one-sided ALT with callable counterpart reference supports a heterozygous genotype. Distinct alternate alleles can require separate records. |
| `FT` | Sample-level qualification, including `NO_REFERENCE_SUPPORT` or `AMBIGUOUS_COVERAGE`. Under default `assembly` an ordinary one-sided ALT may retain `0/1` with FT. Under `evidence` the unsupported counterpart stays missing (`1/.`). |
| `PS` | Local phase set supported by input contigs. Haplotype order follows the supplied assemblies. Phase interpretation is limited to the set. |
| `1/.`, `./.` | One ALT with an unknown counterpart, or no assigned genotype, respectively. A CRR summary carries `./.`. Copy-local edits can have different genotypes from the parent event. |

## Junctions and incomplete regions

| Fields | Interpretation |
| --- | --- |
| `JUNCTION_SCOPE`, `EVENT_JUNCTIONS` | Whether and how a main allele links to the default rearrangement VCF. [Lookup rules](OUTPUT_FORMAT.md#record-links-and-jsonl-lookup) |
| `JUNCTION_ID`, `MATEID`, `IMPRECISE` | Physical junction key, mate row ID in the same VCF, and uncertainty in breakpoint placement. An overlap with several equally supported cuts can be represented by one cut and this flag. |
| `SWITCH_LOCI`, `SWITCH_REASON` | Both alignment boundaries of a filtered switch and the failed check. VCF POS indexes only the local chromosome. |
| `REGION_ID`, `CRR_HAPLOTYPE`, `QUERY_START`, `QUERY_END` | Region key, input haplotype and 0-based half-open assembly span. The BED can have several reference projections for this key. |
| `CRR_GROUPS`, `CRR_TYPES` | Each source group is written as `chrom:start-end:strand:types` in contig order. Bounds enclose the group and may include gaps. The overall signal list can include TRA:INTER, TRA:INTRA, INV, DUP, INS, DEL and SOURCE_PATH. |
| `CRR_REASON_CATEGORIES`, `CRR_REASONS` | The specific reasons are available in both profiles. The broad categories are derived from them and appear in full INFO. Several can apply to one region. |
| `CRR_BRANCH_MIN_MAPQ`, `CRR_STATUS` | Minimum MAPQ across branch members, available when all members have known scores. HIGH_QUALITY_ALIGNMENTS requires every member to have MAPQ ≥59 (255 is unknown). This qualifies their mapping scores, independently of the regional structure. |
| `CRR_JUNCTIONS` | Identifiers of OBSERVED connections in the region JSONL (`JUNC.…`). To find BND records use the region key or actual record links; VCF `JUNCTION_ID` uses a different identifier. |
| `CRR_INV_CORE` | Candidate reverse-oriented reference segment, `chrom:start-end`, 1-based inclusive. `POS/END` delimit the original region. |
| `CRR_INV_BASIS` | `CLIPPED_PATH_SOURCE_UNRESOLVED` indicates a reversed member intersecting the target after query overlap clipping, with ambiguous flank origin. `LOCAL_SEQUENCE_SOURCE_UNTESTED` indicates a long gap between two anchors whose assembly sequence favors the reverse orientation of the local reference. Both values describe candidate regions with missing allele genotype. |
| `CRR_BASIS`, `CRR_BOUNDARY`, `CRR_MIN_MAPQ` | Evidence behind a summary, boundary review status and, where applicable, minimum MAPQ across the alignments used in conflict assessment. |
| `CRR_TARGET_GAP_BP`, `CRR_UNASSIGNED_QUERY_BP` | Proposed signed target gap and unassigned assembly length in overlap review. Both are measurements of the candidate arrangement. |

## Additional diagnostics by question

The fields below are conditional. Use `--vcf-info full` to include fields omitted from the minimal profile. The VCF header declares which fields are available.

| Fields or values | When to use them |
| --- | --- |
| `DETECTION_METHOD`, `FRAME`, `CONTEXT_ID`, `ATOM_ID` | In detailed records, trace a call to its alignment evidence, local template or constituent edit. Use view-specific row IDs for matching VCF records. |
| `ROLE`, `DECOMPOSITION`, `EVIDENCE_SCOPE`, `ALT_ASSESSMENT` | Identify the row's role, whether its edits were interpreted jointly, which alignment path was examined and whether competing paths were assessed. |
| `BOUNDARY_STATUS`, `OVERLAP_RESOLUTION`, `PARTIAL_REASON` | A template can assign an inferred boundary after overlapping alignments compete for assembly bases. Read the boundary annotation alongside the event FILTER and the junction evidence. |
| `OVERLAP_QUERY_BP`, `OVERLAP_REF_BP`, `OVERLAP_CUT_SPAN` | Total overlap of the adjusted alignment pairs on the assembly and reference, and the widest span of equally scoring assembly cuts. The last value measures positional ambiguity in bp. |
| `ANCHOR_SELECTION`, `RECHECK_METHOD` | How the caller chose local anchors or checked sequence. For example, LOCAL_INVERSION identifies selected flanking alignments used to establish a closed inversion. |
| `JUNCTION_INS_LEN` | Number of bases inserted at a duplication junction. This insertion can already contribute to `EDIT_INS_LEN`. Count it only once. |
| `TOPOLOGY`, `DUP_MODE`, `DUP_NORMALIZATION` | Copy structure, the relationship of the incoming copy to its source boundary, and any equivalent repositioning used to describe the copy. |
| `DUP_SEQUENCE_LEN`, `DUP_OCCURRENCE`, `NET_LEN` | Observed copy length, affected occurrence in assembly order, and modeled net change. Where available, `NET_LEN` equals `SVLEN` for CPX and DELINS and is zero for a simple inversion. |
| `SOURCE_SEARCH_SCOPE`, `SOURCE_ISSUE` | Where the caller looked for a source and what prevented assignment. A unique match within the search window may have other matches elsewhere. |
| `ALLELE_NORMALIZATION`, `ORIGINAL_POS`, `ORIGINAL_SEQUENCE_SHA256` | Track an equivalent allele placement, for example an insertion rotated within a repeat. The original insertion cut and sequence digest identify the pre-normalization representation. |
| `CHR2`, `POS2`, `STRANDS`, `BND_INSERTION` | Mate chromosome, 1-based mate position, endpoint orientations and any known inserted sequence at a junction. The BND ALT encodes the join in standard VCF notation. |
| `EDGE_CLASS`, `BOUNDARY_METHOD`, `BREAKEND_SIDE` | Distinguish a rearrangement adjacency from a local allele projection, identify how its boundary was established and read the retained reference side for a single breakend. |
| `SUPPORT_H1`, `SUPPORT_H2` | Haplotype-specific ALT support in the full profile. These are assembly observations. |
| `FT=NONREFERENCE_COMPONENT` | The edit belongs to a nonreference occurrence, such as an added copy. Lack of the same context on the other haplotype can leave its component genotype partial. |
| `FT=NO_ALT_SUPPORT` | The genotype lacks qualifying alternate-allele support. A missing allele in GT should be counted as unknown. |

## Breakpoint coordinates

A junction endpoint in the structural JSON is `(chromosome, cut, side)`. The cut is 0-based and lies between bases. R is the right end of sequence retained to the left of the cut; L is the left end of sequence retained to its right. Away from reference boundaries, VCF POS is the cut for R and the cut plus one for L. Use BND ALT to read orientation and MATEID to identify the partner. `VCF_RECORD.position` in JSON stores the actual 1-based VCF POS.

## Optional evidence

Use `--vcf-info full` for supplementary VCF fields such as `CONTEXT_ID`, `ATOM_ID` or `FRAME` where available. Use `--write-evidence` for JSONL. In `.events.jsonl`, `VCF_RECORD` identifies a row by view and ID, `CONTIG` contains its alignments and structures, and `EVENT_ALIASES` relates haplotype-specific events to canonical parents. In `.regions.jsonl`, look up `region_id` for `candidate_groups`, `observed_path`, `junctions`, `unretained_transitions` and emitted `vcf_records`. An OBSERVED connection passed local checks on the selected path. TEMPLATE_RECORDED indicates a connection recorded by a template. When present, `source_cluster_evidence` distinguishes resolved, partial and unresolved inter-block gaps, with assigned edits and remaining spans.

[Worked CRR example](CRR_EXAMPLE.md) · [CSV examples](CSV_EXAMPLES_EN.md)
