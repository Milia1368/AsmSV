# Release changes

## 1.8.6 (annotation schema v12, 2026-12-19)

The `v1.8.6` tag now points to the release with VCF annotation schema v12. The original 2026-12-16 source is preserved as [v1.8.6dev](https://github.com/Milia1368/AsmSV/tree/v1.8.6dev) at [e1e9c06](https://github.com/Milia1368/AsmSV/commit/e1e9c068257ef639d2433c1b26126b43f05d4b21). Both builds report version 1.8.6. For reproducibility, record the commit and the `##asmsvAnnotationSchema` line in the VCF header.

If you installed the earlier build, reinstall from the current tag with `python -m pip install --force-reinstall --no-deps "git+https://github.com/Milia1368/AsmSV.git@v1.8.6"`. To refresh an existing local Git tag, run `git fetch origin +refs/tags/v1.8.6:refs/tags/v1.8.6 refs/tags/v1.8.6dev:refs/tags/v1.8.6dev`.

- Annotation schema v12 distinguishes a two-source insertion from its individual edits. For these CPX parents, read `TARGET_INS_LEN` and `TARGET_DEL_LEN` for the assembled tract length and target loss. Both INFO profiles expose `TEMPLATE_COUNT=2`. In v11 these two lengths were written as `EDIT_INS_LEN` and `EDIT_DEL_LEN`, with zero values omitted from minimal INFO. Identify historical two-source parents from the full `FRAME=MULTISOURCE` annotation or inspect the source intervals and components. Other CPX structures retain their edit fields.
- Clarify that `RNAMES` lists supporting assembly contigs.
- Include `INV_SPAN` and `DUP_TEMPLATE_LEN` on applicable CPX parents in the minimal main VCF. Previously these lengths required full INFO. Check the header when reading older minimal files, including builds with the same v11 schema.
- For collinear gaps, evaluate the net length change when either gap is below `--gap-tol`. Retain both allele sequences on a mixed native INS or DEL.
- In the indel VCF, mark eligible replacements projected to one net-length INS or DEL with `INDEL_PROJECTION=NET_LENGTH`. Balanced replacements have no net-length projection. The main and component VCFs retain the native alleles.
- Improve run cleanup, output locking and the ordering of regional BED rows. The source build requires setuptools 77.0.3 or later.

## 1.8.6dev (archived snapshot, annotation schema v11, 2026-12-16)

- For sequence-resolved replacements, trim shared ends and apply `--min-sv` separately to the inserted and deleted lengths. Mixed alleles classified as INS or DEL retain both sequences and report `ALLELE_MODEL=REPLACEMENT`, `INS_LEN` and `DEL_LEN`. `SVLEN` gives the signed net change.
- Check small target overlaps in single-source interchromosomal insertions against the local assembly sequence. Preserve both supported junctions and recheck short overlaps next to larger sequence differences.
- Annotate candidate inverted segments in qualifying rearrangement regions with `CRR_INV_CORE` and `CRR_INV_BASIS`. Report locally supported inversions with unverified junctions as filtered observations per haplotype, with missing diploid genotypes.
- In schema v10 the local orientation model emitted a CRR. In v11 a qualifying local inversion with uncertain junctions is reported with `FILTER=INV_JUNCTIONS_UNVERIFIED` and a missing genotype. Both INFO profiles report specific reasons for incomplete resolution. Full INFO also includes reason categories and the regional role.
- Reduce redundant sequence comparisons and chain calculations for ordered, nonoverlapping exact alignments.

## 1.8.5.dev1 (development)

- In repetitive gaps between backbone alignments, check for a single insertion or deletion accompanied by at most one substitution. This check is enabled by default and can be disabled with `--repeat-indel-rescue off`.
- Keep alignments with distinct positional evidence during DP. Masked parents and their dependent edits are filtered consistently. BED parsing reports malformed rows, and a compressed VCF output name produces BGZF.
- Use the following reference base to pad sequence alleles that start at the first reference base. The VCF and junction projections preserve the corresponding chromosome-end coordinates.
- Reduce redundant work when selecting chains, matching donor losses and clustering alleles. A run locks its output prefix and records whether all views completed.
- Group ordered branch alignments by candidate source before interpreting their intervening sequence. Check internal edits using shared anchors across inversion, duplication and templated insertion models. Record partial gap evidence separately from an accepted allele.
- Allow independently assigned edits within either incoming segment of a closed two-source event. Component VCF records identify the edited segment in forward target order.
- Display the source-segment index in the CSV browser and read explicit single-source intervals when exporting insertion CPX coordinates. The region inspection example works with the default VCF and BED companions.

## 1.8.5.dev0 (development)

- Check the two target flanks together for closed single-source intrachromosomal events and for two-source events with three supported joins. Distinguish retained target sequence from replacement and assign local edits to the appropriate copy.

## 1.8.4 (2026-12-01)

- Recheck split copy-source alignments against the assembly and reference. Preserve supported edits within the added copy and exclude competing placements. Identical sequence between split alignments can also support either segment of a two-source insertion.

## 1.8.3 (2026-12-01)

- Link main alleles to their emitted physical junctions in both directions. Main alleles distinguish event-specific links, regional observations and allele-only evidence through `JUNCTION_SCOPE`.
- Verify sequence-derived standalone inversion boundaries independently and report each supported adjacency in both junction views. Both mates carry the physical junction ID and the method used to locate it.

## 1.8.2 (2026-12-01)

- Show rejected interchromosomal switches with their two alignment boundaries and rejection reason in the default rearrangement VCF. Independently corroborated ends can be reported as filtered single breakends. Extend main CRR eligibility to grouped interchromosomal switches with a target interval or port.
- Stream both haplotypes through a shared bounded process pool, reuse native CIGAR length calculation and skip unused detailed fields in default temporary contig bundles.

## 1.8.1 (2026-12-01)

- Report a single supported midpoint for a locally recovered interchromosomal overlap with tied cuts. Both BND mates carry `IMPRECISE`. Detailed evidence retains the selected cut and its ambiguity status.

## 1.8.0 (2026-11-30)

- Check interchromosomal adjacencies independently, including locally supported ownership cuts and their paired coordinate ranges.
- Resolve target, connector and incoming-segment edits with existing residual rules. Compare independently localized donor loss and incoming DNA using bounded, orientation-aware full-length similarity.
- Write rearrangement breakends by default. `--write-evidence` enables the full BND projection and two detailed JSONL reports. Known INS and DELINS sequences are carried by literal alleles; retire the standalone FASTA and alternate target-indel output.


## 1.4.3

- Recover eligible inversions at open backbone boundaries by checking a pair of flanking collinear alignments and both junctions on the selected path.
- Reuse alignment evidence across the candidate and final inversion checks.

## 1.4.2

- Check ownership of overlapping assembly alignments in eligible inversion contexts. Record inferred boundaries and the evidence supporting each reported structure.
- Describe the outer pattern in `CPX_TYPE`, the component inventory in `CPX_COMPONENTS` and typed intervals in `CPX_INTERVALS`.
- Add region-level reason categories and a mapping-quality label for groups with known high MAPQ across all branch members.

## 1.4.1

- Retain source-group annotations and observed junction evidence for incompletely resolved regions.

## 1.4.0.dev0

- Give companion records view-specific IDs. Main event IDs, parent links and within-file mate IDs are available for cross-referencing.
- Annotate incompletely resolved regions and retain their source groups, observed connections and unassigned sequence.
- Use reconstructed alignment evidence and mapping quality to score candidate paths across supported aligners.

## 1.3.0 maintenance update — 2026-11-03

Supported assembly alignment inputs now use the same `common-assembly-hq-v5` AQ/DP scoring template. Minimap2 asm5/asm10/asm20, Winnowmap and VACmap source declarations no longer select different caller coefficients. Native AS and upstream scoring flags are recorded as provenance and do not supply caller scores.

`--aligner` is still required. `--aligner-preset` still declares and validates the upstream mode. `--preset-file` remains available for explicit schema-5 AQ/DP overrides. Its omission uses the fixed common template; changing only `--aligner-preset` does not tune detection. Source-specific JSON examples have been replaced by the common example.

The run manifest records the numerical `scoring_sha256`, the source-inclusive `preset_sha256`, and whether scoring came from the fixed template or explicit JSON. Record these fields and the Git commit when comparing experiments.

Incomplete contexts retain region boundaries, path members, observed connections and reasons in `.regions.jsonl` and `.regions.bed`. `REGION_ID` connects existing VCF records to these observations. Regions and the optional CRR label do not count as additional variants or complete reconstructed events. Supported partial INV and BND records retain their partial status.

`asmSV-cpx` exports a CSV browser and a VERIX-compatible breakpoint view without rerunning detection. It preserves caller genotypes and distinguishes export categories from the original SVTYPE.

The production structural defaults remain unchanged, including GAP_TOL=100 bp, INV boundary cost=200 and chromosome-change cost=500. This release does not add new rescue rules for dense inversions. Retained sorting caches and preparation/calling progress reports remain available.

### Compatibility

Earlier 1.3.0 builds could derive AQ costs from the source aligner, mode and command-line scoring flags. Reproduce those runs with their frozen source and saved configuration, or explicitly supply the earlier coefficients using `--preset-file`. Default output for those sources can change under this maintenance update. Region and browser annotations do not establish complete-event accuracy or eliminate known dense-rearrangement limitations.
