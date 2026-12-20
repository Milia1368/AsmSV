# Visualizing complex structural variants

`asmSV-cpx` builds a searchable, offline HTML report from existing AsmSV calls. Select a parent record to compare the reference (REF) and alternate (ALT) alleles, inspect linked edits and review the reported junctions.

## Plot an example

After installing AsmSV, run this command from the project directory.

```bash
asmSV-cpx --vcf examples/csv/data/calls.vcf --scope csv --out-prefix plots/calls
```

Open `plots/calls.html` in a browser. The bundled HG002 example contains three CPX alleles, an inverted duplication and a local replacement. The following command selects the allele with a deletion in the added copy.

```bash
asmSV-cpx --vcf examples/csv/data/calls.vcf \
  --event EVENT.47c90f8bd1c8324ff795918f --out-prefix plots/copy
```

## Plot your own calls

Use the main VCF from the original run. For `calls.vcf`, the browser looks for `calls.vcf.components.vcf` and `calls.vcf.events.jsonl` alongside it. If you moved the files, specify their paths explicitly.

```bash
asmSV-cpx --vcf calls.vcf \
  --components calls.vcf.components.vcf \
  --events calls.vcf.events.jsonl \
  --out-prefix plots/sample
```

- **Components.** The component VCF is required when the selection includes CPX records.
- **Structural evidence.** Add `--write-evidence` to the original `asmSV` call to save haplotype-specific models. Without the matching event JSONL, the browser shows the CPX intervals and linked edits. Use `--no-events` to select this view explicitly.
- **Scope.** The default `--scope csv` includes CPX, DELINS and inverted or dispersed duplications. Use `--scope cpx` to restrict the report to CPX parents. Both scopes exclude ordinary tandem duplications, standalone inversions and [candidate rearrangement regions](CRR_EXAMPLE.md).

## Reading the figure

Read ALT from left to right in forward target-reference order. Arrows show segment orientation, gold boxes mark insertions and red crosses mark deletions. Segment widths are schematic. Hover over an arrow to see its coordinates and length. Expand **Components, reference intervals and junctions** to inspect the underlying evidence in contig order.

For CPX alleles, `SVLEN` gives the net length change. The report shows the inverted span (`INV_SPAN`) or duplication template length (`DUP_TEMPLATE_LEN`) separately when available. For two-source alleles, `TARGET_INS_LEN` and `TARGET_DEL_LEN` give the incoming tract length and the length replaced at the target. See [allele lengths](OUTPUT_FORMAT.md#interpreting-allele-lengths).

**Allele order unresolved** means the evidence is insufficient to draw a reliable ALT arrangement. The browser retains the available coordinates and component assignments and explains which information is missing.

### Simulated examples

The following diagrams illustrate three simulated alleles. The [bundled HG002 records](CSV_EXAMPLES_EN.md) provide separate examples from a human assembly.

**Insertion next to an inversion.** Only segment A is inverted. A 16 bp stretch of sequence (B) remains in the reference orientation between the inversion and the 73 bp insertion (X).

![An inversion followed by a retained flank and an insertion](../examples/csv/figures/inversion_flank.svg)

**Insertion within an inversion.** Both segments reverse their order and orientation. The 64 bp insertion lies between B and A on ALT.

![A 64 bp insertion between two inverted segments](../examples/csv/figures/inversion_internal.svg)

**Insertion from two source intervals.** REF shows each source separately. ALT shows the two incoming segments at one target. The first segment carries a 60 bp deletion and the second is inverted. The component field `SOURCE_SEGMENT_INDEX` identifies the affected segment in target order.

![Two source intervals joined at the target](../examples/csv/figures/two_sources.svg)

## Exported files

| Suffix on `--out-prefix` | Contents |
| --- | --- |
| `.html` | Searchable, offline allele browser |
| `.jsonl` | Export metadata and one record per selected parent, with original fields, samples, components and available evidence |
| `.verix.vcf` | Selected parent records with an export class and component-coordinate breakpoint summaries |

`ASMSV_CSV_CLASS` labels the structural family. `BKPS` lists 0-based interbase cuts from the reported framework and component intervals. For a single-source insertion CPX, the source-span entry summarizes the aligned reference interval. A TARGET entry gives the explicit insertion cut, or the point on the main record when POS and END coincide. A target spanning multiple bases can have two boundaries, so its span alone does not supply a unique cut. Use the caller's rearrangement VCF for physical junctions and orientations. Missing required source geometry produces an error identifying the affected event. VERIX single-format coordinates cannot encode chromosome names containing a hyphen or colon.

`ASMSV_COMPONENTS` and `ASMSV_COMPONENT_GT` summarize linked records. Their subfields are percent-encoded. The browser's warnings describe the export and leave caller FILTER and genotypes intact. Use a new output prefix for each report or `--force` to replace an existing export.

[CSV examples in English](CSV_EXAMPLES_EN.md) · [中文 CSV 实例](CSV_EXAMPLES_ZH.md) · [Annotation fields](ANNOTATION_FIELDS.md)
