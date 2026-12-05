# Visualizing composite alleles

`asmSV-cpx` reads completed AsmSV calls and builds an offline HTML report. Use the main VCF and its matching component VCF. When present, the optional event JSONL supplies haplotype-specific alignments and edits for supported REF/ALT schematics. The main and component records alone are sufficient for the VCF-based view.

## Plot an example

After installing AsmSV, run this command from the project directory.

```bash
asmSV-cpx --vcf examples/csv/data/calls.vcf --scope csv --out-prefix plots/calls
```

Open `plots/calls.html` in a browser. The bundled HG002 example contains five CSV records: three CPX alleles, an inverted duplication and a local replacement. To select the added-copy deletion example:

```bash
asmSV-cpx --vcf examples/csv/data/calls.vcf \
  --event EVENT.47c90f8bd1c8324ff795918f --out-prefix plots/copy
```

For a new run, substitute its main VCF, e.g. `--vcf calls.vcf`. `--scope cpx` selects only main `SVTYPE=CPX` records. The default `csv` scope also includes inverted or dispersed duplications and DELINS. Ordinary tandem gains, standalone inversions and CRRs are outside these plot selections. Use the [region example](CRR_EXAMPLE.md) to inspect a CRR.

## Reading the figure

The main record gives the outer structure. The component table identifies the edited segment or junction and shows its own genotype. In a two-source event, **source-segment index 1 or 2** identifies the segment in forward target-reference order. A deletion within an added copy can leave the original source intact. Dispersed copy diagrams use separate source and target loci.

The browser draws a REF/ALT schematic when the reported coordinates and directions support a layout. Some source or multisource events have enough evidence for a call but insufficient information for a supported schematic; the report still shows their recorded intervals, component assignments and limitations. `--no-events` displays the VCF-only view even when an event JSONL exists. An empty CSV list means the selected scope and filters contained no matching parent.

## Exported files

| Suffix on `--out-prefix` | Contents |
| --- | --- |
| `.html` | Searchable, offline allele browser |
| `.jsonl` | Export metadata and one record per selected parent, with original fields, samples, components and available evidence |
| `.verix.vcf` | Selected parent records with an export class and component-coordinate breakpoint summaries |

`ASMSV_CSV_CLASS` labels the structural family. `BKPS` lists 0-based interbase cuts from the reported framework and component intervals. For a single-source insertion CPX, the source-span entry summarizes the aligned reference interval. A TARGET entry gives the explicit insertion cut, or the point on the main record when POS and END coincide. A target spanning multiple bases can have two boundaries, so its span alone does not supply a unique cut. Use the caller's rearrangement VCF for physical junctions and orientations. Missing required source geometry produces an error identifying the affected event. VERIX single-format coordinates cannot encode chromosome names containing a hyphen or colon.

`ASMSV_COMPONENTS` and `ASMSV_COMPONENT_GT` summarize linked records; their subfields are percent-encoded. The browser's warnings describe the export and leave caller FILTER and genotypes intact. Use a new output prefix for each report or `--force` to replace an existing export.

[CSV examples in English](CSV_EXAMPLES_EN.md) · [中文 CSV 实例](CSV_EXAMPLES_ZH.md) · [Annotation fields](ANNOTATION_FIELDS.md)
