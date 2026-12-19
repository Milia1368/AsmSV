```
\ \/ /    █████╗ ███████╗███╗   ███╗███████╗██╗   ██╗
 \  /    ██╔══██╗██╔════╝████╗ ████║██╔════╝██║   ██║
 /  \    ███████║███████╗██╔████╔██║███████╗██║   ██║
/ /\ \   ██╔══██║╚════██║██║╚██╔╝██║╚════██║╚██╗ ██╔╝
        ██║  ██║███████║██║ ╚═╝ ██║███████║ ╚████╔╝
        ╚═╝  ╚═╝╚══════╝╚═╝     ╚═╝╚══════╝  ╚═══╝
```

# AsmSV

AsmSV detects structural variants from two haplotype-resolved genome assemblies aligned to the same reference. It uses collinear alignments to locate variant sites, groups non-collinear alignments by candidate source, and checks sequence differences and breakpoint junctions to resolve inversions, duplications and composite alleles. For incompletely resolved regions, it reports the available local evidence.

**Version 1.8.6** · VCF 4.2 · [Annotation schema v12](docs/ANNOTATION_FIELDS.md) · [GitHub releases](https://github.com/Milia1368/AsmSV/releases)

[Installation](#installation) · [Quick start](#quick-start) · [Usage](docs/USAGE.md) · [Output format](docs/OUTPUT_FORMAT.md) · [中文指南](docs/STRUCTURAL_CALLING_1.8.6_ZH.md)

## Installation

AsmSV requires Python 3.10 or later. To install the current code from GitHub, run the following commands with Git available.

```bash
python -m pip install "git+https://github.com/Milia1368/AsmSV.git"
asmSV --version
```

For an existing installation, see [update instructions](CHANGELOG.md). For a local installation, run `python -m pip install .` in the directory containing `pyproject.toml`.

The package includes the variant caller (`asmSV`) and the offline browser and exporter (`asmSV-cpx`). To verify the installation, run the [bundled example](docs/USAGE.md#installation-example).

## Quick start

### Recommended inputs

- **Assemblies.** Use high-quality, haplotype-resolved assemblies. Contigs that span a rearrangement and its flanking sequence help AsmSV locate the breakpoints and resolve the structure.
- **Human reference.** For analyses of the primary nuclear chromosomes, we recommend a reference FASTA restricted to chromosomes 1–22, X and Y. Include additional contigs when they are part of the study. Select the reference sequences before alignment and use the same FASTA for both haplotypes and for variant calling.
- **Alignment.** For human assemblies closely related to the reference, we recommend minimap2 with the `asm5` preset. Include `--eqx` to distinguish exact matches from mismatches in the CIGAR string, and retain supplementary alignments for breakpoint detection. [Minimap2 manual](https://lh3.github.io/minimap2/minimap2.html)

### Alignment and variant calling

The following example uses minimap2 and SAMtools to generate one BAM file per haplotype. If you already have both BAM files and an indexed reference FASTA, start with the `asmSV` command.

```bash
set -o pipefail
samtools faidx reference.fa
minimap2 -ax asm5 --eqx -t 16 reference.fa hap1.fa | samtools view -b -o hap1.bam -
minimap2 -ax asm5 --eqx -t 16 reference.fa hap2.fa | samtools view -b -o hap2.bam -

asmSV --aligner minimap2 --ref reference.fa \
  --bam1 hap1.bam --bam2 hap2.bam --sample SAMPLE -o calls.vcf
```

* If no BAM record contains the full sequence of a contig used for calling, provide the [indexed assembly FASTA for that haplotype](docs/USAGE.md#assembly-sequences-and-alignment-settings).

* AsmSV reads the alignment preset from the BAM header when available and uses the same [default scoring parameters](docs/USAGE.md#custom-scoring) across presets.

## Output files

The table lists the primary output files for `-o calls.vcf`.

| File | Contents |
| --- | --- |
| `calls.vcf` | Main structural variant alleles, including composite events. Candidate rearrangement regions (CRRs) are annotated with `FILTER=CRR` and a missing genotype (`./.`). |
| `calls.vcf.components.vcf` | Local sequence edits linked to their parent events. |
| `calls.vcf.indels.vcf` | Reference-relative insertions and deletions for benchmarking. Use the main or component VCF for both sequences of a replacement. |
| `calls.vcf.rearrangement_junctions.vcf` | Supported rearrangement junctions and filtered observations of uncertain chromosome switches. Each reciprocal pair of breakend (BND) records represents one junction. |
| `calls.vcf.regions.bed` | Reference intervals for incompletely resolved regions. Intervals from the same region share a `REGION_ID`. |

A single event can appear in several files. For variant counts, use the main VCF and select `FILTER=PASS` to exclude filtered records and regional annotations. The [output guide](docs/OUTPUT_FORMAT.md#record-links-and-jsonl-lookup) explains how to find associated components and junctions.

## Documentation

| Resource | Scope |
| --- | --- |
| [Usage](docs/USAGE.md) | Input requirements, parameters, genotyping modes and BAM cache reuse |
| [Output format](docs/OUTPUT_FORMAT.md) | Record types, coordinates, event links and [allele lengths](docs/OUTPUT_FORMAT.md#interpreting-allele-lengths) |
| [Annotation fields](docs/ANNOTATION_FIELDS.md) | Field definitions for sources, orientation, genotype and supporting evidence |
| [Complex variant examples (English)](docs/CSV_EXAMPLES_EN.md) · [中文](docs/CSV_EXAMPLES_ZH.md) | Worked examples of duplications, inversions and sequence replacements |
| [CRR example (English and Chinese)](docs/CRR_EXAMPLE.md) | Interpretation of an unresolved region and its junction evidence |
| [Visualization and export](docs/VISUALIZATION.md) | Composite allele plots and breakpoint coordinate export |
| [Changelog](CHANGELOG.md) | Changes to variant calling, defaults and output formats by release |

## Citation

Please cite [AsmSV](https://github.com/Milia1368/AsmSV) and report the version printed by `asmSV --version`, the source revision and the alignment preset.

## Support

Report bugs and request features through [GitHub Issues](https://github.com/Milia1368/AsmSV/issues). For bug reports, include the AsmSV version, the command you ran and a minimal reproducible example using synthetic data. Remove sample identifiers and private file paths before posting.

## License

AsmSV is distributed under the [MIT License](LICENSE).
