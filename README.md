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

**Version 1.8.6** · VCF 4.2 · Annotation schema v11

[Installation](#installation) · [Quick start](#quick-start) · [Usage](docs/USAGE.md) · [Output format](docs/OUTPUT_FORMAT.md) · [中文指南](docs/STRUCTURAL_CALLING_1.8.6_ZH.md)

## Installation

AsmSV requires Python 3.10 or later. Installing directly from GitHub also requires Git.

```bash
python -m pip install "git+https://github.com/Milia1368/AsmSV.git@v1.8.6"
asmSV --version
```

To install from source, run `python -m pip install .` in the directory containing `pyproject.toml`.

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

If no BAM record contains the full sequence of a contig used for calling, provide the [indexed assembly FASTA for that haplotype](docs/USAGE.md#assembly-sequences-and-alignment-settings).

AsmSV reads the alignment preset from the BAM header when available and uses the same [default scoring parameters](docs/USAGE.md#custom-scoring) across presets.

## Output files

| File | Interpretation |
| --- | --- |
| `calls.vcf` | SV alleles and composite events. Review filtered inversion observations and candidate rearrangement regions (`FILTER=CRR`) separately from PASS calls. |
| `calls.vcf.components.vcf` | Local sequence edits assigned to a parent event. |
| `calls.vcf.indels.vcf` | Insertions and deletions expressed relative to the reference, suitable for indel benchmarking. |
| `calls.vcf.rearrangement_junctions.vcf` | Supported rearrangement junctions and filtered observations of uncertain chromosome switches. Each reciprocal breakend pair represents one junction. |
| `calls.vcf.regions.bed` | Reference intervals associated with incompletely resolved regions. Use `REGION_ID` to link intervals belonging to the same region. |

An event can appear in several files. Count alleles in the main VCF, edits in the component VCF and paired junctions in the rearrangement VCF. Check `calls.vcf.run.json` for completion and `FORMAT/FT` for genotype warnings.

See the output guide for [links between records](docs/OUTPUT_FORMAT.md#record-links-and-jsonl-lookup) and [how to interpret `SVLEN` for replacements](docs/OUTPUT_FORMAT.md#sequence-resolved-replacements).

## Documentation

| Resource | Scope |
| --- | --- |
| [Usage](docs/USAGE.md) | Input requirements, parameters, genotyping modes and BAM cache reuse |
| [Output format](docs/OUTPUT_FORMAT.md) | Record types, coordinates and links between events, components and junctions |
| [Annotation fields](docs/ANNOTATION_FIELDS.md) | Field definitions for sources, orientation, genotype and supporting evidence |
| [Complex variant examples (English)](docs/CSV_EXAMPLES_EN.md) · [中文](docs/CSV_EXAMPLES_ZH.md) | Worked examples of duplications, inversions and sequence replacements |
| [CRR example (English and Chinese)](docs/CRR_EXAMPLE.md) | Interpretation of an unresolved region and its junction evidence |
| [Visualization and export](docs/VISUALIZATION.md) | Composite allele plots and breakpoint coordinate export |

## Citation

If you use this release, please cite the software and report the version and alignment preset.

> AsmSV contributors (2026). [AsmSV, version 1.8.6](https://github.com/Milia1368/AsmSV/tree/v1.8.6) [Computer software]. GitHub.

## License and support

When reporting an issue, include the AsmSV version, command, relevant header fields and a minimal synthetic example. Remove sample identifiers, private file paths and sensitive sequence data.

[MIT License](LICENSE) · [GitHub Issues](https://github.com/Milia1368/AsmSV/issues) · [Changelog](CHANGELOG.md)
