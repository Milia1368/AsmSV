# AsmSV

AsmSV detects structural variants from two haplotype-resolved genome assemblies aligned to the same reference. It uses collinear alignments to locate variant sites, groups non-collinear alignments by candidate source, and checks sequence differences and breakpoint junctions to resolve inversions, duplications and composite alleles. For incompletely resolved regions, it reports the available local evidence.

**Version** `1.8.5.dev1`

## Installation

From the directory containing `pyproject.toml`, install AsmSV and its dependencies in a Python 3.10+ environment.

```bash
python -m pip install .
asmSV --version
```

## Quick start

### Recommended inputs

- **Assemblies.** Use high-quality, haplotype-resolved assemblies. Contigs that span a rearrangement and its flanking sequence help AsmSV locate the breakpoints and resolve the structure.
- **Human reference.** For analyses of the primary nuclear chromosomes, we recommend a reference FASTA restricted to chromosomes 1–22, X and Y. Include additional contigs when they are part of the study. Select the reference sequences before alignment and use the same FASTA for both haplotypes and for variant calling.
- **Alignment.** For human assemblies closely related to the reference, we recommend minimap2 with the `asm5` preset. Include `--eqx` to distinguish exact matches from mismatches in the CIGAR string, and retain supplementary alignments for breakpoint detection. [Minimap2 manual](https://lh3.github.io/minimap2/minimap2.html)

For details of the detection algorithm and its evaluation, see the [AsmSV manuscript](#citation).

### Alignment and variant calling

Align each haplotype separately, then supply both BAM files to AsmSV.

```bash
samtools faidx reference.fa
minimap2 -ax asm5 --eqx -t 16 reference.fa hap1.fa | samtools view -b -o hap1.bam
minimap2 -ax asm5 --eqx -t 16 reference.fa hap2.fa | samtools view -b -o hap2.bam

asmSV --aligner minimap2 --ref reference.fa \
  --bam1 hap1.bam --bam2 hap2.bam --sample SAMPLE -o calls.vcf
```

AsmSV requires the aligner name and reads the upstream preset (here `asm5`) from the BAM header when available. AsmSV uses the same default scores across upstream presets. Use `--preset-file` to supply custom alignment scores or path penalties. [Custom scoring](docs/USAGE.md#custom-scoring)

The command above uses the contig sequences stored in the BAMs. If any contig used for calling lacks a full-length `SEQ` record, supply the indexed assembly FASTA for that haplotype with `--query-fasta1` or `--query-fasta2`. [Input requirements](docs/USAGE.md#basic-command)

To try the caller without an aligner, run the [small installation example](docs/USAGE.md#installation-example).

## Output files

| File | Interpretation |
| --- | --- |
| `calls.vcf` | Main structural variant alleles, including composite events. Candidate rearrangement regions (CRRs) are annotated with `FILTER=CRR` and a missing genotype. |
| `calls.vcf.components.vcf` | Local sequence edits assigned to a parent event. |
| `calls.vcf.indels.vcf` | Insertions and deletions expressed relative to the reference, suitable for indel benchmarking. |
| `calls.vcf.rearrangement_junctions.vcf` | Supported rearrangement junctions and filtered observations of uncertain chromosome switches. Each reciprocal breakend pair represents one junction. |
| `calls.vcf.regions.bed` | Reference intervals associated with incompletely resolved regions. Use `REGION_ID` to link intervals belonging to the same region. |

An event can appear in several files. Count alleles in the main VCF, edits in the component VCF and junctions in the rearrangement VCF.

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

If you use AsmSV in your research, please cite the accompanying manuscript.

> [Authors]. [Article title]. *[Journal or preprint server]* ([Year]). [DOI or manuscript URL].

## License and support

AsmSV is distributed under the [MIT license](LICENSE). When reporting an issue, include the AsmSV version, command, relevant VCF or BAM header fields and a minimal example if available. [GitHub Issues](https://github.com/Milia1368/AsmSV/issues)
