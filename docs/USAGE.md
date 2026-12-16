# Running AsmSV

AsmSV 1.8.6 calls structural variants from two haplotype-resolved assemblies aligned to the same reference. A calling run requires four arguments. All other caller options are listed below with their defaults. Run `asmSV --help` for the command-line synopsis.

[Basic command](#basic-command) · [Directories and BAM reuse](#reuse-sorted-bams) · [Calling options](#calling-options) · [Custom scoring](#custom-scoring) · [Troubleshooting](#detailed-evidence-and-troubleshooting)

## Basic command

```bash
asmSV --aligner minimap2 --bam1 hap1.bam --bam2 hap2.bam --ref reference.fa
```

This writes `results.vcf` in the current directory, uses sample name `SAMPLE` and runs with four threads. To set the sample and output path, add `--sample HG002 -o results/HG002.vcf`. For assembly-to-BAM commands, see the [quick start](../README.md#quick-start).

| Required argument | Value | Purpose |
| --- | --- | --- |
| `--aligner` | `minimap2`, `winnowmap` or `vacmap` | Aligner used to produce both BAM files. |
| `--bam1` | BAM path | Haplotype 1 alignments. Preserve primary and supplementary records and their CIGAR strings. |
| `--bam2` | BAM path | Haplotype 2 alignments against the same reference. |
| `--ref` | Indexed FASTA path | Reference used for alignment. BAM reference names and lengths must agree with this FASTA. Index it with `samtools faidx reference.fa`. |

### Assembly sequences and alignment settings

| Optional argument | Default | Purpose |
| --- | --- | --- |
| `--query-fasta1`, `--query-fasta2` | Read the contig sequence from the corresponding BAM | Indexed assembly FASTA for haplotype 1 or 2. Supply it for any haplotype whose BAM lacks a full-length `SEQ` record for a contig used in calling. Each FASTA can be supplied independently. |
| `--aligner-preset` | Read the mode from BAM `@PG` when available | Declare and check the upstream alignment mode. Supported modes are `asm5`, `asm10`, `asm20` for minimap2 and Winnowmap, and `asm` for VACmap. If the mode is absent, AsmSV assumes `asm5` or, for VACmap, `asm`. Specify the actual mode if it differs from that fallback. |
| `--preset-file` | Built-in scoring | Schema 5 JSON file overriding AsmSV's alignment scores (`aq`) or path penalties (`dp`). All upstream aligners use the same default caller scores. [Custom scoring](#custom-scoring) |

**When to supply a FASTA.** One full-length BAM sequence per contig is sufficient even if supplementary records are hard-clipped. When no record contains the complete sequence, AsmSV stops with `no complete SEQ` and names the contig. For example, if only haplotype 1 needs a FASTA, run

```bash
samtools faidx hap1.fa
asmSV --aligner minimap2 --ref reference.fa \
  --bam1 hap1.bam --bam2 hap2.bam --query-fasta1 hap1.fa \
  --sample SAMPLE -o calls.vcf
```

Add `--query-fasta2 hap2.fa` after indexing `hap2.fa` if both are needed. For each supplied FASTA, AsmSV reads the contig bases from that file and uses the existing BAM alignments. Use the **same assembly used for alignment**. AsmSV checks names and lengths and samples sequence ends when available. These checks can miss differences elsewhere in a contig.

AsmSV can locate individual sequence differences using the `=` and `X` CIGAR operations or the `MD` and `cs` tags. `NM` alone supplies counts.

## Reuse sorted BAMs

AsmSV processes all alignments of a contig together, so it groups each BAM by query name. For repeated runs, keep sorted BAMs in a persistent cache and use fast temporary storage for sorting and intermediate evidence.

```bash
asmSV --aligner minimap2 --bam1 hap1.bam --bam2 hap2.bam --ref reference.fa \
  --work-dir cache --scratch-dir scratch --sample HG002 -o results/HG002.vcf
```

Here `cache` and `scratch` are example **directory names** relative to the current working directory. Both options take one writable directory path. Choose any name, or supply an absolute path. AsmSV creates the directories when needed.

| Optional argument | Default | What it stores and when it is reused |
| --- | --- | --- |
| `--work-dir DIR` | Beside each input BAM | Persistent cache of BAMs sorted by query name and their validation metadata. On later runs, use the same directory to reuse matching caches automatically, including after changing calling parameters or the output name. |
| `--scratch-dir DIR` | System temporary directory | Parent directory for per-run sort chunks and intermediate structural evidence. AsmSV removes its temporary subdirectories on normal completion. Later runs can use the same parent directory and create fresh temporary files. |
| `--sorted-bam1 FILE`, `--sorted-bam2 FILE` | Automatic selection for each haplotype | Explicit paths to existing query-name-sorted copies of `--bam1` and `--bam2`. Supply either or both alongside the original inputs. File names are arbitrary. Each supplied BAM must declare `@HD SO:queryname`, group records by query name, and contain the same alignments and reference/read-group dictionaries as its original. |

**Selection order.** For each haplotype, AsmSV first uses an explicitly supplied sorted BAM. Otherwise, it reads an input already marked `SO:queryname` directly. For other inputs it checks its cache and looks for a matching query-name-sorted BAM beside the input. An existing candidate without matching validation metadata is checked against the original alignment records. If no valid copy is available, AsmSV sorts the input and saves a new cache. An invalid *explicitly supplied* sorted BAM raises an error.

**Cache names.** With input `hap1.bam` and no `--work-dir`, a newly created cache is `hap1.asmsv.qname.bam` with metadata in `hap1.asmsv.qname.bam.json`. With `--work-dir cache`, the new files are `cache/<key>.qname.bam` and `cache/<key>.json`. The key uses the original BAM's absolute path, size and modification time. Keep the generated names and metadata together for fast validation. If AsmSV finds an existing valid BAM elsewhere beside the input, the metadata can point to that file. A read-only input directory is sufficient when a writable work directory is supplied.

**Checking reuse.** In `<output>.run.json`, inspect `bam_preparation.hap1` and `bam_preparation.hap2`. Each gives the selected path and an `action`, such as `sorted-new` (sorted during this run), `receipt-cache` (reused a validated cache), or `input-already-queryname` (used the original directly). Variant calling runs again each time. If the cache has been removed, AsmSV searches for a valid sorted copy and rebuilds it if needed.

## Calling options

All arguments in this section are optional. Directory and cache options are listed above. Options shown together as aliases set the same value.

### Output and execution

| Option | Default | Effect |
| --- | --- | --- |
| `-o`, `--output FILE` | `results.vcf` | Path to the main VCF. Parent directories are created as needed. Use a filename such as `results/HG002.vcf` or `results/HG002.vcf.gz` for BGZF compression. Companion suffixes are appended to the complete name. |
| `--sample NAME` | `SAMPLE` | Sample name in the VCF. Use a nonempty name without whitespace. |
| `-t`, `--threads N` | 4 | Worker budget shared across haplotypes, also used for BAM sorting. Minimum 1. |
| `--sequence-transport MODE` | `auto` | `auto` uses shared memory for large BAM-derived query sequences when available. `copy` transfers them to workers by copying. |
| `--vcf-info LEVEL` | `minimal` | `minimal` writes biological annotations. `full` adds diagnostic INFO fields to the VCFs. |
| `--write-evidence` (alias `--junction-vcf`) | Off | Also write `.events.jsonl`, `.regions.jsonl` and the full connection projection `.junctions.vcf`. The default rearrangement junction VCF is always written. |
| `--trace-dir DIR` | Off | Retain per-contig JSON diagnostics for input alignments, selected paths and candidate calls. Use a separate trace directory for each run whose traces you want to keep. |
| `--debug` | Off | Enable debug-level logging. |
| `-h`, `--help` · `--version` | — | Print help or the installed version and exit. These commands run without BAM or FASTA inputs. |

With `-o calls.vcf.gz`, the main VCF is compressed and companion VCFs retain names such as `calls.vcf.gz.components.vcf`. Use distinct output paths for concurrent runs. When reusing an output name, read the new results once `.run.json` reports `COMPLETE`. [Output files and coordinates](OUTPUT_FORMAT.md)

### Detection thresholds and local sequence checks

| Option | Default | Effect |
| --- | --- | --- |
| `--min-mapq N` | 10 | Minimum MAPQ for an alignment to enter path selection. Range 0–254. MAPQ 255 denotes unknown mapping quality. |
| `--min-sv BP` | 30 | Minimum SV length. For sequence-resolved replacements, AsmSV checks the inserted and deleted lengths separately after trimming matching ends. [Examples](OUTPUT_FORMAT.md#sequence-resolved-replacements) |
| `--min-inv BP` (alias `--min-inv-size`) | Follows `--min-sv` | Minimum span of a standalone inversion. Inversion-containing composite templates have their own criteria. |
| `--gap-tol BP` | 100 | Gap tolerance for split alignments and local sequence interpretation. Lowering it allows shorter gaps on both the query and reference to enter replacement analysis. Minimum 1. |
| `--max-ref-gap BP` | 150,000 | Reference-gap limit for the heuristic gap interpretation. Exact sequence models and CIGAR-supported indels are evaluated separately. Minimum 1. |
| `--max-indel-size BP` | `-1` (off) | Mark INS/DEL longer than the given size with `FILTER=OVERSIZE`. Records at the limit remain within the cap. |
| `--max-sv BP` | 1,500,000 | Mark duplication-model calls `OVERSIZE` when their added length reaches this threshold. Use `-1` to disable this duplication filter. |
| `--dup-source-search MODE` (alias `--copy-source-search`) | `adjacent` | For an insertion, check adjacent reference sequence for a candidate copy source. `local` searches the same chromosome within the specified radius. `off` skips this search. Branch alignments can independently supply source evidence. |
| `--dup-source-radius BP` (alias `--copy-source-radius`) | 100,000 | In `local` mode, maximum distance from the insertion site to the candidate source start. Accepts zero. |
| `--replacement-realign MODE` | `off` | `fallback` attempts bounded wavefront realignment after unresolved local sequence comparisons. Requires the optional `pywfa` dependency, available with `python -m pip install '.[realign]'` from source. |
| `--repeat-indel-rescue on/off` | `on` | In an unresolved repetitive gap between backbone alignments, check whether one indel with at most one accompanying substitution explains the gap. |
| `--seed-max-bases BP` | 20,000 | Local sequence-comparison budget. For seed chaining, this applies to query and reference lengths combined. Larger comparisons may still use an exact or sparse-seed model. Minimum 1. |
| `--seed-max-blocks N` | 1,000 | Limit the number of candidate matching blocks in local seed chaining and bounded overlap checks. Minimum 1. |

Both enabled `OVERSIZE` thresholds must be at least `--min-sv`. They flag records in the VCF.

### Genotyping policy

| Option | Default | Effect |
| --- | --- | --- |
| `--genotyping MODE` | `assembly` | Select how to genotype an ALT allele observed on one haplotype. The three policies are described below. |

- **`assembly`** checks the other haplotype for reference support. For ordinary one-sided ALT alleles, it retains a dosage estimate of `0/1` and sets sample `FT` when reference support is insufficient.
- **`evidence`** reports a partial genotype such as `1/.` when the other haplotype lacks adequate reference evidence.
- **`presence`** assigns genotypes from haplotype presence alone.

Under either evidence-aware policy, an edit confined to an added copy or its junction may have a partial genotype. Read `FT` for genotype confidence and `PS` for local phase. [Genotype annotations](ANNOTATION_FIELDS.md#genotypes)

### Masking and unresolved regions

| Option | Default | Effect |
| --- | --- | --- |
| `--mask FILE` | Off | Exclude variant candidates overlapping a reference BED (plain text or gzip). For an interval allele the mask must cover at least half its span. A point allele is tested at one base. Dependent edits and projections follow their parent. Regional diagnostics remain available. |
| `--region-vcf on/off` | `on` | Include eligible candidate rearrangement region (CRR) summaries in the main VCF with `FILTER=CRR`. With `off`, the regional BED remains available. |
| `--region-ref-gap BP` | 100,000 | Maximum reference gap for grouping consecutive candidate source blocks in an unresolved region. |
| `--region-query-gap BP` | 20,000 | Maximum assembly gap from the current group's extent to the next candidate block. |

Both region grouping thresholds accept zero. They affect regional annotations independently of the criteria for calling a duplication or resolving a source segment. [Worked CRR example](CRR_EXAMPLE.md)

## Custom scoring

Supply `--preset-file scoring.json` to override individual alignment scores (`aq`) or dynamic programming penalties (`dp`). For example, this schema 5 JSON changes the base chromosome-switch penalty from 500 to 250. Omitted values retain their defaults.

```json
{
  "schema_version": 5,
  "dp": { "cross_chromosome": 250 }
}
```

With `-o calls.vcf`, the resolved settings are saved in `calls.vcf.preset.json`. [Complete default scoring configuration](../presets/common-assembly-hq-v5.json)

## Installation example

Run the bundled example from the source directory after installation.

```bash
python examples/make_toy_inputs.py --output toy
asmSV --aligner minimap2 --bam1 toy/hap1.bam --bam2 toy/hap2.bam \
  --ref toy/reference.fa -t 2 -o toy/calls.vcf
```

Haplotype 1 contains a 200 bp deletion and a 60 bp insertion. Both can be inspected in `toy/calls.vcf.indels.vcf`.

## Detailed evidence and troubleshooting

| Observation | What to inspect |
| --- | --- |
| The input BAM directory is read-only | Use a writable `--work-dir` or supply the known query-name-sorted BAMs explicitly. |
| A later run spends time scanning BAMs | Check the cache paths and validation metadata. A matching file without valid metadata can require a full content comparison. See `bam_preparation` in the run JSON. |
| The reference dictionary or assembly sequence fails validation | Check the FASTA indexes, reference names and lengths, and the haplotype assignment of each input. Supply the assembly FASTA for a contig with incomplete BAM sequence. |
| A run stopped before completion | Inspect `.log` and the status in `.run.json`. A failed run can leave a mixture of new and previous output files. After a successful default rerun, AsmSV removes managed optional evidence files from the preceding run at that prefix. |
| An indel or junction appears in several views | Follow the event, component and junction identifiers before counting. [Output format](OUTPUT_FORMAT.md) |
| A region or allele needs closer inspection | Use `REGION_ID` for regional evidence and `EVENT_JUNCTIONS` for allele-specific junctions. [Annotation fields](ANNOTATION_FIELDS.md) · [Visualization and export](VISUALIZATION.md) |

The run JSON records input identities, effective configuration, BAM preparation and completion status. See `.resources.json` for elapsed time, CPU and memory use.
