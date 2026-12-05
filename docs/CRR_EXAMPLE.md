# Reading a candidate rearrangement region · CRR 判读实例

A CRR marks a reference location where the assembly alignment suggests rearrangement and the available evidence does not establish the complete structure. An individual allele or junction within that region can still be supported. This example uses **HG002 haplotype 2 aligned to CHM13v2.0**, called with **AsmSV 1.8.5.dev1**. The [three example files](../examples/crr/) contain the original same-region rows from the main VCF, rearrangement VCF and regional BED. The VCFs retain the full INFO profile. No optional JSONL is required.

## Inspect the example

From the project directory:

```bash
python examples/csv/inspect_csv.py --vcf examples/crr/calls.vcf.gz \
  --region REGION.28b8af2fc57ff6b678ae1b46
```

The main CRR record ID `CRR.a7576e14aa4f0924216d821a` also works with `--region`. The result includes **five main records** (one CRR and four PASS alleles), **five BED projections** and **two PARTIAL BND records**. The BNDs point to each other and share a junction ID, so they describe **one supported junction**.

| Question | Observed fields | Interpretation |
| --- | --- | --- |
| Where is the target? | Main `chr1:16557900–16626327`, `FILTER=CRR`, `GT=./.`. BED TARGET `chr1 16557899 16626327`. | Same target in VCF and BED coordinates. The missing genotype belongs to the region summary. |
| Where do the branch blocks align? | In assembly order, `chr1:16396441–16469821` and `chr1:16626415–16659841`. Both source groups have reference strand `-` and signatures `DUP+TRA:INTRA`. | Distinct assembly segments repeatedly cover reference sequence, and both source intervals lie outside the target on the same chromosome. Source-group bounds can span gaps. |
| Why does the region remain unresolved? | `CRR_REASONS=QUERY_OWNERSHIP_CONFLICT,TWO_SIDED_RESIDUAL`; `CRR_BRANCH_MIN_MAPQ=60`. | Alignments compete for some assembly bases. At a transition, both the assembly and reference have sequence left to explain. High mapping scores alone cannot assign those bases or determine the regional arrangement. |
| Which junction is supported? | The BNDs at VCF positions `chr1:16396441` and `chr1:16659841` share `JUNCTION_ID=ADJ.bd5c887eb06a255ceef110b7` and reciprocal `MATEID`. | The assembly supports this adjacency. PARTIAL records the incomplete surrounding structure. |
| What do I count? | `CRR_TYPES=DEL,DUP,INS,TRA:INTRA`; among the main rows are two PASS deletions and two PASS insertions. | Count the four alleles by their own records. Count the regional annotation and the junction separately. The four candidate labels are a summary of signals. |

The region key links all three views. If detailed evidence was requested, the same key selects the region object in `.regions.jsonl`. Its OBSERVED edge identifier `JUNC.b33d31aa1d0fcc10911beca0` is the value in `CRR_JUNCTIONS`; the VCF mate rows use the `ADJ.…` identifier above. Follow the links and coordinates appropriate to each file.

In the BED, columns 1–3 place a single interval on the reference and column 4 is the region key. Read `interval_role` before interpreting overlap with a gene or repeat. Here one TARGET row locates the candidate allele and four MEMBER rows locate the branch alignments. To measure overlap at the target, use the TARGET row. To examine where the supporting segments map, use the MEMBER rows.

## Other source-group signatures

`TRA:INTER` indicates a source on another chromosome. `TRA:INTRA` places a same-chromosome source entirely outside the target interval. `INV` indicates orientation opposite to the target, and `DUP` indicates repeated coverage of a reference interval by distinct assembly segments. `INS` and `DEL` describe gap or edit signals; `SOURCE_PATH` retains a source group lacking a more specific signature. Several signatures can occur together. A complete inversion or duplication call requires the corresponding template evidence.

## Why the structure remains unresolved

`CRR_REASON_CATEGORIES` groups limitations for comparison across regions. `CRR_REASONS` records the specific observations. In this example, QUERY_OWNERSHIP_CONFLICT falls under ALIGNMENT_AMBIGUITY and TWO_SIDED_RESIDUAL under STRUCTURE_UNRESOLVED. Other categories distinguish missing assembly or reference sequence (ASSEMBLY_GAP, REFERENCE_GAP), an open flank (OPEN_BOUNDARY), ambiguous sequence anchors (SEQUENCE_AMBIGUITY), an uncertain source (SOURCE_UNCERTAINTY), or a sequence check that exceeded its computational budget (COMPUTE_LIMIT). A region can have several reasons.

## 中文判读

先看目标位点，再看来源、未解析原因和实际连接。此例的目标位于 chr1，组装片段先后比对到目标外的两个同染色体区间。`TRA:INTRA` 标记这一位置关系，`DUP` 提示不同组装片段重复覆盖参考序列。两个标签可以同时出现在一个来源组中。要确认复制，还须有原位拷贝保留证据。

本例所有分支块的 MAPQ 均为 60，但相邻比对争用一部分组装碱基，而且在一处连接附近，组装和参考两侧均有未能解释的序列。AsmSV 因此将整体记为 CRR，同时保留四个独立的 PASS 变异。重排断点文件中的两条 PARTIAL BND 互为配对，共同支持一条连接。由这一条连接仍无法确定整个区域内各片段的排列。

[File and ID lookup](OUTPUT_FORMAT.md#record-links-and-jsonl-lookup) · [Field reference](ANNOTATION_FIELDS.md#junctions-and-incomplete-regions)
