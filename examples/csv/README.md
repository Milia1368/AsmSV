# CSV example data · 复杂结构变异示例

These files contain five AsmSV 1.3.0 alleles and one partially resolved region from HG002 aligned to CHM13v2.0. The VCF data rows preserve the original calls. The JSONL excerpts retain linked objects and their original block indices. Example IDs are specific to these files. [English interpretation](../../docs/CSV_EXAMPLES_EN.md) · [中文判读](../../docs/CSV_EXAMPLES_ZH.md)

| File | Contents / 内容 |
| --- | --- |
| `data/calls.vcf` | 5 main report rows / 五条主报告 |
| `data/calls.vcf.components.vcf` | 6 linked components / 六条关联组件 |
| `data/calls.vcf.indels.vcf` | 5 reference INS/DEL projections / 五条参考投影 |
| `data/calls.vcf.junctions.vcf` | 20 BND rows, 10 reciprocal mate pairs / 二十条BND、十对mate |
| `data/calls.vcf.events.jsonl` | Selected record indices, events, contexts, atoms and referenced blocks / 选择后的结构证据 |
| `data/calls.vcf.regions.jsonl` | Metadata and one PARTIAL region / 元数据及一个PARTIAL区域 |
| `data/calls.vcf.regions.bed` | Reference projections of that region / 区域的参考投影 |
| `data/provenance.json` | Original source/row hashes, exact IDs, selection and subset hashes / 来源与原始行哈希、ID、摘录规则 |
| `inspect_csv.py` | Read-only event/region inspection / 只读查询脚本 |
| `figures/` | REF/ALT schematics for E1–E3 and [three simulated examples](../../docs/VISUALIZATION.md#simulated-examples) / E1–E3 及三个模拟示例的结构示意图 |

## Run the examples

```bash
asmSV-cpx --vcf examples/csv/data/calls.vcf --scope csv --out-prefix plots/calls
python examples/csv/inspect_csv.py --vcf examples/csv/data/calls.vcf \
  --event EVENT.47c90f8bd1c8324ff795918f
python examples/csv/inspect_csv.py --vcf examples/csv/data/calls.vcf \
  --region REGION.440fcc21c1282d2a732619c3
```

The CSV scope returns five records and the CPX-only scope returns three. The region is separate. For an example of a main-VCF CRR linked to the default rearrangement file and BED, see the [1.8.5.dev1 CRR walkthrough](../../docs/CRR_EXAMPLE.md).
