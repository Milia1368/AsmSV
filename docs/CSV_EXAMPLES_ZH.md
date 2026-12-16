# 复杂结构变异判读实例

以下五个等位取自 AsmSV **1.3.0** 的 HG002–CHM13v2.0 结果。示例保留原始记录 ID、注释和基因型，便于用当前浏览器查看父事件及其组件。1.8.5.dev1 的 CRR 判读另附实例。[English](CSV_EXAMPLES_EN.md) · [数据与命令](../examples/csv/README.md) · [CRR 判读实例](CRR_EXAMPLE.md#中文判读)

## 主记录索引

当前版本的[四类 CPX 及其字段](ANNOTATION_FIELDS.md#cpx-types-and-component-labels)和[跨染色体重排的等位与断点记录](OUTPUT_FORMAT.md#interchromosomal-rearrangements)可与下列实例对照。

| 示例 | 主记录 ID | 原类型 / 导出类别 |
| --- | --- | --- |
| E1 | `EVENT.fec02c216e5187917e8344ee` | CPX / DUP_WITH_EDITS |
| E2 | `EVENT.28d094bb75442489a57a3cda` | CPX / INV_WITH_EDITS |
| E3 | `EVENT.47c90f8bd1c8324ff795918f` | CPX / DUP_WITH_EDITS |
| E4 | `EVENT.ee56f9532e91fd95587bd829` | DUP / INVERTED_DUPLICATION |
| E5 | `SV.DELINS.000004` | DELINS / REPLACEMENT |

### E1：复制连接处有插入

chr1 主行 `POS=151342564;END=151342617;SVLEN=708`，组成 `DUP,INS`。来源长 53 bp，连接组件 `SV.INS.000109` 长 655 bp，`EDIT_CONTEXT=DUPLICATION_JUNCTION`；indels 视图给出完整新增等位的 708 bp INS：**53+655=708**。

![E1：复制与连接插入](../examples/csv/figures/E1_dup_junction.svg)

父 CPX、655 bp 组件、708 bp 投影不是三个事件。INS 位于断点，不必在 CPX_INTERVALS 中占等长参考区间。父 `GT=0|1;PS=2811`，组件 `GT=1/.;FT=NONREFERENCE_COMPONENT`，不同 GT 不否定父子归属。

### E2：倒位及两侧删除

以下为字段摘录，换行不构成合法 VCF 数据行：

~~~text
ID=EVENT.28d094bb75442489a57a3cda
CHROM=chr5;POS=8195511;END=8200458;SVTYPE=CPX;SVLEN=-4596
CPX_TYPE=delINVdel;CPX_COMPONENTS=INV,DEL,DEL
CPX_INTERVALS=INV_chr5:8197305-8197655,
              DEL_chr5:8195512-8197304,DEL_chr5:8197656-8200458
~~~

![E2：倒位与两侧删除](../examples/csv/figures/E2_delinvdel.svg)

| 组成 | 长度 | 记录归属 |
| --- | ---: | --- |
| 左 DEL | 1793 bp | `SV.DEL.000002` |
| INV | 351 bp | 父 CPX/JSON 框架，不另需 INV 组件 |
| 右 DEL | 2803 bp | `SV.DEL.000003` |

整体参考跨度 4947 bp，净差 −4596 bp；CPX_COMPONENTS 不是 ALT 片段顺序。JSON 的连接为 `8195511_R↔8197655_R`、`8197304_L↔8200458_L`。`target_strand=-`、source strand `+` 表示**相对目标框架倒向**，不能只凭 source 的正号判断。

父为 `0/1;FT=NO_REFERENCE_SUPPORT`；左 DEL 也带 FT，右 DEL 为 `1|0;PS=2294`。父和组件分别依据各自所需参考证据分型。

### E3：删除发生在新增拷贝内

chr3 主行 `CPX_COMPONENTS=DUP,DEL,INS;SVLEN=10898`：

| 组件 | 长度 | EDIT_CONTEXT |
| --- | ---: | --- |
| `SV.DEL.000001` | −373 bp | ADDED_DUPLICATE |
| `SV.INS.000485` | 6116 bp | DUPLICATION_JUNCTION |

![E3：新增拷贝内部编辑](../examples/csv/figures/E3_copy_local_edit.svg)

该 DEL 表示新增拷贝相对于来源缺少的部分，不是来源原位 DEL。因此 indels 视图保留完整 10898 bp INS 投影，不将 373 bp DEL 当作参考原位删除。

来源跨度为 5159 bp，实际新增遍历为 4782 bp：**4782+6116=10898**。`5159−373+6116=10902` 相差 4 bp，因为 SV 组件不列出所有小变异，不能代替实测 query 长度。父为 `0/1;FT=NO_REFERENCE_SUPPORT`，组件均为 `1/.;FT=NONREFERENCE_COMPONENT`。

### E4：倒向复制仍可报告原生 DUP

chr3 主行 `POS=432175;END=432221;SVLEN=46;DUP_TYPE=piDUP_RF`，目标断点为 432175。它进入广义 CSV，保留 `SVTYPE=DUP`，无需另造独立 INV；46 bp 是否纳入 ≥50 bp 研究需单独过滤。

原 INS 基础组件 `SV.INS.000415` 保留 `POS=432164` 和原 DNA；DUP 确认使用经 11 bp 等价锚平移后的端点，JSON 记录 `INS_ANCHOR_SHIFT`。这是完整等位检查后的规范化，不是任意移动或统一 ±1。

### E5：净长度零仍有替换

chr1 的 `SV.DELINS.000004`：

~~~text
POS=139844627;END=139844753
SVTYPE=DELINS;INS_LEN=126;DEL_LEN=126;SVLEN=0
GT:FT = 0/1:NO_REFERENCE_SUPPORT
~~~

126 bp 参考被另一段 126 bp 替换，不能按 `abs(SVLEN)` 排除。DELINS 本身是一条主记录，不要求独立 INS/DEL 组件，也不进入仅含 INS/DEL 的 indels 视图。

## 查询一个父事件

```bash
python examples/csv/inspect_csv.py --vcf examples/csv/data/calls.vcf \
  --event EVENT.47c90f8bd1c8324ff795918f
```

有事件 JSONL 时，可加 `--details` 查看关联编辑和比对证据。本组历史数据附有全量连接投影；对当前结果，脚本优先读取默认重排断点 VCF。[绘图与导出](VISUALIZATION.md) · [字段与坐标](ANNOTATION_FIELDS.md)
