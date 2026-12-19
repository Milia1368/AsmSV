# AsmSV 结构变异检测与结果判读

[安装与比对](../README.md#quick-start) · [参数说明](USAGE.md) · [输出格式](OUTPUT_FORMAT.md) · [字段说明](ANNOTATION_FIELDS.md) · [复杂变异实例](CSV_EXAMPLES_ZH.md)

## 输入与运行

将两个单倍型的组装序列分别比对到同一份参考基因组，保留主比对、补充比对和 CIGAR 信息。对于与参考基因组差异较小的人类组装，建议使用 minimap2 的 `asm5` 模式并加上 `--eqx`。如果已有 BAM 文件，可直接运行以下命令。

```bash
samtools faidx reference.fa
asmSV --aligner minimap2 --ref reference.fa \
  --bam1 hap1.bam --bam2 hap2.bam --sample SAMPLE -o calls.vcf
```

`--ref` 指定比对时使用的参考基因组。每条参与检测的 contig 只要在对应 BAM 中有一条记录保留完整的 `SEQ`，就可以省略该单倍型的组装 FASTA。部分补充比对含有硬剪切并不影响这一点。

若程序提示 `no complete SEQ`，请为受影响的单倍型提供原始组装 FASTA。例如，先用 `samtools faidx hap1.fa` 建立索引，再将 `--query-fasta1 hap1.fa` 加入上述命令。第二个单倍型使用 `--query-fasta2 hap2.fa`。指定 FASTA 后，程序从中读取 contig 序列，沿用已有的 BAM 比对。两种来源的碱基一致时，序列复核使用的信息相同。

## 从比对链到变异

AsmSV 在每条 contig 上联合评价比对块，根据比对得分、组装序列的未覆盖或重复覆盖长度，以及参考位置、方向和染色体的变化选择比对链。随后，程序从链中确定共线主干。相邻主干比对块作为两侧的锚点，界定组装上的待检片段和参考上的目标位置。两锚点之间偏离主干的比对块构成分支。

- **主干上的局部变异。** AsmSV 从 CIGAR 提取插入和删除，并检查相邻共线比对片段间的间隙。若组装或参考上的间隙小于 `--gap-tol`（默认 100 bp），程序按净长度变化判断插入或删除。若两侧间隙均达到该阈值，程序进一步比较序列。对于解析为局部替换的等位变异，去除两端相同的序列后，插入和删除均达到 `--min-sv`（默认 30 bp）时报告 `DELINS`。
- **分支上的重排。** 程序沿 contig 顺序，根据比对到的参考染色体、方向、次序和间隔，将相邻分支比对块按候选来源分组。将组装片段与候选来源区间比较，可定位片段内部的插入或删除。再结合目标边界、片段间的连接及原拷贝是否保留等证据，判定倒位、复制、带来源注释的插入或替换等结构。符合复合变异模板的结构可由一个 `CPX` 父事件及其组件共同表示。
- **复制来源。** 额外拷贝与保留的原拷贝同向、直接相邻且连接处没有未解释序列时，可报告 `<DUP:TANDEM>`。缺少来源比对时，默认仅检查插入点紧邻的参考序列。使用 `--dup-source-search local` 可在同一染色体上扩大搜索范围，默认半径为 100 kb。搜索半径只影响候选来源的发现，复制类型取决于拷贝的相对位置和方向。

## 结构跨度与净长度

`SVLEN` 的含义取决于 `SVTYPE`。简单倒位用正值表示倒位跨度。`DELINS` 和 `CPX` 用带符号的整数表示等位变异模型的净长度变化，正数表示增加，负数表示减少，零表示长度不变。替换的两侧长度分别见 `INS_LEN` 和 `DEL_LEN`。带 `ALLELE_MODEL=REPLACEMENT` 的 `INS` 或 `DEL` 也保留两侧序列。

例如，在一段 249 bp 的倒位左端插入 1,650 bp，父记录为 `CPX_TYPE=insINV;INV_SPAN=249;EDIT_INS_LEN=1650;SVLEN=1650`。倒位只改变方向。按倒位长度分组应读取 `INV_SPAN`，按复制模板长度分组应读取 `DUP_TEMPLATE_LEN`。对于含额外编辑的倒位、复制或单来源插入，`EDIT_INS_LEN` 和 `EDIT_DEL_LEN` 汇总已报告的编辑长度。连接处的插入可能已计入 `EDIT_INS_LEN`，请勿重复相加。

双来源插入的父记录用 `TEMPLATE_COUNT=2` 标识。`TARGET_INS_LEN` 是内部编辑后实际插入目标位点的片段总长度，`TARGET_DEL_LEN` 是目标位点被替换的参考序列长度。两者之差为 `SVLEN`。子记录的 `SOURCE_SEGMENT_INDEX` 按目标参考正向的排列顺序标识第一个或第二个来源片段。

## 如何统计等位变异、组件与断点连接

| 要回答的问题 | 查询文件与判读方法 |
| --- | --- |
| 检测到哪些等位变异？ | 查看 `calls.vcf` 中的 `SVTYPE`、`FILTER` 及样本的 `GT`、`FT`。按主记录计数，避免重复累加其他文件中的同一事件。 |
| 一个复合事件有哪些编辑？ | 用主记录的 ID 匹配 `calls.vcf.components.vcf` 的 `EVENT` 或 `PARENT_EVENT`。结合 `EDIT_CONTEXT` 区分目标位置、连接处和新增拷贝内部的编辑。 |
| 哪些插入和删除可用于参考坐标下的比较？ | 查看 `calls.vcf.indels.vcf`。串联复制可在该文件中表示为插入。`INDEL_PROJECTION=NET_LENGTH` 表示按净长度投影的插入或删除。比较替换序列时请查看主记录或组件记录。 |
| 哪两个断端相连？ | 在 `calls.vcf.rearrangement_junctions.vcf` 中，用互指的 `MATEID` 识别一对 BND。每对计算为一个连接。`JUNCTION_SCOPE=EVENT` 时，可用主记录的 `EVENT_JUNCTIONS` 关联 `JUNCTION_ID`。 |
| 哪些区域仍未完整解析？ | 在 `calls.vcf.regions.bed` 按 `REGION_ID` 汇总参考区间。符合条件的区域在主 VCF 中另以 `FILTER=CRR` 标注。 |

例如，组装上的比对路径为 `chr1 → chr2 → chr1` 时，若进入和离开 chr2 片段的两个连接均有支持，重排连接文件中会出现两对 BND，共四条记录。判断原拷贝是否保留或是否发生相互易位，还需检查来源位置的证据。`SINGLE_BREAKEND` 表示只有一个断端得到独立支持，`UNVERIFIED_SWITCH` 表示比对路径发生跨染色体切换、实际连接尚未核实。两者均应单独统计。

## 未完整解析的区域与分型

候选重排区域（CRR）提示局部存在重排证据，完整结构仍未确定。区域内的来源分组及候选类型便于定位后续复核对象。高质量比对提示反向片段时，可查看 `CRR_INV_CORE` 和 `CRR_INV_BASIS`。若局部序列支持倒位而两端连接尚未核实，程序也可单独报告带 `FILTER=INV_JUNCTIONS_UNVERIFIED` 的倒位观测。两类记录的二倍体基因型均为缺失，统计通过过滤的等位变异时应排除这些记录。[CRR 判读实例](CRR_EXAMPLE.md#中文判读)

当只有一个单倍型支持某个变异时，默认分型模式会检查另一单倍型是否提供跨越目标区间的参考支持。若证据不足，部分记录仍保留 `0/1` 估计并通过样本字段 `FT` 标记。需要保留另一等位基因的不确定性时，可选用 `--genotyping evidence`。具体策略见[分型选项](USAGE.md#genotyping-policy)。
