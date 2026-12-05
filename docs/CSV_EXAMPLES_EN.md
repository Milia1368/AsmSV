# Worked examples of complex SVs

These five HG002–CHM13v2.0 alleles were reported by AsmSV **1.3.0**. The example VCF rows retain their original IDs, annotations and genotypes. Use the current browser to follow parent–component relationships; the 1.8.5.dev1 CRR example is provided separately. [中文](CSV_EXAMPLES_ZH.md) · [Data and commands](../examples/csv/README.md) · [Current CRR example](CRR_EXAMPLE.md)

## Main records

| Example | Main record ID | Native type / export class |
| --- | --- | --- |
| E1 | `EVENT.fec02c216e5187917e8344ee` | CPX / DUP_WITH_EDITS |
| E2 | `EVENT.28d094bb75442489a57a3cda` | CPX / INV_WITH_EDITS |
| E3 | `EVENT.47c90f8bd1c8324ff795918f` | CPX / DUP_WITH_EDITS |
| E4 | `EVENT.ee56f9532e91fd95587bd829` | DUP / INVERTED_DUPLICATION |
| E5 | `SV.DELINS.000004` | DELINS / REPLACEMENT |

### E1: insertion at the copy junction

The chr1 main row has `POS=151342564;END=151342617;SVLEN=708`, with `DUP,INS`. The source is 53 bp; junction component `SV.INS.000109` is 655 bp with `EDIT_CONTEXT=DUPLICATION_JUNCTION`. The indels view represents the complete 708-bp gain: **53+655=708**.

![E1: duplication and junction insertion](../examples/csv/figures/E1_dup_junction.svg)

The parent, 655-bp component and 708-bp projection are not three events. An INS occupies a port, so CPX_INTERVALS need not contain an equally long reference interval. Parent `GT=0|1;PS=2811` and component `GT=1/.;FT=NONREFERENCE_COMPONENT` do not invalidate ownership.

### E2: inversion and two flanking deletions

These are wrapped field excerpts, not valid input VCF rows:

~~~text
ID=EVENT.28d094bb75442489a57a3cda
CHROM=chr5;POS=8195511;END=8200458;SVTYPE=CPX;SVLEN=-4596
CPX_TYPE=delINVdel;CPX_COMPONENTS=INV,DEL,DEL
CPX_INTERVALS=INV_chr5:8197305-8197655,
              DEL_chr5:8195512-8197304,DEL_chr5:8197656-8200458
~~~

![E2: inversion and flanking deletions](../examples/csv/figures/E2_delinvdel.svg)

| Part | Length | Record ownership |
| --- | ---: | --- |
| Left DEL | 1793 bp | `SV.DEL.000002` |
| INV | 351 bp | Parent/JSON framework; no separate INV component required |
| Right DEL | 2803 bp | `SV.DEL.000003` |

The full reference span is 4947 bp; net change is −4596 bp. CPX_COMPONENTS is not ALT segment order. JSON joins `8195511_R↔8197655_R` and `8197304_L↔8200458_L`. With `target_strand=-` and source strand `+`, the source is **inverted relative to its target framework**; the source plus sign alone is insufficient.

Parent GT is `0/1;FT=NO_REFERENCE_SUPPORT`; the left DEL also carries FT, while the right DEL has `1|0;PS=2294`. Parent and component genotypes use their own reference-evidence requirements.

### E3: deletion within the added copy

The chr3 main row has `CPX_COMPONENTS=DUP,DEL,INS;SVLEN=10898`:

| Component | Length | EDIT_CONTEXT |
| --- | ---: | --- |
| `SV.DEL.000001` | −373 bp | ADDED_DUPLICATE |
| `SV.INS.000485` | 6116 bp | DUPLICATION_JUNCTION |

![E3: added-copy edits](../examples/csv/figures/E3_copy_local_edit.svg)

DEL identifies a missing portion of the added copy, not a source-locus deletion. The indels view therefore retains the full 10898-bp INS projection and excludes the 373-bp copy-local DEL as reference loss.

The source spans 5159 bp, whereas measured added traversal is 4782 bp: **4782+6116=10898**. `5159−373+6116=10902` differs by 4 bp because SV components do not inventory all small differences; they cannot replace measured query length. Parent GT is `0/1;FT=NO_REFERENCE_SUPPORT`; components have `1/.;FT=NONREFERENCE_COMPONENT`.

### E4: an inverted copy can remain native DUP

The chr3 row has `POS=432175;END=432221;SVLEN=46;DUP_TYPE=piDUP_RF`, with target cut 432175. It enters broad CSV while remaining `SVTYPE=DUP`; no independent INV is invented. Inclusion in a ≥50-bp study requires separate size filtering.

Original INS basis `SV.INS.000415` retains POS 432164 and its DNA. DUP confirmation uses an 11-bp equivalent anchor shift, recorded as `INS_ANCHOR_SHIFT`. This is checked allele normalization, not arbitrary movement or universal ±1 conversion.

### E5: zero net length still describes replacement

Record `SV.DELINS.000004` on chr1:

~~~text
POS=139844627;END=139844753
SVTYPE=DELINS;INS_LEN=126;DEL_LEN=126;SVLEN=0
GT:FT = 0/1:NO_REFERENCE_SUPPORT
~~~

Another 126 bp replaces the 126-bp reference sequence; filtering only `abs(SVLEN)` loses the change. DELINS is a main record, need not have separate INS/DEL components, and is outside the INS/DEL-only indels view.

## Inspect a parent

```bash
python examples/csv/inspect_csv.py --vcf examples/csv/data/calls.vcf \
  --event EVENT.47c90f8bd1c8324ff795918f
```

Use `--details` for the associated edits and alignment context when the event JSONL is available. The historical sample includes the full junction projection. On current outputs the script reads the default rearrangement VCF first. [Visualization and export](VISUALIZATION.md) · [Field and coordinate conventions](ANNOTATION_FIELDS.md)
