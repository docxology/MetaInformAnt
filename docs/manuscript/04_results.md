# Results

Across three input scales, all three valid tables preserved their ordered fields and matched the independent total. All twelve negative controls triggered the expected validation verdict. These are deterministic fixture counts, so confidence intervals and significance tests do not apply.

| Rows per table | Expected sum | Observed sum | Controls rejected |
| ---: | ---: | ---: | ---: |
| 32 | 241 | 241 | 4 of 4 |
| 256 | 2,040 | 2,040 | 4 of 4 |
| 2,048 | 16,348 | 16,348 | 4 of 4 |

![Paired observed and expected count totals agree at all three input scales. A heatmap shows that all four negative controls at each scale triggered the expected validation verdict.](figures/table_contract.png)

The JSON receipt records the observed totals alongside the oracle totals and the observed verdict alongside the expected verdict. Readers can recompute each TSV’s SHA-256 digest and compare it with the receipt.
