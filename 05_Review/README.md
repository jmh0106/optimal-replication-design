# Independent checks of the allocation study

Run the following commands from the repository root. All three checks use standard R. The first two generate their own inputs. The last reads the tables supplied with the study.

```sh
Rscript --vanilla 05_Review/independent_check.R
Rscript --vanilla 05_Review/raw_pilot_check.R
cd 03_Analysis
Rscript --vanilla ../05_Review/cross_check_tables.R
```

| Script | Independent calculation | Reference result |
|---|---|---|
| [Allocation check](independent_check.R) | Enumerate affordable designs, evaluate two-sided power by quadrature and verify the search for the least expensive design reaching 80% power | Five readings at KRW 6 million, three at KRW 12 million. At ICC 0.20 the minimum cost for 80% power is KRW 8.84 million. |
| [Pilot check](raw_pilot_check.R) | Generate three raw measurements on each of ten units in 100,000 historical pilots. Estimate the ICC and select the current design. | Mean power of 61.267% compared with an analytical expectation of 61.268%. |
| [Table check](cross_check_tables.R) | Recalculate power with noncentral F tails, check the six rules at each budget and compare simulated rejection rates with their reference values | All 684 rejection rates meet the preset tolerances. |

[Reference console output](checks.txt) reports the numerical differences. Costs in the full analysis are in KRW 10,000. The stand-alone [Table 5 script](../03_Analysis/main_result.R) uses KRW directly.

For the full model audit and figure generation, see the [analysis guide](../03_Analysis/README.md). [Appendix B](../04_Manuscript/BTE3207_Replication.pdf) also gives a single `power.t.test` calculation for the nominal design.

## Verify a fresh checkout

From the repository root, run the following command before rebuilding outputs.

```sh
shasum -a 256 -c 05_Review/MANIFEST.sha256
```

The [manifest](MANIFEST.sha256) covers all tracked files except itself. A regenerated figure or session report can have different bytes on another system even when the numerical estimates agree.
