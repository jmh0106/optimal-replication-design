# How many readings per independent unit?

**A fixed-budget design study in R**<br>
Jeong Minho, Inha University · Advanced Biostatistics · Fall 2026

[Read the paper (PDF)](04_Manuscript/BTE3207_Replication.pdf) · [Reproduce Table 5](03_Analysis/main_result.R) · [Browse the figures](03_Analysis/figures/) · [Check the calculations](05_Review/README.md)

If one new experimental unit costs as much as ten readings, should a study buy more units or more readings per unit? The answer depends on how much two readings of the same unit resemble one another. I compared every affordable balanced design over an intraclass correlation (ICC) range of 0.10 to 0.90.

> **At KRW 6 million, take five readings on each of 20 independent units per group.** At KRW 12 million, the same decision rule chooses three readings on each of 46 units per group. These choices minimize the largest loss of statistical power under the study's cost and variance assumptions.

[![Power loss for three and five readings across ICC values. Five has the smaller worst loss at KRW 6 million. Three has the smaller worst loss at KRW 12 million.](03_Analysis/figures/Fig4_regret.png)](03_Analysis/figures/Fig4_regret.png)

*Figure 4. For any given ICC, zero loss means the design matches the best affordable choice for that ICC. The highest point on each curve gives the largest power loss for that design.*

## What changes when the budget doubles?

At each ICC, I calculated the exact power of a two-sided t test on independent unit means. The best design at that ICC sets the benchmark. The **minimax-regret** rule picks the design with the smallest worst-case shortfall from that benchmark.

| Budget | Units per group | Readings per unit | Total readings | Power at ICC 0.20 | Largest loss |
|---|---:|---:|---:|---:|---:|
| KRW 6 million | 20 | 5 | 200 | 63.20% | 6.35 pp |
| KRW 12 million | 46 | 3 | 276 | 87.41% | 5.58 pp |

Loss is measured in percentage points (pp). The second design costs KRW 11.96 million. [Table 5 data](03_Analysis/results/policy_comparison.csv) and [bounds between grid points](03_Analysis/results/refined_loss_bounds.csv) give the unrounded comparisons.

**Why five readings?** With KRW 6 million, increasing from five readings to six cuts the affordable group size from 20 to 18. At ICC 0.20, the gain from averaging one more reading does not offset the loss of two independent units per group. Power falls from 63.20% to 61.71%. [See the integer allocations](03_Analysis/results/all_integer_designs.csv).

**What if the goal is 80% power?** For a fixed ICC of 0.20 and a mean difference of one, the least expensive qualifying design costs KRW 8.84 million and uses 26 units per group with seven readings each. [Inspect the cost curve](03_Analysis/figures/Fig8_target.png) or [compare the candidates](03_Analysis/results/budget_for_80pct.csv).

## Why the unit of analysis matters

In [one simulated experiment](03_Analysis/results/example_readings.csv), the same 200 measurements yield two different conclusions at a 5% significance level.

| Analysis | Estimated difference | Standard error | Degrees of freedom | Two-sided p |
|---|---:|---:|---:|---:|
| Treat all readings as independent | 0.801 | 0.320 | 198 | 0.013 |
| Use the 40 independent unit means | 0.801 | 0.446 | 38 | 0.080 |

Repeated measurements share a unit effect. Ignoring that dependence understates uncertainty here. In the corresponding null model at ICC 0.20, the calculated false-positive rate rises from 5% to **14.51%**. The [two p-values](03_Analysis/results/example_tests.csv) describe a single example. The [error rates](03_Analysis/results/normal_experiments.csv) describe repeated experiments.

## Reproduce the results

From the repository root, run the following command with a standard R installation. It prints all 12 rows of Table 5 on the 0.001 ICC grid without writing files.

```sh
Rscript --vanilla 03_Analysis/main_result.R
```

The first minimax-regret row should give `readings_per_unit = 5`, `units_per_group = 20` and `maximum_loss_pp = 6.35`.

<details>
<summary><strong>Rebuild the numerical tables or the complete study</strong></summary>

The core run uses base R. It regenerates the synthetic observations, numerical tables and simulation results.

```sh
cd 03_Analysis
Rscript --vanilla run.R --core-only
```

For the complete analysis, install the four additional packages once in R.

```r
install.packages(c("lme4", "ggplot2", "gridExtra", "ragg"),
                 repos = "https://cloud.r-project.org")
```

Then run the following in `03_Analysis`. This also performs the direct mixed-model audit and regenerates all eight figures. The scripts replace their own output files.

```sh
Rscript --vanilla run.R
Rscript --vanilla ../05_Review/cross_check_tables.R
```

The full run used R 4.6.1. See the [analysis guide](03_Analysis/README.md), [package versions](03_Analysis/results/software.csv) and [independent checks](05_Review/README.md).

</details>

## Assumptions and scope

The experiment has two equal groups. One unit costs KRW 100,000 and each reading costs KRW 10,000. For `m` readings and ICC `ρ`, the variance of a unit mean is `5 × [ρ + (1 − ρ)/m]`. The planned effect is one outcome unit and the two-sided significance level is 0.05. The paper uses a Gaussian random-intercept model and examines heavier tails separately.

All observations are simulated. Costs are illustrative. A different budget, ICC range, effect size or objective can change the preferred design. The [cost and effect analysis](03_Analysis/results/cost_effect_sensitivity.csv) and [historical pilot analysis](03_Analysis/results/pilot_mismatch.csv) explore those choices.

| Continue reading | Where to look |
|---|---|
| How the search and power calculations work | [Study plan](02_Protocol/Research_plan.md) and [derivations](02_Protocol/Mathematical_notes.md) |
| Which output supports each table | [Analysis and file index](03_Analysis/README.md) |
| How the calculations were checked independently | [Verification scripts and output](05_Review/README.md) |
| Background and attribution | [References](01_Literature/references.csv) and [citation](CITATION.cff) |

## Generative AI Usage

본 연구의 주제 선정과 연구 방향 설정, 주요 분석 결과에 대한 검토 및 보고서 구성 방향은 제가 주도하였습니다. 연구 수행 과정에서 선행연구 조사, R 기반 Simulation 설계 및 구현, 통계적 해석과 영문 보고서 작성에 생성형 AI를 활용하였습니다.
