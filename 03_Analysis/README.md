# Reproducing the allocation study in R

## Three ways to run it

Open [BTE3207.Rproj](BTE3207.Rproj) in RStudio, or use this directory as the working directory in the R console of your choice. All calculations are local. No input dataset, account, API key or network connection is required once the optional packages are installed.

**Main answer.** Run `source("main_result.R")`. The script uses the standard R installation and prints the 12 rows in Table 5, with six decision rules for each budget. It calculates exact two-sided power on the 0.001 ICC grid. The full analysis bounds maximum loss between grid points for every design reported in Table 5.

**Full study.** Run these lines in the R console. Skip installation if the packages are already present.

```r
install.packages(c("lme4", "ggplot2", "gridExtra", "ragg"))
source("run.R")
```

**Core numerical analysis.** The following terminal command regenerates the primary tables, simulation results, example data and pilot analyses using the standard R installation.

```sh
Rscript --vanilla run.R --core-only
```

The full terminal command is `Rscript --vanilla run.R`. From a different folder, supply a relative or absolute path to the script. A full run writes 25 CSV files, one session description and eight PNGs. The core option creates 22 CSV files. It leaves any pre-existing graphics, direct mixed-model checks, package versions and session description untouched. To see only newly generated files, run a copy containing `run.R` and the `R` folder in a fresh directory.

The reported full run used R 4.6.1, lme4 2.1-0, ggplot2 4.0.3, gridExtra 2.3.1 and ragg 1.5.2. The versions are recorded by R in [software.csv](results/software.csv) and [sessionInfo.txt](results/sessionInfo.txt). Fonts and the last decimal places of fitted variances may vary by platform.

### Independent pilot check

The simulated historical pilot is independent of the current two-group study. In Section 3.6, a separate check generates three raw readings on each of ten units in 100,000 pilots at ICC 0.20. The rule selects a design from each pilot and averages its conditional power. Run the following line from `03_Analysis` in the R console. It uses base R and seed 320708, and prints its comparison without writing files.

```r
source("../05_Review/raw_pilot_check.R")
```

The simulated mean is 61.267% (Monte Carlo standard error 0.007 percentage points). The analytical expectation is 61.268%.

## What the data mean

The independent unit is the object assigned to group 0 or 1. A repeat adds another reading of that same object. Each row of [example_readings.csv](results/example_readings.csv) contains a unit identifier, group, within-unit reading number and continuous outcome in arbitrary units. There are 200 rows from 40 independent units. The primary test uses the 40 rows in [example_means.csv](results/example_means.csv). No person, specimen or identifying record is represented.

The synthetic model has marginal variance 5. The unit variance is 5ρ and the independent reading-error variance is 5(1 − ρ), where ρ is the intraclass correlation (ICC). The primary two-sided test uses a 5% significance level. The null difference is zero. The power calculation uses a difference of one.

### Units and conventions

| Field | Meaning |
|---|---|
| `n`, `m` | Independent units **per group** and readings **per unit**. Total rows equal 2nm. |
| `J`, `k` | Historical independent units and readings per historical unit. A historical study has one population. |
| `budget`, `cost`, `left`, `unit_cost`, `reading_cost` | Amounts in multiples of KRW 10,000 in the full analysis. Multiply by 10,000 to convert to KRW. The standalone `main_result.R` uses KRW directly. |
| `rho`, `assumed`, `actual` | Correlations between two readings on the same unit. |
| `delta` | Mean in group 1 minus mean in group 0, in raw outcome units. |
| `at_020`, `size`, `rejection_at_delta1` | Exact power at ICC 0.20, simulated null rejection rate and simulated rejection rate at a difference of one, respectively. |
| `loss` and related columns | Probability differences. Multiply by 100 for percentage points. A loss of 0.0635 equals 6.35 points. |
| `min_relative_efficiency` | Lowest ratio of the best attainable contrast variance to the design’s contrast variance across the 0.001 ICC grid. Values in the CSV are fractions. The standalone script and Table 5 express them as percentages. |
| `mcse` and related columns | Estimated Monte Carlo standard errors on the probability scale. Paired differences use the same simulated experiments. |
| `oracle` | A benchmark that chooses the best feasible design separately for each true ICC. |
| Empty cells | Inapplicable comparisons, such as the random-intercept boundary for a single reading or an exact unit-mean power in the naive-test row. |

## From code to manuscript

The full analysis runs the following files in order in a temporary R environment. It creates the output directories if necessary.

| Module | Calculation |
|---|---|
| [00_model.R](R/00_model.R) | Prices, grids, seeds, exact power, integer designs and upper bounds on worst loss |
| [01_allocation.R](R/01_allocation.R) | Allocation rules, exploratory relative efficiency, ICC intervals, nearby budget thresholds, cost scenarios and target budget |
| [02_pilots.R](R/02_pilots.R) | Pilot selection probabilities and independent simulation from the mean squares |
| [02b_drift.R](R/02b_drift.R) | Exploratory comparison of historical and current ICCs in Sections 2.6 and 3.9 |
| [03_sampling.R](R/03_sampling.R) | Gaussian simulation, null integration, constrained REML and heavier-tailed checks |
| [04_validation.R](R/04_validation.R) | Example readings, ordinary t tests, Monte Carlo tolerances and direct model fits |
| [05_figures.R](R/05_figures.R) | Eight figure files generated from the CSV tables |

### Output index

All listed data files live in `results/`. Figures appear in [figures/](figures/) in manuscript order.

| Manuscript or check | Files and row definitions |
|---|---|
| Figure 1 and Table 3 | `example_readings.csv` has one row per reading, `example_means.csv` one per unit and `example_tests.csv` one per analysis. The estimates, standard errors, degrees of freedom, t statistics, confidence bounds and p-values use the same data. |
| Figure 2 and Table 4 | `all_integer_designs.csv` has one row per budget and feasible reading count at its largest affordable group size. `oracle_curves.csv` has one row per budget and fine-grid ICC. |
| Figure 3 | `normal_experiments.csv` has 342 rows, one per allocation, ICC and method. There are 117 settings for raw readings and unit means, and 108 for REML. `published_example_check.csv` gives the null rejection probability for Eisner’s example. |
| Figure 4 and Table 5 | `policy_comparison.csv` has one row per budget and rule, including the rounded continuous optimum, midpoint ICC and exploratory maximin relative efficiency (RE). `continuous_bounds.csv` has one certificate per main budget. `refined_loss_bounds.csv` gives tighter bounds for selected reading counts and ICC intervals. |
| Figure 5 | `icc_misspecification.csv` contains 6,561 pairs of assumed and true ICCs. `icc_intervals.csv` compares narrow and broad planning intervals at both budgets. |
| Figure 6 and Table 6 | `historical_pilots.csv` has 486 combinations of pilot size, budget and true ICC. `historical_summary.csv` summarizes the six size–budget pairs. `pilot_choice_probabilities.csv` reports the chance of each selected reading count. |
| Figure 7 | `cost_effect_sensitivity.csv` has 144 combinations of prices, effect and budget. `heavy_tail_check.csv` covers eight designs with scaled t components. |
| Sections 3.7 and 4.1 | `budget_sensitivity.csv` compares the nominal and minimax-regret allocations at KRW 5.99, 6, 6.08 and 12 million. Each row reports one budget and rule. `at_020` is power at the planning ICC. `loss_lower` and `loss_upper` bound the largest loss over ICCs of 0.10–0.90. `worst_rho` is the ICC of the largest observed loss. |
| Figure 8 and Table 7 | `budget_for_80pct.csv` gives the least group size meeting the target for each of 41 reading counts and the power after removing one unit per group. |
| Table 8 | `pilot_mismatch.csv` reports maximum expected loss for each budget, historical sample size and allowed ICC gap. The ICCs on each row identify a pair giving that maximum. |
| Quality checks | `sampling_checks.csv` gives maximum discrepancies by check. `lmer_audit.csv` contains 144 direct fits. `fit_checks.csv` summarizes convergence, boundaries and numerical discrepancies. |
| Reproducibility | `seeds.csv` records the five main random streams. `software.csv` and `sessionInfo.txt` describe the full run. The independent raw pilot check has its own seed, 320708. |

Tables 1 and 2 define inputs and decision rules. Table 9 is the manuscript’s file index. The independent checks and their expected results are described in [the verification guide](../05_Review/README.md).
