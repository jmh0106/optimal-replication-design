# How many times should each independent unit be measured?

**BTE3207 Advanced Biostatistics · Topic 3 · Research plan, 16 December 2026**

## The decision

A researcher has KRW 6 million and wants to compare two group means. Obtaining one independent unit costs KRW 100,000 and each reading costs KRW 10,000. How many readings should the researcher buy per unit to limit the largest loss of power when the correlation between readings is uncertain?

The same model can represent different readings of one sample. A unit is the object independently assigned to a group. A second reading of that object does not add another independently assigned object. All inputs, including prices, are hypothetical. There are no observations from people, animals or laboratories.

## What earlier studies establish

[Eisner (2021)](https://doi.org/10.1085/jgp.202012826) demonstrated how a test that treats correlated measurements as independent can yield excessive false positives. [McNabb and Murayama (2021)](https://doi.org/10.1016/j.crneur.2021.100024) studied when an analysis of unit summaries can match multilevel modelling. [Candel and van Breukelen (2023), Eq. 24](https://doi.org/10.1016/j.ajcnut.2023.02.013) gave a continuous optimum for a related two-level cost problem. [Van Breukelen and Candel (2015)](https://doi.org/10.1177/0962280211421344) studied designs that protect efficiency when the intraclass correlation is unknown.

The course project connects these results in a finite, balanced example. It measures the price of choosing a feasible integer design before knowing the correlation. Loss is the difference in two-sided test power from the best affordable design at the true correlation. Protecting the lowest power and limiting the largest missed gain can lead to different purchases. The project also asks how much a small historical study can help. The aim is a reproducible comparison. No priority claim is made for the formulas or the decision criteria.

## Evidence status

The course question and a seven-design exploratory R simulation preceded this plan. Preliminary arithmetic and an independent statistical review also suggested candidate optima for the two main budgets. Those checks informed the scope. This is a documented plan for a computational study, not a preregistration or a blinded confirmation. The production scripts generate all reported estimates afresh. The historical studies below are hypothetical inputs to the simulation and are distinct from the earlier exploratory code.

## Model and estimand

There are two groups with n independent units each and m readings per unit. For unit j in group g and reading k, write

    Y_gjk = mu + delta * g + U_gj + E_gjk,  g in {0,1}.

The common mean mu is set to 0. Unit effects U and reading errors E are independent, mean-zero normal variables. The marginal variance S = 5 stays fixed as the intraclass correlation (ICC) rho varies. Unit variance is S times rho and error variance is S times (1 − rho). The same unit effect enters all m readings. A raw data row is one continuous reading in arbitrary outcome units. A simulation summary row identifies a design, ICC and analysis method.

The target is the true difference in group means delta. Test H0 that delta = 0 against H1 that delta differs from 0 at a two-sided 5% level. Under delta = 0 the rejection probability is the type I error rate. Under delta = 1 it is power for a one-unit difference, equivalent to 1 / sqrt(5) marginal standard deviations. The planning comparison is a decision problem and does not require a second test of the selected design.

## Primary analysis

1. Spend at most B = 600 units of KRW 10,000. Each unit costs c = 10 before the reading charge s = 1. Require two or more independent units per arm. For each positive integer m use n = floor[B / {2(c + sm)}]. Compare every feasible m including one. If exact numerical ties occur within 1e−12 in the objective, prefer fewer readings per unit.
2. Use an equal-variance two-sample t test of unit means. Compute its exact power from both tails of a noncentral t distribution with 2n − 2 degrees of freedom. The variance of a unit mean is S[rho + (1 − rho)/m]. Compare the best integer choice at rho = .20 with the continuous cost approximation.
3. Over rho from .10 to .90 compare a nominal choice at .20, the maximin-power rule and the minimax-regret rule. The latter minimizes the largest difference from the best power attainable at the actual rho. Report both the worst power and worst regret for each choice. An oracle can change m after learning rho and serves only as a benchmark.
4. For the primary budget and the comparison budget of 1,200, use a .001 ICC grid plus a bound on each interval using monotonicity of power. If competing designs cannot be separated by these bounds, refine the grid or report the ambiguity. Report whether optimizing the two criteria gives the same choice, without assuming a benefit over the nominal design.

## Additional analyses

- **Pilot information.** Assume an independent, already available, single-population pilot with 10, 30 or 100 units and three readings per unit. Estimate the one-way ICC by the ANOVA ratio of mean squares. Keep the raw estimates for diagnostics. For planning only, restrict estimates to .10–.90 and round to the nearest .01. Choose the exact power optimum at that estimate. Compute expected achieved power at each true ICC on the .01 grid by integrating the scaled F distribution over the rounding bins. Verify by independent simulation. Pilot costs are excluded. Compare expected loss with that of fixed designs at the same true ICC.
- **Budget and variance sensitivity.** Cross B in {300, 600, 1200, 3000}, c in {5, 10, 20}, s in {0.5, 1, 2} and positive raw differences in {0.2, 0.5, 0.8, 1}. Use the .01 ICC grid for these descriptive scenarios. Find the minimum balanced integer budget that gives 80% power at rho = .20 and delta = 1 at the main prices. For any fixed n, extra readings help. A shorter design with identical n may therefore be pruned in the wider sweep.
- **Confident but wrong.** Cross assumed and true ICC on the .01 grid to measure power lost by using the wrong point estimate. Keep S fixed throughout. Also evaluate a narrower range, .10–.30, to show dependence on the planning bounds.
- **Model check.** Repeat a subset with independent Student t errors with five degrees of freedom scaled to match the variance of both random components. This checks sensitivity of the unit-mean test under heavier tails. Do not claim exact t power for that distribution.

## Simulation protocol

Use [Morris, White and Crowther (2019)](https://doi.org/10.1002/sim.8086) to organize aims, data generation, estimands, methods and performance measures. At B = 600 simulate 50,000 experiments per combination of m in {1, 2, 3, 4, 5, 6, 7, 8, 10, 15, 20, 30, 40} and rho in {.10, .20, …, .90}. Shift a common contrast by one to pair null and alternative cases. The independent unit-mean and within-unit sums of squares allow exact draws under the Gaussian model.

- Compare the naive pooled t test on readings, the t test of unit means and a random-intercept restricted maximum likelihood (REML) diagnostic using a fixed 2n − 2 reference degrees of freedom. Record zero-variance boundary fits. Omit REML when there is only one reading. Excess naive rejections under an alternative do not establish valid power.
- Report Monte Carlo standard errors for rejection proportions. Compare simulated rates with exact power, null size and the probability of a zero variance estimate. A discrepancy exceeding five Monte Carlo standard errors plus one count warrants investigation.
- Independently generate raw rows. Refit selected cases with lme4 and compare contrasts, standard errors and variance estimates with the balanced REML formulas. Verify against ordinary pooled t tests on raw and averaged data.
- Use separate deterministic seeds for normal experiments, raw-data audits, the illustrative dataset, the simulated historical estimates, and the heavy-tail sensitivity check. Preserve these seeds in code and output. Report any deviations in the review log.

## Intended deliverables

The English paper will lead with the allocation decision and explain how the budget, the correlation range and dependence assumptions affect it. A runnable R project will generate the figures, example readings and analysis tables. A separate review will document independent calculations, corrections and what the simulation cannot establish.
