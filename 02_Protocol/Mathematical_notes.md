# Mathematical notes for the two-arm design

## 1. The variance that a repeat can reduce

Let σ²ᵤ and σ²ₑ be independent-unit and reading-error variance, respectively. A unit mean is a constant plus one unit effect and the average of m errors. Its variance is v = σ²ᵤ + σ²ₑ/m. The estimated difference of the two group means has variance 2v/n, where n is the number of independent units per arm. If S = σ²ᵤ + σ²ₑ and ρ = σ²ᵤ/S, then v = S[ρ + (1 − ρ)/m]. The inflation factor relative to the variance computed under independent readings is 1 + (m − 1)ρ. This is a variance ratio under known components. The actual naive test also estimates a variance and uses the wrong degrees of freedom.

Under the budget 2n(c + sm) ≤ B, relax n and m to positive real numbers. Minimizing 2v/n then minimizes

    (c + sm)(σ²ᵤ + σ²ₑ/m)
      = cσ²ᵤ + sσ²ₑ + smσ²ᵤ + cσ²ₑ/m.

The derivative in m is sσ²ᵤ − cσ²ₑ/m² and the second derivative is 2cσ²ₑ/m³ > 0. Thus m* = sqrt[(c/s)(1 − ρ)/ρ], the same form as [Candel and van Breukelen, Eq. 24](https://doi.org/10.1016/j.ajcnut.2023.02.013). This result ignores rounding and t critical values. Use it as a guide and enumerate the actual purchases. At fixed n and ρ below 1, v decreases with m. For a given m the largest affordable n maximizes power.

## 2. Exact power and the full interval

Write ν = 2n − 2, t* = t(0.975, ν), λ = δ sqrt[n/(2v)]. For a noncentral t variable T with ν degrees of freedom and noncentrality λ, the test rejects when T < −t* or T > t*. Use both probabilities, even when δ is positive. This is the strict two-sided convention in [R's power.t.test](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/power.t.test.html).

P(m,ρ) is the rejection probability at the specified positive δ. P*(ρ) = max over all feasible m of P(m,ρ). Regret R(m,ρ) = P*(ρ) − P(m,ρ) is a power difference. For example, 0.08 means eight percentage points. It differs from relative efficiency and from the target of protecting the smallest absolute power. The oracle P* is calculated separately at each value of ρ.

For fixed S and m ≥ 1, power is nonincreasing in ρ. To see this, condition on the independent chi-squared denominator of T. The probability that a normal variable with mean λ ≥ 0 lies outside a symmetric interval increases with λ. Raising ρ increases or preserves v and reduces or preserves λ. P* is the maximum of nonincreasing curves and therefore nonincreasing. On any interval [a,b],

    R(m,ρ) ≤ P*(a) − P(m,b).

The largest observed grid regret supplies a lower bound on the continuous maximum. The largest interval bound supplies an upper bound. If the upper bound for the best candidate lies below all competing lower bounds, its choice holds across the interval. Its worst regret itself can still be interval-valued. Worst absolute power always occurs at the upper ICC limit in this model.

## 3. Gaussian experiments and the naive test

Let d = 2n − 2 and h = 2n(m − 1). Define A as the sum of squared unit-mean deviations from their arm mean. W is the sum of squared reading deviations from their unit mean. In a balanced Gaussian experiment,

    D ~ Normal(δ, 2v/n),     A/v ~ chi-square(d),     W/σ²ₑ ~ chi-square(h).

They are independent by orthogonal projections. The unit-mean standard error is sqrt[2(A/d)/n]. The naive reading-level standard error is sqrt[2(mA + W)/{nm(d+h)}]. Under the null, write X = A/v, Y = W/σ²ₑ and q = σ²ₑ/(mv). The sum X+Y and fraction R = X/(X+Y) are independent. R has a Beta(d/2,h/2) distribution. The naive t statistic has the distribution

    t(d+h) / sqrt[q + (1 − q) R],

with the t variable independent of R. The numerical check integrates its conditional two-sided tail probability over the beta distribution. When m = 1 the tests coincide and no beta integral is needed.

## 4. Constrained REML under exact balance

After projecting out the two arm means, d independent coordinates have variance a = mσ²ᵤ + σ²ₑ and h have variance b = σ²ₑ. Up to constants, twice the negative restricted log likelihood is

    d log(a) + mA/a + h log(b) + W/b,     a ≥ b > 0.

When mA/d ≥ W/h, the unconstrained estimates satisfy the inequality. The fitted unit-mean variance is then a/m = A/d. Otherwise the optimum is on a = b, with a = b = (mA + W)/(d+h). The fitted random-intercept variance is zero there. In both cases the fitted contrast is D. Using the same d degrees of freedom, the boundary estimate can only widen the unit-mean interval. A software package may apply another degrees-of-freedom rule. This study specifies the reference itself.

For m > 1 the boundary probability is Pr[F(d,h) ≤ σ²ₑ/(mv)]. No boundary indicator is defined when m = 1 because the two components are then unidentifiable.

## 5. A historical ICC estimate

An independent reference sample contains J units from one population with k = 3 readings each. If F₀ follows F(J − 1, J(k − 1)), the ratio of between-unit to within-unit mean squares is

    H = F₀ [1 + (k − 1)ρ] / (1 − ρ).

The one-way ICC estimate is (H − 1)/(H + k − 1), as in [Shrout and Fleiss, p. 423](https://doi.org/10.1037/0033-2909.86.2.420). Its distribution function at a cutoff x follows from H ≤ [1 + (k − 1)x]/(1 − x). Evaluate at the midpoints between planning grid entries to find each choice probability, assigning both tails to their endpoint bins. Weight each selected design's exact power at the true ρ by its probability. This is expected power over hypothetical independent historical studies. The negative-estimate frequency is reported before clipping. A historical reference sample has no cost in the current budget in this scenario.
