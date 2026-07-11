# Age-Conditional Asset Statistics: Findings

## Finding

The original discrepancy came from the manual `compute_moments` function, not
from the current VFI-Toolkit functions. The manual code calculated the
age-conditional variance but returned it under the name `std_assets_age`:

$$
\frac{1}{m_j}\sum_{i,k,\ell}
(a_i-\mu_{a,j})^2D_j(a_i,y_k,\theta_\ell).
$$

This expression is $\operatorname{Var}(A\mid j)$. The standard deviation is its
square root:

$$
\operatorname{Std}(A\mid j)
=\sqrt{\frac{1}{m_j}\sum_{i,k,\ell}
(a_i-\mu_{a,j})^2D_j(a_i,y_k,\theta_\ell)}.
$$

Before correcting the code, the manual result matched the toolkit's `Variance`
to approximately $6.7\times 10^{-16}$. Taking its square root matched the
toolkit's `StdDeviation` to approximately $4.4\times 10^{-16}$.

## Percentile check

The manual percentile calculation first marginalizes the distribution over
productivity and permanent type. It then constructs the conditional asset CDF
and uses the discrete left inverse

$$
Q_j(q)=\min\left\{a_i:F_{A\mid j}(a_i)\geq q\right\},
\qquad q\in\{0.25,0.50,0.75\}.
$$

This is the convention used by the toolkit's `StatsFromWeightedGrid` routine.
In the exploratory run, p25, p50, and p75 agreed exactly between
`LifeCycleProfiles_FHorz_Case1`, `LifeCycleProfiles_FHorz_Case1_PType`, and the
manual calculation.

## Recommendation

Keep the corrected manual calculation and the explicit p25, p50, and p75 tests
as regression checks. The current VFI-Toolkit implementations require no
changes. All VFI-Toolkit files were treated as read-only during this
investigation.
