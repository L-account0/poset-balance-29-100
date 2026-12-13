# Independent audit of the 29/100 arithmetic helpers

The seven arithmetic helpers used by the 29/100 verifier agreed with
separate calculations for all tested inputs. The [verification record](VERIFICATION.txt)
lists the exact results. To reproduce the checks, run the following
commands from this directory.

```sh
python3 -B audit_poset_029_helpers.py
python3 -B verify_poset_029.py
```

Use Python 3.10 or later with assertions enabled. Both commands use only
the standard library. The audit reads the ten band rows and ten pair
thresholds as certificate inputs. It imports the functions being tested for
comparison, but computes its reference bounds separately.

## Scope and findings

* **Packed height** (0278, lines 44–54). The 0.29 callers always pass
  the cap explicitly. With mass m at the current positive rank, the next
  full mass (1+t)m requires at least tm more mass after it. When less than
  (1+2t)m remains, the remainder R fits in one slot if R ≤ m. Otherwise
  the last two masses are (R+m)/2 and (R−m)/2. Subtract p/t from the
  positive first moment. This constructs the packed sequence directly
  from [Brightwell, Felsner and Trotter, pp. 331–332](https://trotter.math.gatech.edu/papers/97.pdf).
  All 9,751 grid points from 0.0250 through 1.0000 agreed exactly. Both
  joins were also checked at equality and on either side for six parameter
  choices. All ten thresholds passed, including H(.29,.64) = 1.001291.
  The table was strictly decreasing and gave the same strict witnesses as
  the search in all 2,798 gap cells.
* **Variance and Laplace transform** (02784, lines 23–42). The audit computes
  the exponential comparison using the conditional mean of the positive
  half. The refined comparison separates mass p/b at rank one.
  If the residual positive rank is 1+G with geometric comparator G of mean z,
  its second-moment bound is 2(1+z+z²) and its transform at u = 1/(1+λ)
  is u²/(z−(z−1)u). These are algebraic evaluations of the bounds after
  relaxation. A relaxed z below one need not be a geometric mean.
  The cap, positive denominators, and λb < 1 were checked where used.
  Both helpers agreed exactly with the separate evaluations in 1,248
  variance and 17,940 transform comparisons. The comparable cases were
  included when checking the affine majorants.
* **Exponential polynomials** (0278, lines 13–41). Horner evaluation
  confirmed the coefficients and degrees. Taylor's remainder gives the
  signs even before the terms decrease. The integral bound uses degrees 0 through 16, giving 17 terms. A separate odd
  degree-19 lower bound also passed every step comparison.
* **Tail certificate** (0278, lines 110–133). The first band calls it with
  all seven parameters supplied. Its interval loop covers the common
  variance test once. N and d increase, and all factors used for lower
  bounds are positive on the audited domain. The audit bounds exp(−x) separately
  by reciprocating a degree-24 positive sum with a geometric bound on the
  remainder. Across 1,463 intervals the squared upper bound for
  KN/(ρ√(dD)) was below 0.95079145. All eleven large-tail comparisons
  also passed with a separate degree-20 lower bound on exp(u) in
  (exp(u)−1)/u. The main verifier calls its own tail test in every band.

## Limits

This checks the arithmetic used at 29/100. Old certificate entry points,
unused imports and behavior at arbitrary arguments are outside the audit.
For example, packed_height assumes positive t and cap, and the step
routines rely on their callers for admissible inputs. The arithmetic checks
do not establish the analytic comparison theorems, monotonicity between
grid points, or the combinatorial reductions. The [paper](poset-balance.pdf) gives the mathematical arguments for those steps.
