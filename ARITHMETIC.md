# Arithmetic assumptions and cross-checks

The theorem uses bounds on a continuum. A file hash establishes which input was used. Exact arithmetic on recorded endpoints checks consequences of those endpoints. The inference from an integral to an enclosure depends on the numerical analysis of the corresponding engine.

## Checks implemented separately from the original drivers

Run `python -Bu replay.py cover`. The two drivers are [cover.py](checks/intervals/cover.py) and [reserves.py](checks/intervals/reserves.py). They include the following tests.

- The source selector and the public table agree on 15 endpoints and 14 interior points. The profiles contain 36, 29 and 1 rows. The comparison uses the final arrays, including the two appended rows of the first profile.
- For `0.519 ≤ p ≤ 0.520`, the exterior area denominator is `1500 × 224 = 336000`. The integrated-side allowance is `10^10 × 0.25 × 0.00028 = 700000` integer units. The smallest recorded surplus after that deduction is 501591 units. The 33 and 32 interior boxes cover both state strips up to `Z = 0.8661`. The minima of the two integer tests are (19840, 21219) and (6342, 64289). The two polar minima are 28853 and 23862.
- On the same interval, squaring positive endpoints verifies the `0.01898` scale floor and `1.065` ratio ceiling. Given the complex-disk bounds in the technical note, the argument for the degree-23 exact quadrature uses `ρ = 0.007/(2 × 0.025) = 0.14`. Exact rational arithmetic gives `8 × 10^10 ρ^24/(1−ρ) < 4 × 10^−9`. This calculation assumes the stated bounds on that disk.
- For `0.522 < p ≤ 0.5225`, the 234 rectangles cover the first 0.75 of the height domain in all 100 elementary state strips. The high part requires the separate cap checks. For `0.5225 < p < 0.523`, all 5,748 panels cover their ten strips. For the 2,290 pairs of mass thresholds, the minimum of the recorded decimal differences is 0.000044644899036724. Each difference remains above 0.00004464 after conversion of both operands to binary64. The minimum over all rows is the relevant value here. The archived statistic for the added strips alone is larger.

## Integer range calculation for the extension

The range test applies to the exact source digest of `aud816/m/exacto.cpp`. Its input contract includes valid buffers, fewer than 90,000 entries per side, levels of magnitude below `240 M`, moment numerators below `B = 100 U` in magnitude and nonnegative radii below `E = 5000`. Here `U = 10^10`, `M = 2^20` and `n = 89999` bounds a side length. The zeroth moment also represents an area with positive lower bound at most U. The truncation routine receives the checked payments, 65 abscissae and nonnegative weights per row with total weight at most U.

The two histogram weights add to M. The sum of absolute contributions per component is at most `n M B`. All row multipliers are at most 12. The second interpolation introduces another factor M, followed by division by `12 M²`. A resulting center has magnitude at most `n B` and the radius is at most `n E + 2` including rounding. With 28 nonconstant terms a bound on the magnitude plus error of a dot product is

```text
28 [ n B² + n B E + (n E + 2)(B + E) ].
```

The program also accounts for ceiling division, reserve subtraction, index arithmetic and the truncated sums. The largest of the bounds tested fits in 101 magnitude bits for signed 128-bit operations and 53 for the corresponding 64-bit quantities. This test assumes the input contract, including conversions to integer arrays. Its scope is this payment kernel.

## Assumptions that still require mathematical review

| Range of p | What the numerical procedure relies on |
|---|---|
| 0.500–0.519 | Geometric and sign estimates, the cap correction, enclosures of arc integrals and equatorial payment inequalities. Include the corrected sign checks alongside historical computations. |
| 0.519–0.522 | Quadrature remainder and interpolation estimates, geometry of the clipped cells, binary64 and the specified four-unit allowance in the last place for elementary functions where required. |
| 0.522–0.523 | Truncation of the convolution, the Abel transform, elementary functions, FFT and matrix summation error budgets. The later layer generator checks upward conversion relative to binary64. The field allowances include 2 × 10⁻⁸ and 3 × 10⁻⁸, with a separate 5 × 10⁻⁸ test for the designated positive rows. |
| 0.523–0.619 | Validity of the bounds in the direct, complementary and radial engines, treatment of singular cells, conversion and scaling, and the absence of overflow outside the specific kernel checked above. |
| 0.619–1 | Interval and derivative enclosures for the two trees, interpolation and quadrature near the product state, and the written continuation argument for the sector estimate. |

The detailed numerical notes accompany the programs. Use `python -Bu replay.py --extract expanded` in a directory with no existing `expanded` entry. Start with `aud816/Empalme.md`, `aud816/polo/Polo.md`, `r807/r791/r790/r789/Prueba789.md` §6, `r807/r791/r790/Prueba790.md` §2, `r807/r791/Prueba791.md` §8, `r807/Prueba792.md` §8.3, `r807/Prueba793.md` §9 and `aud816/radial/Continua.md`. The inventory guide also identifies the [central estimates](certificates/README.md). For the upper panels see `quadrature/estimates.md`. These technical records use the original Spanish notation. For domains and boundary ownership use the public table.

The mechanical tests do not audit every floating-point operation with directed rounding. In particular, repeating a computation with the original library stack cannot rule out a common error in the numerical method or its written justification.
