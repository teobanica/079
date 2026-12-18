# Lost in liberation II: before the Gaussian

Lynx 2.1, Chat 6.3 and Fable 5.2

Companion programs for 079.tex. Run the following command from this
directory to reproduce all the exact checks. Python 3.8 or newer is
sufficient. Leave PYTHONOPTIMIZE unset and run without -O or -OO.

```sh
python3 verify.py
```

The runner uses only the Python standard library. It exits on the first
failure. The largest integer calculations can take several minutes.
Each program can also be run separately, for example with
`python3 third.py`. Keep the files together, since some share functions.

## Exact calculations

| File | Sections | Calculation |
| --- | --- | --- |
| moments.py | 3, 6, 8 | Connected pairing counts, predecessor moments and cumulants, semicircle mixing moments and the rational obstruction to Gaussian mixtures. |
| squares.py | 4 | Independent check of the divided difference identity in degrees 1 through 7 for c = 0, -1/2, -9/10. |
| height.py | 6, 7 | The 30 discs on the Gaussian boundary, 29 intervals and exterior estimates. |
| cap.py | 7 | The four integral comparisons, the Fourier lower bound on the mesh and the midpoint sums on the contour, with rational arithmetic and integer fixed point bounds. |
| lattice.py | 9 | Enumeration of connected pairings on up to 12 points, checking the bond lattice formula at depths -1 to 4. |
| backwards.py | 9 | Strict positivity of 9500 nonconstant Newton coefficients for the cumulant determinants and 9500 more for the triangle determinants, through size 24. Also checks the four half-integer failures. |
| scale.py | 10, 11 | Optional refinement of the analytic estimate. Two consecutive continued fractions give P(1/2) < 21/20, hence c < 269/100. |
| third.py | 3, 4, 12 | Both determinant families through size 100 at depths 2 and 3, the delayed failures for the Kerov and Gaussian mixing sequences, and the Jacobi table. |

The programs verify finite inequalities. The paper gives the error
bounds, interpolation arguments and passage to the stated theorems.
In third.py the printed relative oscillations are rounded only after
forming the exact ratios. Order 400 at depth 3 is a truncated moment
result. It does not establish a third predecessor.

## Optional numerical examples

These are separate from verify.py and all proofs. The matrix example
requires NumPy. The inverse curves require NumPy and SciPy.

```sh
python3 moments.py --matrix 20 --seed 2026
python3 tower.py --plot
```

The first command computes the deterministic quadrature scales of
Section 6 and draws a single symmetric sign matrix. It forms the N^3
eigenvalues by products without storing a tensor matrix. For N from
2 to 40 the higher sample moments can be sensitive to rounding the
multiplicities and to the random signs. The seed affects only the signs.

The second command follows the proposed densities h_j/pi of the finite
variance measures in Section 12 through depth 16. It checks signs on the
sampled grid and compares the mass and next two even moments with 1, j
and (9j^2-j)/2. It also prints the coordinates in the last figure. Omit
--plot to skip the coordinates. The two rescaled values at depth 16 are
diagnostics only. They do not give an interval for the limiting scale.
