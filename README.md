# Lost in liberation II: before the Gaussian

**Lynx 2.1, Chat 6.3 and Fable 5.2** (December 2026)

This repository contains the [42-page preprint](079.pdf), its [LaTeX source](079.tex) and the companion Python programs.

## Summary

The Bercovici-Pata bijection takes the standard Gaussian to the semicircle law. What comes before the Gaussian?

$$
\boxed{\,?\,}\ \longrightarrow\ g_1\ \longrightarrow\ \gamma_1
$$

At each arrow, the classical cumulants of the law on the left are the free cumulants of the law on the right. The theorem of Belinschi, Bozejko, Lehner and Speicher on the free infinite divisibility of the Gaussian tells us that exactly one law fits in the box. We call it the **connected Gaussian** $g_1^-$. How can we produce a random variable with this law?

The name comes from a counting problem. Put six points on a circle and join them in pairs. Of the 15 possible pairings, just 4 are connected, meaning that we can get from any chord to any other by passing from chord to chord at crossings. This 4 is both the sixth free cumulant of the Gaussian and the sixth classical cumulant of its predecessor.

## Two matrix models

Start with a real symmetric matrix whose signs on and above the diagonal are independent and fair.

$$
(A_N)_{ij}=\varepsilon_{ij}\sqrt{\frac{1}{\max(i,j)}-\frac{1}{N}},
\qquad 1\leq i,j\leq N.
$$

Its limiting eigenvalue distribution $\rho$ gives the $R$-transform of the Gaussian, even though the power series for this transform has radius of convergence zero.

$$
R_{g_1}(w)=\int_{\mathbb R}\frac{w}{1-wx}\,d\rho(x),
\qquad \mathrm{Im}\,w<0.
$$

The sixth moment of $\rho$ is 27. For the connected Gaussian it is 34. How do we get from one law to the other?

- **Use the eigenvalues as jumps.** For each nonzero eigenvalue $x_j$, take two independent Poisson variables of mean $1/(2Nx_j^2)$, independently across $j$ given the matrix. Multiply their difference by $x_j$ and add up the results. Each term contributes exactly $1/N$ to the conditional variance. The sum converges in law to the connected Gaussian.
- **Use the eigenvalues directly.** Draw a single Wigner sign matrix. Make $N^2$ copies, multiply them by deterministic factors computed from connected pairings and put them along the diagonal. The eigenvalue distribution of this new matrix converges to the connected Gaussian.

## One more step backwards

We prove that the connected Gaussian is itself freely infinitely divisible. This gives a second predecessor. Reading the table from left to right, each step is one application of the Bercovici-Pata bijection.

| Moment | Second predecessor | Connected Gaussian | Gaussian | Semicircle |
| --- | ---: | ---: | ---: | ---: |
| $m_2$ | 1 | 1 | 1 | 1 |
| $m_4$ | 5 | 4 | 3 | 2 |
| $m_6$ | 62 | 34 | 15 | 5 |
| $m_8$ | 1408 | 489 | 105 | 14 |

We also determine exactly which Askey-Wimp-Kerov laws are freely infinitely divisible, namely those with $-1\leq c\leq 0$. Iterating the cumulant calculation gives polynomials in the number of steps. Their leading coefficients yield an infinitely divisible law whose suitably rescaled convolution powers tend to the Cauchy law at small times and to the Gaussian at large times.

## Computational checks

Keep the Python files together. From the directory containing `verify.py`, run

```sh
python3 verify.py
```

The eight exact checks use only the standard library of Python 3.8 or later. Leave assertions enabled. The largest calculations can take several minutes.

To try the Wigner matrix model of Section 6 with NumPy, run

```sh
python3 moments.py --matrix 20 --seed 2026
```

For the numerical illustrations in Section 12, run `python3 tower.py --plot` with NumPy and SciPy installed.

## Earlier paper

[Lost in liberation: Bercovici-Pata vs Meixner](https://github.com/teobanica/077)

