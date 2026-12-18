"""Bounds for the scale of the Cauchy limit in Section 11.

Run with Python 3.8+ and assertions enabled, in the directory containing
backwards.py. All arithmetic is exact.

Let tau be the symmetric law with even moments m_{2n-2} = d_n and let
P(r) = int r/(r^2+x^2) dtau(x). With the Jacobi coefficients alpha_n of tau,
  P(r)/r = 1/(s + alpha_1/(1 + alpha_2/(s + alpha_3/(1 + ...)))),  s = r^2,
and the value lies between any two consecutive truncations, since the
omitted tail is positive and the finite fraction is monotone in it.
Section 11 shows that c < r sqrt(x(x+2)^3) if x(x+1) = P(r)/r.
Here we get a slightly stronger upper bound than the one in the paper
by using r = 1/2. This calculation is optional.
"""
from fractions import Fraction as F
from math import comb, factorial
from backwards import determinants
from third import jacobi
if not __debug__:
    raise RuntimeError("Run without -O")

N = 66


def leading(count):
    """Leading coefficients d_1,...,d_count of the cumulant polynomials."""
    d = [None, F(1)]
    for n in range(2, count+1):
        total = sum((comb(2*n, 2*p)-2*n)*d[p]*d[n-p] for p in range(1, n))
        d.append(total/(2*(n-1)))
    return d


def truncation(alpha, s, n):
    """The fraction for P(r)/r cut after alpha_n."""
    val = F(0)
    for k in range(n, 0, -1):
        val = alpha[k-1]/((s if k % 2 == 0 else 1)+val)
    return 1/(s+val)


def main():
    d = leading(2*N+1)
    # Integer sequence with the same Jacobi coefficients.
    top = factorial(2*N)
    row = [int(top*x) for x in d[1:]]
    assert all(F(v, top) == x for v, x in zip(row, d[1:]))
    dets = list(determinants(row, N))
    assert all(a > 0 and b > 0 for a, b in dets)
    alpha = jacobi(dets)
    n = len(alpha)
    r = F(1, 2)
    lo, hi = sorted(r*truncation(alpha, r*r, m) for m in (n-1, n))
    assert 0 < lo < hi < F(21, 20)
    # x(x+1) < 21/10 and hence x < 31/30.
    x = F(31, 30)
    assert x*(x+1) > hi/r
    assert r*r*x*(x+2)**3 < F(269, 100)**2
    print("P(1/2) < 21/20 and hence c < 269/100, using", n, "Jacobi coefficients.")


if __name__ == "__main__":
    main()
