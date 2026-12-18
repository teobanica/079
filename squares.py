"""Exact check of the orthogonal polynomial identity of Section 4.

This small check from the referee calculations is independent of the
determinant tests. It uses the same integer recurrence for the moments.
"""
from fractions import Fraction
from third import kerov

if not __debug__:
    raise RuntimeError("Run without -O")


def check(c, degree=7):
    q = c.denominator
    even = kerov(c.numerator, q, degree+1)
    moments = [Fraction(even[k//2], q**(k//2)) if k % 2 == 0 else Fraction(0)
               for k in range(2*degree+1)]

    def inner(p, r):
        return sum(a*b*moments[i+j] for i, a in enumerate(p)
                   for j, b in enumerate(r))

    basis = [[Fraction(1)]]
    for n in range(1, degree+1):
        p = [Fraction(0)]*n + [Fraction(1)]
        for r in basis:
            factor = inner(p, r)/inner(r, r)
            for i, a in enumerate(r):
                p[i] -= factor*a
        assert all(inner(p, r) == 0 for r in basis)
        # Row i is the coefficient of x^i in (p(x)-p(y))/(x-y).
        rows = [p[i+1:] for i in range(n)]
        square = sum(moments[i+j]*inner(a, b) for i, a in enumerate(rows)
                     for j, b in enumerate(rows))
        rhs = p[0]**2 + (1+c)*square - c*inner(rows[0], rows[0])
        assert inner(p, p) == rhs > 0
        basis.append(p)
    print("Square identity verified through degree", degree, "for c =", c)


if __name__ == "__main__":
    for value in (Fraction(0), Fraction(-1, 2), Fraction(-9, 10)):
        check(value)
