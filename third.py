"""The third predecessor at high order, and two late failures.

Run with Python 3.8+ and assertions enabled, in the directory containing
moments.py and backwards.py. All tests use exact integers. The floating
point numbers printed at the end are quotients of exact determinants.

With H_m^e = (X_{a+b+e})_{a,b<m} for e = 0,1, the program verifies:

1. For the formal cumulants at depths 2 and 3, X_i = K_{i+1}(j), and for
   the triangle sequences X_i = (i+1)(2i+1)K_{i+1}(j), all determinants
   are positive for m <= 100. This involves cumulants through order 400.
2. For the Askey-Wimp-Kerov laws, X_i = kappa_{2i+2}(mu_c)/(1+c): the
   first determinant which is not positive is at m = 42, e = 1 for c = 1,
   at m = 49, e = 1 for c = 9/10, and there is none for m <= 100 when
   c = 1/2.
3. For the Gaussian mixture sequence X_i = m_{2i}(g_1^-)/(2i-1)!! of
   Section 3, all determinants are positive for m <= 59 and the
   determinant with m = 60, e = 0 is negative.
"""
from fractions import Fraction
from math import factorial
from moments import moments, free
from backwards import determinants, triangle
if not __debug__:
    raise RuntimeError("Run without -O")

M = 100


def kerov(p, q, N):
    """Integers l_i q^i, where l_i = kappa_{2i+2}(mu_c)/(1+c), c = p/q."""
    v = [1]
    for i in range(1, N):
        conv = sum(v[j]*v[i-1-j] for j in range(i))
        v.append((p+q)*i*conv - p*(2*i-1)*v[i-1])
    return v


def first_failure(row, size):
    """First (m, e) with a determinant which is not positive, or None."""
    for m, pair in enumerate(determinants(row, size), 1):
        for e, val in enumerate(pair):
            if val <= 0:
                assert val < 0, "First failed determinant must be strictly negative"
                return m, e
    return None


def jacobi(dets):
    """Jacobi coefficients from the determinants of both shifts."""
    d = [[1]+[p[e] for p in dets] for e in range(2)]
    out = []
    for n in range(1, 2*len(dets)-1):
        k = (n+1)//2
        if n % 2:
            out.append(Fraction(d[0][k-1]*d[1][k], d[0][k]*d[1][k-1]))
        else:
            out.append(Fraction(d[0][k+1]*d[1][k-1], d[0][k]*d[1][k]))
    return out


def oscillation(alpha, places):
    """Relative distance of alpha_n to the mean of its two neighbors."""
    out = []
    for n in places:
        a, b, c = alpha[n-2], alpha[n-1], alpha[n]
        out.append(float(abs(b-(a+c)/2)/b))
    return out


def main():
    places = [20, 50, 100, 150, 196]
    table = []
    k = [0, 1]+[0]*(2*M-1)
    k = free(moments(k))
    first = moments(k)
    for depth in (2, 3):
        k = free(moments(k))
        for name, row in (("cumulants", k[1:]), ("triangles", triangle(k[1:]))):
            dets = list(determinants(row, M))
            assert all(a > 0 and b > 0 for a, b in dets)
            table.append(("depth %d, %s" % (depth, name),
                          oscillation(jacobi(dets), places)))
        print("Depth", depth, "passes for all sizes up to", M,
              "for the cumulants and for the triangle sequence.", flush=True)
    for p, q, expected in ((1, 1, (42, 1)), (9, 10, (49, 1)), (1, 2, None)):
        row = kerov(p, q, 2*M)
        if expected is None:
            dets = list(determinants(row, M))
            assert all(a > 0 and b > 0 for a, b in dets)
        else:
            assert first_failure(row, expected[0]) == expected
        print("Kerov law with c = %d/%d: first failure" % (p, q), expected,
              flush=True)
        if expected is None:
            table.append(("Kerov law, c = 1/2", oscillation(jacobi(dets), places)))
    top = factorial(4*M)//(2**(2*M)*factorial(2*M))
    row = [first[n]*top//(factorial(2*n)//(2**n*factorial(n)))
           for n in range(2*M)]
    assert all(row[n]*(factorial(2*n)//(2**n*factorial(n))) == first[n]*top
               for n in range(2*M))
    assert first_failure(row[:120], 60) == (60, 0)
    print("Gaussian mixture sequence at depth 1: first failure (60, 0)")
    print("Relative oscillation of the Jacobi coefficients at n =", *places)
    for name, values in table:
        print("  %-22s" % name, " ".join("%.5f" % v for v in values))


if __name__ == "__main__":
    main()
