"""Finite tests of arbitrary integer depths and fractional obstructions.

The Hankel determinants are tested for the formal cumulants K_n(j) and
for the sequence (i+1)(2i+1)K_{i+1}(j) of mixing moments for the
finite variance measure tau_j in the triangle model of Section 9.

Run in the directory containing moments.py, with Python 3.8+
and assertions enabled. All arithmetic is exact.
"""
from fractions import Fraction
from moments import moments, free
if not __debug__:
    raise RuntimeError("Run without -O")


def newton(values):
    """Newton coefficients at zero."""
    row = list(values)
    while row:
        yield row[0]
        row = [y-x for x,y in zip(row,row[1:])]


def at(coeffs, x):
    """Evaluate a polynomial in the binomial basis."""
    v = Fraction(coeffs[-1])
    for h in range(len(coeffs)-2, -1, -1):
        v = coeffs[h]+(x-h)*v/(h+1)
    return v


def exact(u, v):
    q, r = divmod(u, v)
    assert r == 0
    return q


def determinants(row, N, integer=True):
    """Yield the two leading Hankel determinants at each size.

    Condensation by Desnanot-Jacobi. 'row' contains the even
    cumulants starting at order 2, with no zeroth entry.
    """
    prev, now = [1]*(len(row)+1), row
    for m in range(1, N+1):
        yield now[0], now[1]
        if m < N:
            seq = [x*z-y*y for x,y,z in zip(now,now[1:],now[2:])]
            then = [exact(u,v) if integer else u/v for u,v in zip(seq,prev[2:])]
            prev, now = now, then


def triangle(row):
    """Mixing sequence e_i = (i+1)(2i+1)K_{i+1} for mixtures of triangles."""
    return [(i+1)*(2*i+1)*x for i,x in enumerate(row)]


def check(N):
    # Degree <= m*(m-1+shift) for each determinant, in both families:
    # family 0 is the cumulant sequence, family 1 its triangle sequence.
    cols = [[[[int(m == 1 and shift == 0)] for shift in range(2)]
             for m in range(1,N+1)] for family in range(2)]
    k = [0,1]+[0]*(2*N-1)
    sample = [k[1:]]
    for j in range(1, N*N+1):
        k = free(moments(k))
        if j < 2*N:
            sample.append(k[1:])
        for family, row in enumerate((k[1:], triangle(k[1:]))):
            for m, pair in enumerate(determinants(row,N), 1):
                for shift, val in enumerate(pair):
                    cols[family][m-1][shift].append(val)
    for family, name in enumerate(("cumulant", "triangle")):
        count = 0
        for m, pair in enumerate(cols[family], 1):
            for shift, vals in enumerate(pair):
                d = m*(m-1+shift)
                c = list(newton(vals[:d+1]))
                assert c[0] == int(m == 1 and shift == 0)
                assert all(u>0 for u in c[1:])
                count += d
        print("The", name, "families through size", N, "have", count,
              "strictly positive nonconstant Newton coefficients.")
    polynomials = [list(newton(col[:i+1])) for i,col in enumerate(zip(*sample))]
    for j,m in enumerate([4,7,12,17]):
        if m > N:
            continue
        x = Fraction(2*j+1, 2)
        row = [at(c,x) for c in polynomials[:2*m]]
        det = list(determinants(row,m,False))
        assert all(a>0 and b>0 for a,b in det[:-1])
        assert det[-1][0]<0
        print("Depth", x, "first failure at size", m, "for shift 0.")
        if j < 2:
            print("  determinant =", det[-1][0])


if __name__ == "__main__":
    check(24)
