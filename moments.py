"""Reproduce the two predecessors and the deterministic Wigner scales.

All core calculations use Python integers or Fraction. Optional --matrix N
uses NumPy only for the final eigendecompositions and a Wigner sample.
"""
from argparse import ArgumentParser
from fractions import Fraction as F
from math import comb, factorial
from cap import connected

if not __debug__:
    raise RuntimeError("Run without -O")


def moments(k):
    # Index n records order 2n. Select the classical block containing 1.
    m = [1]
    for n in range(1, len(k)):
        m.append(sum(comb(2*n-1, 2*j-1)*k[j]*m[n-j] for j in range(1, n+1)))
    return m


def free(m):
    # Lagrange inversion with M(x) = sum m[n] x^n.
    # kappa_{2n} = [x^n] M(x)^(1-2n) / (1-2n).
    k = [0]
    for n in range(1, len(m)):
        r = 1 - 2*n
        c = [1]
        for j in range(1, n+1):
            top = sum(((r+1)*i-j)*m[i]*c[j-i] for i in range(1, j+1))
            assert top % j == 0
            c.append(top//j)
        assert c[n] % r == 0
        k.append(c[n]//r)
    return k


def check_gaussian_obstruction(a):
    d = [1, 1]
    for _ in range(21):
        d.append(2*(d[-1]-d[-2]))
    total = sum(F(12**n*a[n]*(d[n]-1), factorial(2*n)) for n in range(1, 23))
    assert total == F(357960863350326853129641457355724,
                      208015492364565547000667062109375)
    tail = sum(F(24*x**23, (24-x)*factorial(23)) for x in (9, 6))
    assert total > F(17, 10) and tail < F(11, 20)


def jacobi(b, size):
    # Monic orthogonal polynomials. Return main and squared off-diagonals
    # of multiplication by x in the orthonormal basis for the law of V.
    def against(p, degree):
        return sum(x*b[i+degree] for i,x in enumerate(p))
    alpha, beta = [], []
    prev, p, prevnorm = [], [F(1)], F(1)
    for n in range(size):
        # Lower powers vanish against p, which is monic of degree n.
        # Thus <p,p> = <p,x^n>. In <p,xp> only two terms survive.
        norm = against(p, n)
        assert norm > 0
        a = against(p, n+1)/norm + (p[-2] if n else 0)
        c = norm/prevnorm
        alpha.append(a)
        if n:
            beta.append(c)
        new = [F(0)] + p
        for i, x in enumerate(p):
            new[i] -= a*x
        for i, x in enumerate(prev):
            new[i] -= c*x
        prev, p, prevnorm = p, new, norm
    return alpha, beta


def demo(N, b, seed):
    import numpy as np
    alpha, beta = jacobi(b, N)
    off = np.sqrt(np.array(beta, dtype=float))
    J = np.diag(np.array(alpha, dtype=float)) + np.diag(off, 1) + np.diag(off, -1)
    nodes, vec = np.linalg.eigh(J)
    weights = vec[0, :]**2
    assert np.min(nodes) > 0
    for j in range(min(2*N, 7)):
        assert np.isclose(weights @ nodes**j, float(b[j]), rtol=1e-8)
    copies = np.floor(N*N*weights).astype(int)
    scales = np.repeat(np.sqrt(nodes), copies)
    scales = np.pad(scales, (0, N*N-len(scales)))
    rng = np.random.default_rng(seed)
    upper = np.triu(rng.choice([-1., 1.], size=(N, N)))
    W = (upper + np.triu(upper, 1).T)/np.sqrt(N)
    # Eigenvalues of D_N tensor W_N without building the dense tensor.
    sample = np.outer(scales, np.linalg.eigvalsh(W)).ravel()
    print("Nonzero scales and multiplicities for N =", N)
    for x, count in zip(np.sqrt(nodes), copies):
        if count:
            print("  %.10g  %d" % (x, count))
    print("Zero scales:", N*N-sum(copies))
    print("Number of eigenvalues:", len(sample))
    print("Sample even moments (orders 2 to 8, after rounding):")
    print(" ".join("%.8g" % np.mean(sample**k) for k in (2, 4, 6, 8)))


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--matrix", type=int, help="optional Wigner demo, N=2 to 40")
    parser.add_argument("--seed", type=int, default=2026)
    args = parser.parse_args()
    if args.matrix is not None and not 2 <= args.matrix <= 40:
        parser.error("Choose N from 2 to 40 for this small numerical demo.")
    N = max(22, 2*(args.matrix or 0)-1)
    a = connected(N)
    check_gaussian_obstruction(a)
    normal = [factorial(2*n)//(2**n*factorial(n)) for n in range(N+1)]
    assert free(normal) == a
    m = moments(a)
    k = free(m)
    mm = moments(k)
    cat = [comb(2*n,n)//(n+1) for n in range(N+1)]
    b = [F(x,y) for x,y in zip(m,cat)]
    assert m[:5] == [1,1,4,34,489]
    assert k[1:6] == [1,2,17,267,6256]
    assert mm[:5] == [1,1,5,62,1408]
    assert b[:5] == [1,1,2,F(34,5),F(489,14)]
    assert moments([0,1,-1,5,-56]) == cat[:5]
    print("Orders                    2 4 6 8 10 12")
    for label, row in [("First cumulants", a), ("First moments", m),
                       ("Second cumulants", k), ("Second moments", mm)]:
        print("%-25s" % label, *row[1:7])
    print("Moments of V from degree 0:", *(str(x) for x in b[:7]))
    print("Gaussian mixture obstruction verified.")
    if args.matrix is not None:
        demo(args.matrix, b, args.seed)


if __name__ == "__main__":
    main()
