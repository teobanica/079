"""Optional floating point computation of the finite variance densities at many depths.

Needs NumPy and SciPy. This program is separate from the exact checks and
plays no role in the proofs. Runtime depends on the machine.

Write tau_j for the finite variance measure at depth j, with density
h_j(|x|)/pi, and psi_j for minus the logarithm of the Fourier transform of
the law at depth j. The program iterates the two steps of Section 12:

  psi_j(t) = (2/pi) int_0^oo (1 - cos tx) h_j(x)/x^2 dx,     psi_0 = t^2/2,
  h_{j+1}(x) = Re z,  where  H_j(z) = int_0^oo exp(zt - psi_j(t)) dt = i/x
  on the upper boundary curve of the domain of the inverse.

With m = H_j'/H_j and s = H_j''/H_j at z, the derivatives are
  x h_{j+1}'(x) = -Re(1/m),    x^2 h_{j+1}''(x) = Re((2m^2 - s)/m^3).
For each depth the program prints the range of x covered, the mass and
the next 2 even moments of tau_j, to be compared with 1, j and
(9j^2 - j)/2, and whether h_j was found decreasing and convex at all the
points computed. With --plot it also prints points of the first densities.

Numerical scheme: h_j is kept on a geometric grid of ratio 1.005 between
10^-11 and the point where it falls below 10^-7, and is taken piecewise
linear there. The integral for psi_j is then a sum of sine and cosine
integrals. The integral for H_j uses 8 Gauss points on panels of width
1/20 up to t = 40, then growing by 2 percent, up to 10^10. The curve is
followed by Newton's method, starting at x = 7.
"""
import sys
import numpy as np
from scipy.special import sici

EULER = 0.5772156649015329


def cin(u):
    """Integral of (1 - cos s)/s from 0 to u."""
    u = np.asarray(u, dtype=float)
    out = np.empty_like(u)
    small = u < 0.7
    v = u[small]**2
    # Cin(u) = sum_{k>=1} (-1)^(k+1) u^(2k) / (2k (2k)!).
    # At u <= 0.7 the first omitted term is less than 2e-23.
    h = np.ones_like(v)
    for k in range(8, 0, -1):
        h = 1 - v * (2*k) / ((2*k+2)**2 * (2*k+1)) * h
    out[small] = v*h/4
    out[~small] = EULER+np.log(u[~small])-sici(u[~small])[1]
    return out


class Density:
    """Piecewise linear h on a grid, constant below it and zero above."""

    def __init__(self, x, h):
        self.x, self.h = x, h
        self.beta = np.diff(h)/np.diff(x)
        self.alpha = h[:-1]-self.beta*x[:-1]

    def psi(self, t):
        out = np.zeros_like(t)
        for i in range(0, len(t), 64):
            tt = t[i:i+64, None]
            u = tt*self.x[None, :]
            # antiderivatives of (1 - cos tx)/x^2 and of (1 - cos tx)/x
            a = tt*(sici(u)[0]-2*np.sin(u/2)**2/u)
            b = cin(u)
            val = (self.alpha*np.diff(a, axis=1)+self.beta*np.diff(b, axis=1)).sum(axis=1)
            out[i:i+64] = 2/np.pi*(val+self.h[0]*a[:, 0])
        return out

    def moment(self, n):
        """Integral of x^(2n) h(|x|)/pi over the line."""
        x, p = self.x, 2*n
        a = np.diff(x**(p+1))/(p+1)
        b = np.diff(x**(p+2))/(p+2)
        total = (self.alpha*a+self.beta*b).sum()+self.h[0]*x[0]**(p+1)/(p+1)
        return 2*total/np.pi


def nodes(T):
    edges = list(np.arange(0, 40+1e-9, 0.05))
    width = 0.05
    while edges[-1] < T:
        width *= 1.02
        edges.append(edges[-1]+width)
    edges = np.array(edges)
    gx, gw = np.polynomial.legendre.leggauss(8)
    mid, half = (edges[1:]+edges[:-1])/2, (edges[1:]-edges[:-1])/2
    return ((mid[:, None]+half[:, None]*gx).ravel(), (half[:, None]*gw).ravel())


class Level:
    def __init__(self, t, w, psi):
        self.t, self.w, self.psi = t, w, psi

    def solve(self, x, z):
        """Newton's method for H(z) = i/x. Returns z, m, s or None."""
        for _ in range(60):
            e = self.w*np.exp(z*self.t-self.psi)
            H0, H1 = e.sum(), (self.t*e).sum()
            err = H0-1j/x
            if not np.isfinite(err) or not np.isfinite(H1) or H1 == 0:
                return None
            if abs(err) < 1e-11*abs(H0):
                return z, H1/H0, (self.t*self.t*e).sum()/H0
            z = z-err/H1
        return None

    def negligible_tail(self, y):
        v = y*self.t-self.psi
        return v[-1] < v.max()-40

    def curve(self, xs, start=7.0, floor=1e-7):
        """Rows x, h, x h', x^2 h'' along the curve, for decreasing x."""
        def row(x, z, m, s):
            return x, z.real, -(1/m).real, ((2*m*m-s)/m**3).real
        down = [x for x in xs if x <= start]
        up = [x for x in xs if x > start][::-1]
        rows, state, first = [], None, None
        for x in down:
            if state is None:
                guess = complex(1e-6, x+1/x)
            else:
                guess = state[1]-(x-state[0])/(state[0]*state[2])
            res = self.solve(x, guess)
            if res is None or res[0].real < floor or not self.negligible_tail(res[0].real):
                if rows:
                    break
                state = None
                continue
            state = (x,)+res[:2]
            first = first or state
            rows.append(row(x, *res))
        if first is None:
            raise ArithmeticError("No starting point for the inverse branch")
        head, state = [], first
        for x in up:
            res = self.solve(x, state[1]-(x-state[0])/(state[0]*state[2]))
            if res is None or res[0].real < floor:
                break
            state = (x,)+res[:2]
            head.append(row(x, *res))
        return np.array(head[::-1]+rows)


def main(depths=16, T=1e10, plot=False):
    t, w = nodes(T)
    xs = 45*1.005**(-np.arange(int(np.log(45/1e-11)/np.log(1.005))+1))
    psi = t*t/2
    print("depth   x from       to      mass   moment 2 (j)   moment 4 ((9j^2-j)/2)"
          "   decreasing, convex")
    curves = []
    worst = 0.0
    for j in range(1, depths+1):
        c = Level(t, w, psi).curve(xs)
        dens = Density(c[::-1, 0].copy(), c[::-1, 1].copy())
        good = bool((c[:, 2] < 0).all()), bool((c[:, 3] > 0).all())
        print("%4d   %8.3g  %7.2f  %8.5f  %10.4f     %12.3f  (%g)        %s, %s"
              % (j, c[-1, 0], c[0, 0], dens.moment(0), dens.moment(1),
                 dens.moment(2), (9*j*j-j)/2, *good), flush=True)
        if not (good[0] and good[1] and np.all(c[:, 1] > 0) and c[-1, 0] == xs[-1]):
            raise ArithmeticError("Shape or grid coverage check failed at depth %d" % j)
        targets = [1, j, (9*j*j-j)/2]
        errors = [abs(dens.moment(k)/target - 1) for k, target in enumerate(targets)]
        if not np.all(np.isfinite(errors)) or max(errors) >= 3e-4:
            raise ArithmeticError("Moment check failed at depth %d" % j)
        worst = max(worst, max(errors))
        curves.append(c)
        if j < depths:
            psi = dens.psi(t)
    print("Largest relative moment error: %.8g" % worst)
    if plot:
        grid = [0.02, 0.04, 0.07]+[0.1*k for k in range(1, 37)]
        for j, c in enumerate(curves[:3], 1):
            vals = np.interp(np.log(grid), np.log(c[::-1, 0]), c[::-1, 1], right=0.0)
            print("h_%d/pi:" % j, " ".join("(%.2f,%.5f)" % (x, v/np.pi)
                                              for x, v in zip(grid, vals)))
    k = np.sqrt(depths)
    c = curves[-1]
    vals = np.interp(np.log([1e-3*k, 1e-2*k]), np.log(c[::-1, 0]), c[::-1, 1])
    print("sqrt(j) h_j(sqrt(j) x) at depth %d, for x = 1/1000 and 1/100: %.3f %.3f"
          % (depths, k*vals[0], k*vals[1]))


if __name__ == "__main__":
    main(plot="--plot" in sys.argv)
