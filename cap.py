#!/usr/bin/env python3
"""Integer certificate for the inverse of the Gaussian predecessor.

Run with Python 3, no dependencies. All assertions use exact integers or
rational numbers. The signs in this file concern H(y+ib) where
H(z) = integral from 0 to infinity of exp(z t - Psi(t)) dt.
The paper proves the tail estimates and the consequences for the inverse.
Here we verify the finite inequalities used in that argument.

Notation: a_n counts connected pairings on 2n points. Write
  Psi(t) = sum_{n>=1} (-1)^(n+1) a_n t^(2n)/(2n)!,
  f(t) = Psi''(t).
The three finite checks below are independent of floating point arithmetic.
"""
from fractions import Fraction as F
from math import comb, factorial

if not __debug__:
    raise RuntimeError("Run without -O so that Python checks assertions.")

# 1. Comparative integrals at the far cap.
# On 0<=u<=1, use p_-(u)=exp(-3u^2/2), p_+(u)=(1+u)^3 exp(-3u),
# q_+-(u)=cos(8(1+-u)/3), r(u)=cos(8u/3). On u>1 the minus side is
# absent, q_+=1 and r=-1. The integral of p_+ beyond 1 is 122 exp(-3)/27.
# Taylor polynomials through degree 40 (in the argument) give errors
# below 10^-15 on each function exp or cos, by Taylor's theorem on the
# real axis. The other exponential factors never exceed 1 and (1+u)^3
# is bounded by 8 on [0,1], so each integral error is below 10^-12.

def product_integral(P, Q):
    return sum(a*b / (i+j+1) for i,a in enumerate(P)
               for j,b in enumerate(Q))


def check_cap():
    n = 40
    assert 6**(n+1) * 10**15 < factorial(n+1)
    w = F(8,3)
    exp3 = [F((-3)**j, factorial(j)) for j in range(n+1)]
    p_left = [F(0)] * (2*n+1)
    p_right = [F(0)] * (n+4)
    for j in range(n+1):
        p_left[2*j] = exp3[j]/(2**j)
        for k in range(4):
            p_right[j+k] += exp3[j]*comb(3,k)
    r = [F(0)] * (n+1)
    q_left = [F(0)] * (n+1)
    q_right = [F(0)] * (n+1)
    for j in range(0,n+1,2):
        r[j] = (-1)**(j//2)*w**j/factorial(j)
        for k in range(j+1):
            q_right[k] += comb(j,k)*r[j]
            q_left[k] += (-1)**k*comb(j,k)*r[j]
    tail = F(122,27)*sum(exp3)
    err = F(1,10**12)
    assert product_integral(p_left, q_left) + err < -F(4,100)
    assert product_integral(p_right, q_right) + tail + err < -F(20,100)
    assert product_integral(p_left, r) - err > F(26,100)
    assert product_integral(p_right, r) - tail - err > F(2,100)
    print("All four cap inequalities passed.", flush=True)


# 2. Curvature and values of Psi.
# Fixed-point representation with denominator D. Bound all coefficients
# of Psi, Psi' and f evaluated at radius L by (2n)^2 (L^2/2)^n/n!.
# Take L=24, truncating at n=1000.
# The displayed coefficient bound is <10^-90 at the truncation,
# with ratios <1/2 thereafter. Evaluate via Horner in -(t/L)^2,
# factoring t/L out of Psi'. Both the coefficient and product each
# lose at most 1/D per step. Since |t/L|<=1, every final absolute
# error, including the last rounding of Psi', is <10^-52.

D = 1 << 192


def connected(N):
    a = [0,1]
    for n in range(2,N+1):
        # Half convolution, using symmetry.
        v = 2*sum(a[j]*a[n-j] for j in range(1,(n+1)//2))
        if n%2 == 0:
            v += a[n//2]**2
        a.append((n-1)*v)
    return a


def coefficients(a, L, K, order):
    assert 4*K*K*(L*L//2)**K * 10**90 < factorial(K)
    assert 2*(K+1)*(L*L//2) < K*K
    # Horner in -s^2 for s=t/L. With order 0 include a constant
    # zero coefficient before terms starting at s^2.
    sign = -1 if order == 0 else 1
    v = [0] if order == 0 else []
    power = D*L**(2-order)
    fac = factorial(2-order)
    for n in range(1,K+1):
        v.append((sign*power*a[n])//fac)
        power *= L*L
        fac *= (2*n-order+2)*(2*n-order+1)
    return v


def horner(v,j,m):
    assert 0 <= j <= m
    d = 0
    j2, m2 = j*j, m*m
    for u in reversed(v):
        d = u - (d*j2)//m2
    return d


def check_curvature(a):
    f = coefficients(a,24,1000,2)
    for j in range(193):
        value = horner(f,j,192)
        # f(j/8) > 3/max(j/8,8)^2 + .002, with rounding margin.
        assert (value*100000 - 201*D)*max(j,64)**2 > 3*64*100000*D
    # Linear interpolation of f loses at most (1/8)^2/8 = 1/512
    # since |f''|<=1. The target is convex on each successive interval.
    print("Curvature bound passed on [0,24].", flush=True)


# 3. Midpoint sums on the compact part of the barrier.
# Fixed-point complex arithmetic. Each product introduces an error <2/D.
# exp_small uses degree 50 for |z|<=1, tail <3/51! <10^-64. Local
# rounding errors at scale D are <4/D in each Horner stage and
# propagation amplifies each by at most 1. Evaluating with the rounded
# -Psi(t)/64 or rounded z/100, then squaring at most six times, costs
# <10^-47 absolute error, since on the negative real axis each square
# amplifies by at most 3. For exp(z/100) the stronger direct error is
# <10^-52. Products in the midpoint loop have at most 2400 factors,
# each of modulus at most exp(.02) before rounding. Bounding all factors
# by exp(.021), telescoping bounds errors by
# 10^4 * exp(2400*.021) * 10^-47 < 10^-20.
# The final sums A,C and T (a bound for A'') are accurate to <10^-15,
# including the possible multiplier 24^2 on a length 24 interval.

def mul(a,b):
    x,y = a
    z,w = b
    return (x*z-y*w)//D, (x*w+y*z)//D


def exp_small(z):
    assert z[0]**2 + z[1]**2 <= D**2
    h = (D,0)
    for n in range(50,0,-1):
        x,y = mul(h,z)
        h = (D+x//n, y//n)
    return h


def midpoint_weights(p):
    weights = []
    for j in range(1200):
        v = -horner(p,2*j+1,2400)//64
        assert -D < v <= 0
        b = exp_small((v,0))[0]
        for k in range(6):
            b = b*b//D
        weights.append(b)
    return weights


def sums(weights,y,b):
    # y,b below are integer multiples of 1/96 in the complex parameter.
    # Nodes t_j=(2j+1)/100. Returned sums A,C have denominator 50*D^2,
    # and T has denominator 10000 times that. Replace t_j^2 by the
    # squared right endpoint to majorize the second derivative of A.
    z = (y*D//9600,b*D//9600)
    w = exp_small(z)
    u = mul(w,w)
    m = exp_small((z[0],0))[0]
    d = m*m//D
    A = C = T = 0
    for j,val in enumerate(weights):
        A += val*m
        C += val*w[0]
        T += val*m*(2*j+2)**2
        m = m*d//D
        w = mul(w,u)
    return A,C,T


def check_compact(a):
    p = coefficients(a,24,1000,0)
    q = coefficients(a,24,1000,1)
    assert horner(p,24,24)*100 > 4801*D
    assert 241*D < horner(q,24,24)*100 < 290*D
    assert 19905*D < (horner(q,8,24)//3)*10000 < 19950*D
    v = midpoint_weights(p)
    unit = 50*D*D
    A,C,T = sums(v,96,128)
    assert 5100*unit < 1000*A < 5905*unit
    assert T < 425000*unit
    assert sums(v,192,32)[0] > 591*unit
    for b in range(128,673,2):
        A,C,T = sums(v,96,b)
        assert 100000*C < -351*A
    for y in range(96,193):
        A,C,T = sums(v,y,224-y)
        assert 1000*C < -81*A
    for y in range(190,193):
        A,C,T = sums(v,y,32)
        assert 1000*C < -81*A
    print("All compact barrier inequalities passed.", flush=True)


if __name__ == "__main__":
    check_cap()
    numbers = connected(1000)
    check_compact(numbers)
    check_curvature(numbers)
