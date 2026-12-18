"""Finite rational checks for the normal boundary curve in the paper.
Python 3, standard library only. Run with assertions enabled.
All comparisons use integers or fractions, including the complex arithmetic.
"""
from fractions import Fraction as F
from math import factorial

if not __debug__:
    raise RuntimeError("Run without -O")

# Each pair, divided by 10^7, is a proposed center g - i h at x=j/10.
points = [
    (8264855,18507298), (9814556,15077695), (11062445,12887520),
    (12167924,11247740), (13188444,9929061), (14152171,8824835),
    (15075311,7876141), (15968182,7046734), (16837833,6312604),
    (17689349,5656959), (18526552,5067550), (19352418,4535141),
    (20169338,4052577), (20979277,3614184), (21783895,3215371),
    (22584621,2852361), (23382709,2521993), (24179277,2221579),
    (24975342,1948805), (25771836,1701644), (26569625,1478296),
    (27369518,1277139), (28172278,1096688), (28978623,935561),
    (29789228,792455), (30604725,666121), (31425697,555351),
    (32252673,458961), (33086120,375782), (33926437,304660)
]
points = [(F(a,10**7),F(b,10**7)) for a,b in points]
r = F(1,10000)

# Machin's identity bounds pi, using alternating series.
def atan(q):
    return sum(F((-1)**j,(2*j+1)*q**(2*j+1)) for j in range(24))

pi = 16*atan(5)-4*atan(239)
k = F(125331413731550,10**14)
eps = F(1,10**13)
assert 2*(k-eps)**2 < pi-F(1,10**30) < pi+F(1,10**30) < 2*(k+eps)**2
# At |z|^2<12, truncate after degrees 80 and 81.  The first
# neglected pair is bounded by 6*6^41/41!, ratio <= 6/42.
assert 405*eps + 8*F(6**41,factorial(41)) < F(1,10**10)

def mul(z,w):
    a,b=z
    c,d=w
    return a*c-b*d,a*d+b*c

def modulus2(z):
    return z[0]**2+z[1]**2

def polynomial(z):
    co=[(0,-k),(F(1),0)]
    for j in range(2,82):
        co.append(tuple(-F(a,j) for a in co[j-2]))
    p=(0,0)
    for x,y in reversed(co):
        a,b=mul(p,z)
        p=a+x,b+y
    return p

for j,(g,h) in enumerate(points,1):
    z=g,-h
    assert g>r and h>r and h+r<2 and (g+r)*(h+r)<F(157,100)
    assert modulus2(z)<12
    a,b=polynomial(z)
    assert modulus2((a-F(10,j),b)) < F(1,10**12)
    c,d=mul(z,(a,b))
    assert modulus2((1-c,d)) > F(1,100)
print("30 disks certified by the Taylor bounds and Rouche's theorem.")

for j in range(1,30):
    g,h=points[j-1]
    G,H=points[j]
    q=F(j+1,10)
    lo,hi=g-r-q,G+r-F(j,10)
    assert lo>0 and H>r
    bound=lo**2+(H-r)**2-1+4*lo**2/(lo**2+(h+r)**2)-2*q*hi
    assert bound>F(3,100)
assert F(9,5)<points[0][1]-r<points[0][1]+r<2
g,h=points[-1]
assert 1<3*(g-r-3)<3*(g+r-3)<F(13,10)
assert 9*(h+r)<F(3,10)
print("29 intervals and both exterior initial conditions verified.")

# Integral of the Taylor lower bound for (1-cos u)/u^2 on [1/4,4].
integral=sum((-1)**(n+1)*(4**(2*n-1)-F(1,4)**(2*n-1))/
             ((2*n-1)*factorial(2*n)) for n in range(1,7))
assert integral > F(121,100)
# x^2 h''(x) >= .55/h(x) for x <= .1
assert (1-F(25,81)-F(1,400))/(1+F(22,7)**2/(4*F(9,5)**4))>F(55,100)
g,h=points[0]
G,H=points[1]
assert H-r>F(3,2) and (G+r-F(1,10))**2+(h+r)**2 < F(43,10)
assert F(3,2)/F(43,10)*(1-F(4,9)-F(1,100))>F(19,100)
assert F(11,20)**2 < F(19,100)**2*2*F(9,2)
assert 2*24*F(55,100)*F(121,100) > 3*F(22,7)*F(31,10)
print("Exterior Fourier estimates verified.")
