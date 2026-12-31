"""Independent arithmetic and round quotient checks for the research note."""
from decimal import Decimal, localcontext
from fractions import Fraction
from math import comb, pi
import numpy as np
from scipy.integrate import quad


def records():
    # Two copies per type. Product records decompose into swap eigenspaces.
    a, b = 3**2-1, 2**2-1
    same_even = comb(a+1, 2)+comb(b+1, 2)
    same_odd = comb(a, 2)+comb(b, 2)
    mixed_even = mixed_odd = 2*a*b
    both = 3  # imposed signed qubit commutator clause
    counts = (same_odd+mixed_odd, mixed_even, same_even, both)
    assert counts == (79,48,42,3)
    with localcontext() as ctx:
        ctx.prec = 48
        normal = 24*36**2
        total = sum(n*Decimal(d).sqrt() for n,d in zip(counts,(1,2,3,6)))
        inv = normal/total
        sigma = (inv-Decimal("137.035999177"))/Decimal("0.000000021")
        print("counts, inverse, CODATA deviation", counts, inv, sigma)
        assert Decimal('.598') < sigma < Decimal('.599')
        print("no extra clause",normal/(total-both*Decimal(6).sqrt()))


def quotient():
    # Lift rotations of the icosahedron. Each lift has its negative.
    # Traces in Z[phi], represented by pairs a+b*phi, phi^2=phi+1.
    def times(x,y):
        (a,b),(c,d) = x,y
        return (a*c+b*d,a*d+b*c+b*d)

    def char(k,trace):
        p, q = (0,0),(1,0)
        for _ in range(k):
            u,v = times(trace,q)
            p,q = q,(u-p[0],v-p[1])
        return q

    types = [(1,(2,0)),(15,(0,0)),(20,(1,0)),(12,(0,1)),(12,(-1,1))]
    assert sum(n for n,_ in types)==60
    modes = []
    for k in range(63):
        s = [0,0]
        for n,(a,b) in types:
            for sign in (-1,1):
                u,v = char(k,(a*sign,b*sign))
                s[0] += n*u
                s[1] += n*v
        assert s[1]==0 and s[0]%120==0
        m = s[0]//120
        # Compare with Hilbert series on page 6 of the preprint.
        assert m==sum(k==12*i+20*j+l for i in range(6) for j in range(4)
                      for l in [0,30])
        if m:
            modes.append((k,k*(k+2),(k+1)*m))
    assert modes[:3]==[(0,0,1),(12,168,13),(20,440,21)]
    print("degree, eigenvalue in inverse radius squared, multiplicity",modes)


def fluid():
    # c=1. General total energy proportional to a^q, closed FLRW.
    for q in [-1,0,2,3]:
        w = Fraction(-q,3)
        assert q-3 == -3*(1+w)
        if q>1:
            # t here parametrizes (a_min/a)^(q-1) = cos(t)^2.
            span = 2*quad(lambda t: 2/(q-1),0,pi/2)[0]
            assert abs(span-2*pi/(q-1))<1.e-12
    for A in [.5,3.,5.]:
        scale = lambda t: 1/A+A*t*t/4
        for t in [-2,0,5]:
            assert abs((A*t/2)**2+1-A*scale(t))<1e-12
        assert abs(quad(lambda t: 1/scale(t),-np.inf,np.inf)[0]-2*pi)<1.e-10


if __name__=="__main__":
    records()
    quotient()
    fluid()
