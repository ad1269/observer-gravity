"""T73. Exact energy exchanges in Z[sqrt(2)] and finite rigidity checks."""
from math import isqrt
from itertools import product
from fractions import Fraction
import numpy as np
import sympy as sy


def comparator(depth):
    # x_j = a + b*sqrt(2), the unit input has coefficients (1,0).
    a, b = 0, 1
    sent = 0
    digits = []
    for j in range(depth):
        assert a+isqrt(2*b*b) == 1
        d = 2*a + isqrt(8*b*b) - 1
        assert d in (1,2)
        aa, bb = 2*a-d, 2*b
        # Reversible reaction on 2 inputs, one residual and d unit outputs.
        first, second = (1,1,0)+(0,)*d, (0,0,1)+(1,)*d
        def conserved(bits):
            i,k,h,*u = bits
            return ((i+k)*a+h*aa+sum(u), (i+k)*b+h*bb)
        for z in product((0,1),repeat=3+d):
            w = {first: second, second: first}.get(z,z)
            assert conserved(z) == conserved(w)
        digits.append(d)
        sent += (1 << (depth-1-j))*d
        a,b = aa,bb
    N = 1 << depth
    assert a+sent == 0 and b == N and a+isqrt(2*b*b) == 1
    q = 3  # q_0=1.5 in half units
    for d in digits:
        q = 2*q-2*d
    assert q == 2*a+3*b
    for terminal in [0,3]:
        z = Fraction(terminal)
        for d in reversed(digits):
            z = (z+d)/2
            assert 0 <= z <= 3
        assert z == Fraction(sent+terminal,N)
    if depth <= 20:
        print("L, unit count, residual, wrong terminal, allowed initial width",
              depth,sent,float(sy.N(a+b*sy.sqrt(2),17)),q/2,3/N)
    return digits


def rigidity(digits):
    # Rows ordered as unit, X0, X1, ... in the transpose.
    L = len(digits)
    r = L+2
    A = sy.zeros(L,r)
    for j,d in enumerate(digits):
        A[j,0], A[j,j+1], A[j,j+2] = -d, 2, -1
    assert A.rank()==r-2
    M = A.col_join(sy.eye(r)[:1,:])
    col = sy.Matrix([(-1)**i*M[:,[a for a in range(r) if a!=i]].det()
                     for i in range(r)])
    assert col[0]==0 and abs(col[1])==1 and M*col==sy.zeros(r-1,1)
    assert max(map(abs,col)) == 2**L
    assert max(map(abs,col)) <= 3**(r-1)
    # All local errors with the same sign saturate the triangle bound.
    eta = Fraction(1,500)
    err = Fraction(1,3)
    for _ in digits:
        err = (err+eta)/2
    assert err == Fraction(1,3*2**L) + (1-Fraction(1,2**L))*eta


def finite_clock(digits):
    # Binary fusion network with a serial reversible path, one gate per node.
    # At each step one pointer token flags completion of a fusion. The
    # prepared configurations for distinct steps have orthogonal clock states.
    from scipy.sparse import diags
    from scipy.sparse.linalg import expm_multiply
    m = 2**len(digits)-1
    n = np.arange(1,m+1)
    b = np.sqrt(n*(m+1-n))/m
    hop = diags([b,b],[-1,1],shape=(m+1,m+1),format="csr")
    v = np.zeros(m+1)
    v[0]=1
    psi = expm_multiply(-1j*hop*(np.pi*m/2), v)
    assert abs(psi[-1]-(-1j)**m)<2.e-10
    print("gates, transfer probability",m,abs(psi[-1])**2)


if __name__=="__main__":
    for L in [1,4,8,12,16,20,32,64,128]:
        ds = comparator(L)
        if L<=12:
            rigidity(ds)
        if L<=8:
            finite_clock(ds)
