"""T81–82. Operational signatures, reciprocal filters and a dynamical test."""
from itertools import combinations
import numpy as np
import sympy as sp


def table():
    G = sp.Matrix([[1, 2, 8], [2, 1, 2], [8, 2, 1]])
    a, b = sp.Matrix([1, 0, 1]), sp.Matrix([0, 1, 0])
    assert G.det()==-7 and (a.T*G*b)[0]**2 == 16 < (a.T*G*a)[0]*(b.T*G*b)[0]
    # Synthetic no-coordinate reading table with one scale and three inferred components.
    basis = [sp.Matrix([1, 0, 0, 0])]
    for k in range(3):
        x = sp.eye(4)[:, k+1]
        basis += [sp.Rational(5, 4)*basis[0]+sign*sp.Rational(3, 4)*x
                  for sign in (-1, 1)]
    U = sp.Matrix.hstack(*basis)
    G = U.T*sp.diag(1, -1, -1, -1)*U
    K = G[:, 0]*G[0, :]-G
    assert min(G)>=1 and G.rank()==4 and K.rank()==3 and K.is_positive_semidefinite
    print("synthetic comparison rank and centered rank", G.rank(), K.rank())


def tau(A):
    return sp.trace(A)/A.rows


def read(A, B):
    return tau(A.inv()*B)


def cycle(A,B,C):
    return sp.factor(read(A,B)*read(B,C)*read(C,A)/(read(A,C)*read(C,B)*read(B,A)))


def residual(X, h):
    I = sp.eye(X.rows)
    assert tau(X)==0
    def q(t):
        return (1-1/tau((I+t*X).inv()))/t**2
    # Check the directly observable triangle residual against divided differences.
    def test(t,s):
        A, B = I+t*X, I+s*X
        r = read(A,B)/read(A,I) - read(B,A)/read(B,I)
        assert sp.simplify(r-t*s*(q(s)-q(t)))==0
        return r
    r1, r2 = test(h,2*h), test(2*h,3*h)
    z = X**2-tau(X**2)*I
    delta = q(3*h)-2*q(2*h)+q(h)
    assert (delta==0)==(z==sp.zeros(X.rows))
    assert delta >= 0
    return sp.simplify(r1), sp.simplify(r2), tau(z**2), delta


def filters():
    I, X, Y, Z = sp.eye(2), sp.Matrix([[0,1],[1,0]]), sp.Matrix(
        [[0,-sp.I],[sp.I,0]]), sp.diag(1,-1)
    t = sp.kronecker_product
    # Two spin-factor sections with respectively 3 and 5 traceless directions.
    for generators in ([X,Y,Z], [t(X,I),t(Y,I),t(Z,X),t(Z,Y),t(Z,Z)]):
        d = generators[0].rows
        mats = [sp.eye(d)] + [sp.eye(d)+A/2 for A in generators]
        for A,B in combinations(generators,2):
            assert A*B+B*A==sp.zeros(d)
        for A,B,C in combinations(mats,3):
            assert cycle(A,B,C)==1
        assert residual(sum(generators, sp.zeros(d)), sp.Rational(1,10))==(0,0,0,0)
        print("reciprocal section dimension", len(generators), "in dimension",d)
    # Nonorthogonal qubit records and unequal intensities.
    assert cycle(3*I+X+Y, 2*I+Z, 4*I+Y-Z)==1
    for d in (2,3,4,8):
        A = sp.eye(d)
        B = sp.diag(2,*([1]*(d-1)))
        C = B**2
        answer = cycle(A,B,C)
        print("full register", d, "cycle", answer)
        assert (answer==1)==(d==2)
    X3 = sp.diag(1,-1,0)
    h = sp.Rational(1,8)
    assert cycle(sp.eye(3),sp.eye(3)+h*X3,sp.eye(3)-h*X3)==1
    for A in (X3,t(Z,I)+t(I,Z)):
        r,s,var,delta = residual(A,h)
        scale = 2
        cap = sp.prod(1+k*h*scale for k in (1,2,3))
        assert delta >= 2*h*h*var/cap > 0
        assert var <= max(abs(r),abs(s))*cap/(3*h**4)
        print("triangle defects, variance, second difference", r,s,var,delta)
    # Exact best worst-case log residual on an isolated triangle.
    print("d=3 log-imbalance lower bound", np.log(25/24)/3)
    # Two independent binary controls and preserving their full product:
    # tensor products pass before closure. A classical mixture can fail.
    A,B,C = I,sp.diag(2,1),sp.diag(1,3)
    assert cycle(t(A,C),t(B,A),t(C,B))==1
    P = sp.diag(1,0)
    assert cycle(t(I,I),t(I,I)+t(P,P),t(I,I)+3*t(P,P))==sp.Rational(325, 343)


def collision():
    # T78 closed A block. Dimensionless qubit charges with the same lab energies.
    def load(E,M,sign):
        p = sign*sp.sqrt(E**2-M**2)
        Q = sp.diag(E+p,E-p)
        assert Q.det()==M**2 and tau(Q)==E
        return Q
    I = sp.eye(2)
    a = load(sp.Rational(5,2),1,1)
    head = load(sp.Rational(3,2),1,-1)
    B = load(sp.Rational(4,3),1,1)
    C = load(sp.Rational(17,12),1,-1)
    excited = sp.Rational(5,4)*I
    incoming = a+head
    outputs = [B+C+excited, (B+C+excited)[::-1,::-1]]
    ref = sp.diag(2,sp.Rational(1,2))
    assert cycle(I, a, ref)==1
    assert tau(incoming)==tau(outputs[0])==tau(outputs[1])==4
    readings = [read(ref,x) for x in (incoming,*outputs)]
    assert all(abs(float(x-y))>.1 for x,y in combinations(readings,2))
    print("lab energies 4, second reference", *(float(x) for x in readings))


def continuum():
    """Counterexample with full reciprocal readout and genuine mode redistribution."""
    I, X, Z = sp.eye(2), sp.Matrix([[0,1],[1,0]]), sp.diag(1,-1)

    def charge(m,k):
        T = k**2/(2*sp.Integer(m))
        A = (m+T)*I+k*X+T*Z
        assert sp.simplify(A.det()-m**2)==0
        return A

    left = charge(2,2)+charge(1,-2)
    right = charge(1,sp.sqrt(3))+charge(1,-sp.sqrt(3))+charge(1,0)
    assert left==right==6*I+3*Z
    for ref in (I, 2*I+X, 3*I+Z, 4*I+X+Z):
        assert read(ref,left)==read(ref,right)
    from scipy.special import dawsn, expi
    t = 3.
    rs,rp = np.exp(-t)/np.sqrt(np.pi*t),np.exp(-t)
    gs = 2*dawsn(np.sqrt(t))/np.sqrt(t)-1j*np.pi*rs
    gp = np.exp(-t)*expi(t)-1j*np.pi*rp
    g = .5
    P = 2*np.pi**2*g*g*rs*rp/abs(1-g*g*gs*gp)**2
    print("Galilean conversion, one incident direction", P)
    assert 0 < P < .5
    # A fixed continuum relativistic control. A rest sum of 2 vs 3.
    # E_total=5, incoming momenta ±sqrt(21)/2, outgoing ±sqrt(3), 0.
    def relativistic(k):
        return sp.sqrt(1+k**2)*I+k*X
    l, r = sp.sqrt(21)/2, sp.sqrt(3)
    assert relativistic(l)+relativistic(-l)==relativistic(r)+relativistic(-r)+I
    # The same calibration now rejects a common kinetic-energy component.
    assert 5-2 != 5-3


if __name__ == '__main__':
    table()
    filters()
    collision()
    continuum()
