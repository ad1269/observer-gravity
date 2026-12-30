"""T25. Linear spatial constraints, packet propagation and reaction tests."""
from itertools import combinations_with_replacement
import numpy as np
import sympy as s
from scipy.linalg import expm

pairs = list(combinations_with_replacement(range(3), 2))
I = np.eye(3)


def symbolic():
    # Fourier basis k=(sqrt(x),0,0), generic rotationally covariant symbol.
    m, n, A, B, G, H = coeff = s.symbols("m n A B G H")
    u, r, v = scalar = s.symbols("u r v")
    x, a, l, d = s.symbols("x a l d")
    e = s.eye(3)
    P = s.diag(1, 0, 0)
    def C(h):
        return x*((e-P)*h).trace()
    def form(h):
        return ((m+A*x)*h+(n+H*x)*e*h.trace()+B*x*(P*h+h*P)
                +G*x*(P*h.trace()+e*(P*h).trace()))
    vacuum = [P, s.Matrix([[0,1,0],[1,0,0],[0,0,0]]),
              s.diag(0,1,-1), s.Matrix([[0,0,0],[0,0,1],[0,1,0]])]
    assert all(C(h)==0 for h in vacuum)
    tests = s.Matrix([t for h in vacuum for t in (P*form(h))])
    def rank(rows, variables):
        return rows.jacobian(variables).rank()
    assert rank(tests.subs(x, 1), coeff) == 2
    both = tests.subs(x, 1).col_join(tests.subs(x, 4))
    assert rank(both, coeff) == 4
    assert s.linsolve(both, coeff) == s.FiniteSet((0,0,2*G+H,-2*G-H,G,H))
    h = s.Matrix([[s.Symbol(f"h{min(i,j)}{max(i,j)}") for i in range(3)] for j in range(3)])
    norm = form(h).subs({m:0,n:0,A:a,B:-a,G:a-d,H:-a+2*d})
    transverse = x*(h-P*h-h*P+P*h.trace()) - e*C(h)
    assert (P*transverse).expand() == s.zeros(3)
    assert (norm-a*transverse-d*(x*(e-P)*h.trace()+e*C(h))).expand() == s.zeros(3)
    assert (transverse.subs({t: int(t in h.diagonal()) for t in h.free_symbols})
            + x*(e-P)).expand() == s.zeros(3)
    cform = r*h.trace()+x*(u*h.trace()+v*(P*h).trace())
    ctests = s.Matrix([cform.diff(h[0,0]).subs(x, j) for j in (1,4)])
    assert rank(ctests, scalar)==2
    assert s.simplify(C(h-l*e*h.trace()) + x*h[0,0] - x*(1-2*l)*h.trace()) == 0
    print("scalar tests rank 2/3, vacuum vector tests 2/6 at one radius, 4/6 at two")


def collisions():
    # Unknown q_A=a E+b, q_B=c E+d. Test actual CM momenta.
    p = s.Symbol("p", positive=True)
    a, b, c, d = s.symbols("a b c d")
    q = lambda e: a*e+b
    for energy in [5,6]:
        for mass in [3,4]:
            p2 = energy**2-mass**2
            assert p2>0 and s.sqrt(p2+mass**2) == energy
    assert 3+2*s.sqrt(9+s.Rational(13,4)) == 10
    A = s.Matrix([2*(q(e)-c*e-d) for e in (5,6)]+[2*q(5)-q(3)-2*q(s.Rational(7,2))])
    M = A.jacobian([a,b,c,d])
    assert M[:2,:].rank()==2 and M.nullspace() == [s.Matrix([1,0,1,0])]
    assert M*s.Matrix([1,1,1,1])==s.Matrix([0,0,-1])
    def test(momentum, energy, slope):
        return energy*slope*momentum
    # Two distinct species can scatter elastically from ±x to ±y in CM.
    for v1, v2 in ((1,1),(1,2)):
        curr = []
        for mass, v in ((3,v1),(4,v2)):
            e = s.sqrt(mass**2+v**2*p*p)
            curr.append(s.simplify(test(1,e,e.diff(p))))
        assert s.simplify(curr[0]-curr[1]-(v1**2-v2**2)*p)==0
    # Different speeds conserve energy and momentum in this collision, but
    # would change the integrated charge current by 3 sqrt(2) at |p|=1.
    print("reaction nullity 2 -> 1, unequal-speed current jump", 3*np.sqrt(2.))


def mat(vec):
    m = np.zeros((3,3), complex)
    for (i,j), v in zip(pairs, vec):
        m[i,j] = m[j,i] = v
    return m


def vec(m):
    return np.array([m[i,j] for i,j in pairs])


def solve(k, v, a=2., b=.5, lam=.5, mass2=0., stress=1.):
    # 13 complex amplitudes: symmetric h, symmetric pi, and moving load Q.
    x = k@k
    kk = np.outer(k,k)
    L = x*I-kk
    def curv(h):
        return np.trace(L@h)
    def generator(y):
        h, pi, q = mat(y[:6]), mat(y[6:12]), y[12]
        K = x*h-kk@h-h@kk+kk*np.trace(h)-I*curv(h)
        source = stress*q*np.outer(v,v)/a
        return np.r_[vec(a*(pi-lam*I*np.trace(pi))),
                     vec(-b*K-mass2*h+source), -1j*(k@v)*q]
    # Initial C=1 and i pi k=-v/a. Vanishing lapse and shift.
    h0 = I/(2*x)
    pi0 = 1j*(np.outer(v,k)+np.outer(k,v)-kk*(v@k)/x)/(a*x)
    y0 = np.r_[vec(h0),vec(pi0),1.]
    evolution = np.column_stack([generator(e) for e in np.eye(13)])
    def error(t):
        y = expm(evolution*t) @ y0
        return max(abs(curv(mat(y[:6]))-y[12]), np.linalg.norm(1j*mat(y[6:12])@k+v*y[12]/a))
    assert error(0.)<1e-12
    return max(error(t) for t in (.125, .5, 1., 2.))


def evolution():
    k = np.array([.5, 1., -1.5])
    v = np.array([.4, -.2, .3])
    for b in (.125,.5,2.):
        good = solve(k,v,b=b)
        assert good<1e-11
        print(f"tensor speed {np.sqrt(2*b):.2f}, max constraint drift {good:.3g}")
    for kw in (dict(lam=.4),dict(mass2=.1),dict(stress=1.1)):
        err = solve(k,v,**kw)
        assert err>1e-3
        print(kw,"max drift",round(err,6))
    # Normalization of the scalar static curvature and of the lapse.
    for a,b,g in ((2.,.5,3.), (1.,4.,-1.)):
        for magnitude in (.01,.1,1.):
            x = magnitude**2
            f = g/(2*x)
            lapse = -b*g*f
            np.testing.assert_allclose([2*x*g*f/a,-x*lapse], [g*g/a,b*g*g/2],atol=1e-12,rtol=0)
            # A stationary packet tests a uniform lapse, a moving packet also
            # reads h via metric variation at fixed canonical momentum.
            p = np.array([1.,2.,3.])
            E = np.sqrt(9.+p@p)
            strain = np.diag([.1,-.15,.05])
            def frequency(t):
                metric = I+t*2*g/a*strain
                return (1+t*g*.2)*np.sqrt(9+p@np.linalg.solve(metric,p))
            estimate = (frequency(1e-5)-frequency(-1e-5))/2e-5
            assert abs(estimate-g*(.2*E-p@strain@p/(a*E)))<1e-9


if __name__ == "__main__":
    symbolic()
    collisions()
    evolution()
