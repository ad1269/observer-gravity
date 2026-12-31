"""T49. One pinned source and two balanced incidence carriers.

Run python check.py incidence_load. Rational slot allocations, exact symbolic
front tests, deterministic Bloch spectroscopy and numerical ray intersections.
"""
from itertools import combinations

import numpy as np
import sympy as sp
from scipy.optimize import brentq

I = sp.eye(3)
axes = I.tolist()
pairs = list(combinations(range(3), 2))
steps = sp.Matrix(axes + [(I.row(i)+sign*I.row(j)).tolist()[0]
                          for i, j in pairs for sign in (1, -1)])
weights = [sp.Rational(1, 2)]*3+[sp.Rational(1, 8)]*6
one = [1]*3
half = sp.Rational(1, 2)
# Ordered diagonals 12+,12-,13+,13-,23+,23-. Non-null totals are all 3 and 9.
cases = {
    "null": ([0]*3, [0]*9),
    "common": (one, [1]*9),
    "crossing": (one, [2]*3+[half]*6),
    "shear": (one, one+[2, 0, 1, 1, 1, 1]),
    "hidden": (one, [1, half, 3*half, 2, 2, 0, 0, 1, 1]),
}
u = sp.Symbol("u", nonnegative=True)
rays = [I.col(i) for i in range(3)]+[I.col(i)+I.col(j) for i, j in pairs]
unit = [np.array(v, float).ravel()/float(v.norm()) for v in rays]
b = 0.5
M = 5.


def close(a, c, tol=1e-10):
    np.testing.assert_allclose(a, c, atol=tol, rtol=0)


def front(R, w, z):
    return (R.T*sp.diag(*(a/(1+u*y) for a, y in zip(w, z)))*R).applyfunc(sp.factor)


def numeric(A, load):
    return np.array(A.subs(u, load), float)


def echo(F, G, n):
    # Earliest positive elapsed times for the two hits. The launch age is 1.
    def hit(src, dst, start, A):
        def residual(dt):
            step = (start+dt)*dst-start*src
            return step @ np.linalg.solve(A, step)-dt*dt
        return start+brentq(residual, 0., 256., xtol=5e-15)

    zero, v = np.zeros(3), b*n
    return hit(v, zero, hit(zero, v, 1., F), G)


def contrasts(A, B):
    assert all(b*b*(n @ np.linalg.solve(F, n)) < 1 for F in (A, B) for n in unit)
    return np.array([np.log(echo(A, B, n)/echo(B, A, n)) for n in unit])


def symbolic(label, x, y):
    A, B = front(I, one, x), front(steps, weights, y)
    assert A.subs(u, 0) == B.subs(u, 0) == I
    if label == "null":
        assert A == B == I
    else:
        assert sum(x) == 3 and sum(y) == 9
    if label == "common":
        assert A == B == I/(1+u)
    if label == "crossing":
        assert A.subs(u, 1) == B.subs(u, 1) == I/2
        assert A.subs(u, 2) != B.subs(u, 2)
    delta = (B-A).diff(u).subs(u, 0)
    # Exact log slopes at b=1/2. The pair-sum directions are normalized.
    slope = [(v.dot(delta*v))/(3*v.dot(v)) for v in rays]
    if label == "crossing":
        assert slope == [-sp.Rational(1, 12)]*6
    elif label == "shear":
        assert slope == [0, 0, 0, -sp.Rational(1, 12), 0, 0]
    else:
        assert delta == sp.zeros(3)
    if label == "hidden":
        assert (B-A).diff(u, 2).subs(u, 0)/2 == sp.diag(half, 3*half/4, 3*half/4)
    # Richardson extrapolation uses only positive loads. For the hidden
    # allocation compare the leading quadratic rather than linear response.
    def measured(z):
        return contrasts(numeric(A, z), numeric(B, z))

    h = 1e-4
    order = 2 if label == "hidden" else 1
    target = ([1/6, 1/8, 1/8, 7/48, 7/48, 1/8] if order == 2 else np.array(slope, float))
    estimate = 2*measured(h)/h**order-measured(2*h)/(2*h)**order
    close(estimate, target, 5e-7)
    print(label, "exact slopes", slope, "leading coefficients", np.round(estimate, 7))
    return A, B


def spectroscopy(R, w, y, n, q):
    # q pinned charges per cell. Source energy 3q per cell is subtracted.
    # Relative to the charged probe vacuum each occupied mode costs M+u/4.
    # One source sector controls both species with the same q.
    R = np.array(R, float)
    base = np.full(len(w), n*(3 if len(w) == 3 else 1))
    loads = [sp.sympify(z)*int(a)*q/n for z, a in zip(y, base)]
    assert all(z.is_integer for z in loads)
    size = base+np.array(loads, int)
    assert sum(size) == 9*(n+q) if any(y) else sum(size) == 9*n
    strength = np.sqrt(np.array(w, float)*base)
    address = np.repeat(np.arange(len(w)), size)
    price = M+q/n/4
    assert price > 2*np.linalg.norm(strength/np.sqrt(size))

    def microscopic(k):
        # Both ends of each link see the same address budget and opposite signs.
        h = np.eye(1+len(address), dtype=complex)*price
        h[1:, 0] = (strength/size*np.expm1(1j*(R @ k)))[address]
        h[0, 1:] = h[1:, 0].conj()
        return h

    def upper(k):
        eigs, states = np.linalg.eigh(microscopic(k))
        assert eigs[0] > 0
        close(eigs[1:-1], price)
        psi = states[:, -1]
        return eigs[-1]-price, psi*np.exp(-1j*np.angle(psi[0]))

    # Recover the full tensor from the measured mobile band, including
    # off-diagonal components. No assumed isotropy of the loaded response.
    eps = .001
    obs = []
    for v in unit:
        f = lambda k: (upper(k*v)[0]/k)**2
        obs.append((4*f(eps)-f(2*eps))/3)
    A = np.diag(obs[:3])
    for (i, j), moment in zip(pairs, obs[3:]):
        A[i, j] = A[j, i] = moment-(A[i, i]+A[j, j])/2

    # Reverse mixed probe in the positive band. The shift is the central
    # difference on the cell labels of every orbital, symmetrically smeared.
    p = np.array([.5, .2, .3])
    omega, psi = upper(p)
    def reverse(k):
        v = p+k*unit[0]
        _, phi = upper(v)
        d = (np.sin(v[0])+np.sin(p[0]))/2
        return np.vdot(phi, (d*microscopic(p)-microscopic(v)*d) @ psi)/k
    expected = -np.sin(p[0])*(strength**2/size*R[:, 0]) @ np.sin(R @ p)/omega
    actual = (reverse(1e-5)+reverse(-1e-5))/2
    close(actual, expected, 1e-8)
    assert abs(actual) > .1
    return A, actual.real


def axial_test(label, x, y):
    # Exact variational minima for the three axial echoes at two finite loads.
    R = sp.diag(*(sp.sqrt(w) for w in weights))*steps
    assert R.T*R == I
    Y = sp.diag(*y)
    E = sp.eye(9)
    slopes = []
    for load in (1, 2):
        D = E+load*Y
        T = (R.T*D.inv()*R).inv()
        optimum = D.inv()*R*T
        assert R.T*optimum == I
        residual = optimum-R
        assert T-I == residual.T*residual + load*optimum.T*Y*optimum
        slopes.append((T-I)/load)
        if load == 1:
            gap = residual.T*residual/2
    for i in range(3):
        difference = slopes[0][i, i]-slopes[1][i, i]
        assert difference >= gap[i, i]
        assert (difference == 0) == ((E-R*R.T)*Y*R.col(i) == sp.zeros(9, 1))
    same = [all(v[i, i] == x[i] for i in range(3)) for v in slopes]
    assert all(same) == (label in ("common", "null"))
    if label == "crossing":
        assert same == [True, False]


def two_loads():
    x, y, s, t = sp.symbols("x y s t", positive=True)
    f = lambda a, z: 1/(1+a*z)
    coeff = t*(1+s*x)**2/(s*(1+t*x)**2)
    dual = f(t, y)-f(t, x)-coeff*(f(s, y)-f(s, x))
    residual = t*(t-s)*(x-y)**2/((1+t*x)**2*(1+t*y)*(1+s*y))
    assert sp.cancel(dual-residual) == 0


if __name__ == "__main__":
    two_loads()
    for name, (x, y) in cases.items():
        A, B = symbolic(name, x, y)
        axial_test(name, x, y)
        n = 2
        for q in (0, 2, 4):
            F, first = spectroscopy(I, one, x, n, q)
            G, second = spectroscopy(steps, weights, y, n, q)
            z = sp.Rational(q, n)
            close(F, numeric(A, z))
            close(G, numeric(B, z))
            expected = [np.log((1-b*b*v @ np.linalg.solve(numeric(B, z), v)) /
                               (1-b*b*v @ np.linalg.solve(numeric(A, z), v))) for v in unit]
            close(contrasts(F, G), expected, 2e-9)
            if name == "common" and q == n:
                print("Equal loaded front. Reverse probes", first, second)
    print("All 30 slot spectra and 90 mixed returns passed.")
