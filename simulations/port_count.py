"""T31. Port normalization, exact finite-count response and gap control."""
from itertools import product

import numpy as np
import sympy as sp


def contacts():
    # Equal time allocations to each ordered pair of active port addresses.
    # Compare the projected and full action on normalized bright modes.
    for n in [3, 4, 7]:
        for x, y, z in product((-1, 1), repeat=3):
            l, r = n+x-y, n+y-z
            u, v = np.ones(l)/np.sqrt(l), np.ones(r)/np.sqrt(r)
            total = np.zeros((l, r))
            for i, j in product(range(l), range(r)):
                total[i, j] += n/(l*r)
            amp = n/np.sqrt(l*r)
            assert np.linalg.norm(total-amp*np.outer(u, v)) < 1e-13
            assert np.linalg.norm(total@v-amp*u) < 1e-13
            # A lone unaveraged port has the same compressed element,
            # but generally leaks out of the intended ray.
            raw = np.zeros_like(total)
            raw[0, 0] = n
            assert abs(u@raw@v-amp) < 1e-13
            assert np.isclose(np.linalg.norm(raw@v-amp*u)**2, (l-1)*amp**2)


def response():
    # W = 1, 1/s, 1/t or 1/(st). Avoid branch rewrites.
    s, t, u = sp.symbols("s t u", positive=True)
    f = {-2: 1/s, 0: 1, 2: 1/t}
    terms = {(x, y, z): f[x-y]*f[y-z] for x, y, z in product((-1, 1), repeat=3)}
    A = sum(terms.values())/8
    moment = [sum(c[j]*w for c, w in terms.items())/8 for j in range(3)]
    B = -2*moment[0]/u
    assert sp.factor(moment[1]) == sp.factor(moment[0]+moment[2]) == 0
    assert sp.factor(A-(1+s)*(1+t)/(4*s*t)) == 0
    assert sp.factor(B-(t-s)/(2*u*s*t)) == 0
    ratio = sp.cancel((B/A).subs(u, (t**2-s**2)/4))
    assert sp.cancel(ratio-8/((s+t)*(1+s)*(1+t))) == 0
    r = ratio.subs({s: sp.sqrt(1-2*u), t: sp.sqrt(1+2*u)})
    assert sp.simplify(r.series(u, 0, 4).removeO()-1-5*u**2/4) == 0
    print("response ratio", [(n, float(r.subs(u, 1/sp.Integer(n)))) for n in (3, 4, 8, 16, 64)])


def gap_test():
    # Vacuum to a one-flip vector under [D_ref, H_gap].
    for m in (2, 3, 4, 5):
        X = np.array([[0., 1.], [1., 0.]])
        Y = 1j*X@np.diag([1., -1.])
        a, n, gap = .5, 7, .25
        D = np.zeros((2**m, 2**m), complex)
        H = np.zeros_like(D)
        for j in range(m):
            def site(op):
                return np.kron(np.kron(np.eye(2**j), op), np.eye(2**(m-1-j)))
            D += n*np.exp(.3j*j)/(2*a)*site(Y)
            H += gap*site(np.diag([0., 1.]))
        col = (D@H-H@D)[:, 0]
        assert col[0] == 0
        assert abs(np.linalg.norm(col)-gap*n*np.sqrt(m)/(2*a)) < 1e-12


if __name__ == "__main__":
    contacts()
    response()
    gap_test()
    print("Port, finite-count and reference-gap checks passed")
