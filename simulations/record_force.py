"""T52. Static interaction and clock beat predicted from two records.
Run python check.py record_force. All finite spin sectors included.
"""
from functools import lru_cache
import numpy as np
from scipy import sparse as sp
from scipy.integrate import quad
from scipy.special import ive

# Spin basis 0=+X, 1=-X. Retain the T51 parameters in the first experiment.
N = 6
ID = sp.eye(2**N, format="csr")
states = np.arange(2**N)


def perm(rows):
    return sp.csr_matrix((np.ones(len(rows)), (rows, states)), shape=ID.shape)


def charge(x):
    return perm(states ^ (1 << x))


def hamiltonian(omega, j):
    H = sp.diags([float(i.bit_count())*omega for i in states], format="csr")
    for x in range(N):
        y = (x+1) % N
        hit = ((states >> x) ^ (states >> y)) & 1
        H += j*(ID-perm(states ^ (hit*((1 << x)+(1 << y)))))
    return H


def test(omega, j, f):
    # A source and a clock held at contacts 0 and 1 on a six-site ring.
    H = hamiltonian(omega, j)
    b = (1-f)/2
    mean = (1+f)/2
    l = (1+f**2)/2
    m = (1-f)**2/4
    # Independent one-defect resolvent from real-space graph Laplacian.
    d = np.eye(N)-np.roll(np.eye(N), 1, axis=1)
    G = np.linalg.inv(omega*np.eye(N)+j*d.T@d)
    flips = 1 << np.arange(N)
    np.testing.assert_allclose(np.linalg.inv(H[flips][:, flips].toarray()), G,
                               atol=1e-13, rtol=0)

    @lru_cache(None)
    def ground(x, y, site=1):
        val, vec = np.linalg.eigh((H-b*(x*charge(0)+y*charge(site))).toarray())
        return val[0]+mean*(x+y), vec[:, 0]

    def clock(x, y):
        a, plus = ground(x, y)
        c, minus = ground(x, -y)
        # Ramsey visibility after tracing the quantum source. The reference
        # transition has gap 2*mean*y and identical load state on both arms.
        return (a-c)/(2*mean*y), abs(plus@minus)

    def measure(h):
        r, contrast = clock(h, h)
        assert .99 < contrast <= 1+1e-12
        cross = (ground(h, h)[0]-ground(h, -h)[0]-ground(-h, h)[0]+ground(-h, -h)[0])/(4*h*h)
        return np.array([cross, (r-1)/h])
    a, c = measure(.02), measure(.01)
    result = (4*c-a)/3
    expected = -2*m*G[0, 1]*np.array([1., 2/(1+l-2*m)])
    np.testing.assert_allclose(result, expected, atol=3e-9, rtol=0)
    if b:
        def connected(x, y, r):
            return ground(x, y, r)[0]-ground(x, 0, r)[0]-ground(0, y, r)[0]+ground(0, 0, r)[0]
        v = [connected(.2, .2, r) for r in (1, 2, 3)]
        assert v[0] < v[1] < v[2] < 0 < connected(.2, -.2, 1)
        assert clock(.2, .2)[0] < 1 < clock(-.2, .2)[0]
        print("Finite interaction energies", v, "clock ratio, visibility", clock(.2, .2))
    print(f"gap={omega} exchange={j} f={f}: energy and relative clock derivatives", result)


def cubic():
    # Probe a three-contact odd contrast, then change one diagonal coupling.
    from itertools import product
    H = hamiltonian(1., .5)
    a, b = .75, .25
    places = (0, 1, 3)
    bits = 1 << np.arange(N)
    G = np.linalg.inv(H[bits][:, bits].toarray())
    x, y, z = places
    pair = G[x, y]*G[x, z]+G[x, y]*G[y, z]+G[x, z]*G[y, z]
    for d in (0., b*b/a, 2*b*b/a):
        vertices = [-b*charge(i)+d*sp.diags((states >> i) & 1, dtype=float)
                    for i in places]
        def measure(h):
            out = 0.
            for signs in product((-1, 1), repeat=3):
                V = sum(w*v for w, v in zip(signs, vertices))
                ground = np.linalg.eigvalsh((H+h*V).toarray())[0]
                out += np.prod(signs)*ground
            return out/(8*h**3)
        obs = (4*measure(.02)-measure(.04))/3
        assert abs(obs-2*b*b*d*pair) < 1e-9
        print("diagonal response", d, "three-contact coefficient", obs)
    # Far-pair part only, after dropping the term with two far propagators.
    d = b*b/a
    assert abs(4*b*b*d - (2*b*b/a**2)*a*(2*b*b)) < 1e-15


def infinite(r, gap):
    # Axis on infinite cubic graph, J=1. Exact heat kernel; remove the
    # large-time square-root tail by t=(1-x)^2/x^2. No finite box zero mode.
    def kernel(x):
        t = ((1-x)/x)**2
        if gap*t > 60:  # omitted tail <= exp(-60)/gap when gap is positive
            return 0.
        return (2*(1-x)/x**3*np.exp(-gap*t)*ive(r, 2*t)*ive(0, 2*t)**2)
    g, err = quad(kernel, 0, 1, epsabs=1e-13, epsrel=1e-11, limit=250)
    assert err < 2e-12 and g > 0
    return 4*np.pi*r*g


if __name__ == "__main__":
    cubic()
    for args in [(12., .25, .5), (1., .5, .5), (1., .5, 1.)]:
        test(*args)
    for gap in (0., .01):
        ratios = [infinite(r, gap) for r in (5, 10, 20, 40, 80)]
        print("gap", gap, "4 pi r G(r) at J=1", np.round(ratios, 8))
        if gap == 0:
            assert abs(ratios[-1]-1) < .0001
        else:
            assert ratios[-1] < .001
