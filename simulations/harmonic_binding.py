"""T53. Static scalar response versus comparability of rested quantum alternatives.
Run python check.py harmonic_binding. No sampling or fitted potential.
"""
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import i0e
from scipy.linalg import eigvalsh

a, b = .75, .25
tuned = b*b/a


def grounded(K, k, d):
    # Coherent minimum in a finite box or prescribed finite graph.
    B = K+d*np.diag(k)
    assert eigvalsh(B)[0] > 0
    h = np.linalg.solve(B, k)
    E = a*k.sum()-b*b*(k@h)
    q = k*(1-d*h)
    np.testing.assert_allclose(K@h, q, atol=1e-13, rtol=0)
    np.testing.assert_allclose(E-a*q.sum(), (a*d-b*b)*(k@h), atol=1e-13, rtol=0)
    return E, h


def finite():
    # Same 6-site ring as T52, arbitrary strength, including binding.
    n = 6
    D = np.eye(n)-np.roll(np.eye(n), 1, axis=1)
    K = np.eye(n)+.5*D.T@D
    k = np.array([1., .1, .7, 0., .15, .5])
    E, h = grounded(K, k, tuned)
    psi = 1-tuned*h
    np.testing.assert_allclose(K@(1-psi), tuned*k*psi, atol=1e-13, rtol=0)
    assert abs(E-(a*np.sum(k*psi**2)+b*b*h@K@h)) < 1e-13
    for v, s in zip(np.eye(n), psi):
        r = 1e-4
        slope = (grounded(K, k+r*v, tuned)[0]-grounded(K, k-r*v, tuned)[0])/(2*r)
        assert abs(slope-a*s*s) < 2e-10
    # Finite local Fock truncations on a two-oscillator graph, tensor product.
    K = np.array([[1.5, -.5], [-.5, 1.5]])
    k = np.array([1., .7])
    E, _ = grounded(K, k, tuned)
    errors = []
    for p in (1, 2, 3, 4, 6):
        c = np.diag(np.sqrt(np.arange(1, p+1)), 1)
        ops = [np.kron(c, np.eye(p+1)), np.kron(np.eye(p+1), c)]
        H = a*k.sum()*np.eye((p+1)**2)
        for i in (0, 1):
            H -= b*k[i]*(ops[i]+ops[i].T)
            for j in (0, 1):
                H += (K[i, j]+tuned*k[i]*(i == j))*ops[i].T@ops[j]
        errors.append(float(eigvalsh(H)[0]-E))
    assert all(e > f for e, f in zip(errors, errors[1:]))
    assert -1e-12 < errors[-1] < 1e-10
    print("Occupation limits 1,2,3,4,6. Energy errors", errors)


def greens(gap):
    # Infinite Z^3. G and H=G^2 on the origin and its first neighbor.
    # Do not subtract H00-H01 numerically when gap tends to zero.
    def integrand(s, power):
        t = np.exp(s)
        return t**power*np.exp(-gap*t)*i0e(2*t)**3
    vals = [quad(integrand, -42, np.log(80/gap), args=(p,), epsabs=1e-12,
                 epsrel=1e-11, limit=300) for p in (1, 2)]
    assert all(err < 1e-9*value for value, err in vals)
    g, h = [v for v, _ in vals]
    g1 = g-(1-gap*g)/6
    hdiff = (g-gap*h)/6
    return np.array([[g, g1], [g1, g]]), 2*h-hdiff, hdiff


def matched(gap, d):
    G, hp, hm = greens(gap)
    def branch(x, y):
        k = np.array([x, y])
        q = np.linalg.solve(np.eye(2)+d*np.diag(k)@G, k)
        return a*k.sum()-b*b*(k@G@q), q
    energy, pair = branch(1., 1.)
    single = brentq(lambda s: branch(s, 0.)[0]-energy, 0., 4., xtol=1e-14)
    check, q = branch(single, 0.)
    assert abs(energy-check) < 1e-13
    v = q-pair
    contrast = v.sum()
    loss = b*b*(hp*contrast**2+hm*(v[0]-v[1])**2)/4
    if d == tuned:
        assert abs(contrast) < 1e-12
    return single, contrast, loss


def dimension_control():
    # Gaussian static and cloud radial integrals with an IR cutoff, UV radius 1.
    def integral(p, eps):
        return -np.log(eps) if p == -1 else (1-eps**(p+1))/(p+1)
    for z in (1, 2):
        found = []
        for dim in range(1, 7):
            powers = (dim-3, dim-3-z, dim-1-z)
            for p in powers:
                val = quad(lambda s: np.exp((p+1)*s), np.log(1e-5), 0.)[0]
                np.testing.assert_allclose(val, integral(p, 1e-5), rtol=1e-12, atol=1e-13)
            if powers[0] > -1 and powers[1] <= -1 and powers[2] > -1:
                found.append(dim)
        assert found == ([3] if z == 1 else [3, 4])
        print("Assumed exponent", z, "passing dimensions", found)


def wave_control():
    # Canonical waves. At nonzero d the zero-point term introduces an
    # exact nonlocal Hessian even though the static displacement agrees.
    D = np.eye(8)-np.roll(np.eye(8), 1, axis=1)
    L = .2*np.eye(8)+D.T@D
    w, V = np.linalg.eigh(L)
    G = np.linalg.inv(L)
    ratios = []
    for r in (1, 2, 3, 4):
        p = V[0]*V[r]
        def fun(x):
            return (p@(1/(w+x*x)))**2
        I = quad(fun, 0, np.inf, epsabs=1e-12, epsrel=1e-11)[0]
        def energy(x, y):
            k = np.zeros(8)
            k[0], k[r] = x, y
            return np.sqrt(eigvalsh(L+np.diag(k))).sum()/2
        def diff(h):
            return (energy(h, h)+energy(-h, -h)-energy(h, -h)-energy(-h, h))/(4*h*h)
        np.testing.assert_allclose((4*diff(.002)-diff(.004))/3, -I/(2*np.pi),
                                   rtol=0, atol=1e-9)
        ratios.append(I/G[0, r])
    print("Wave vacuum integral divided by static kernel", np.round(ratios, 7))
    assert min(ratios) > 0 and max(ratios) > 2*min(ratios)


if __name__ == "__main__":
    finite()
    for d in (0., tuned, 2*tuned):
        vals = [matched(gap, d) for gap in (1e-2, 1e-6, 1e-10, 1e-14)]
        print("d", d, "matched single and charge difference at smallest gap", vals[-1][:2],
              "minus log visibility", np.round([v[2] for v in vals], 8))
        if d == tuned:
            assert vals[-1][2] < .01 and abs(vals[-1][2]-vals[-2][2]) < 1e-6
        else:
            assert vals[-1][2] > 4.
    dimension_control()
    wave_control()
