"""T56. Local kinetic and bond response and the separated vacuum Hessian.
Run python check.py wave_kinetic. Deterministic finite and bulk calculations.
"""
import numpy as np
from scipy.integrate import quad
from scipy.linalg import eigh, eigvalsh
from scipy.special import roots_legendre


def finite():
    # Complete pair-creation sum against the trace-log and direct mode energies.
    n = 12
    eye = np.eye(n)

    def E(i):
        return np.outer(eye[i], eye[i])

    D = eye - np.roll(eye, -1, axis=1)
    L = .25*eye + D.T@D
    values, U = eigh(L)
    w = np.sqrt(values)
    norm = np.sqrt(np.outer(w, w))
    bonds = [np.outer(row, row) for row in D]

    def local(i):
        return (.8*E(i), E(i) + .4*(bonds[i-1] + bonds[i]))

    def basis(i):
        # Infinitesimal site squeeze. The second derivative across distant sites is zero.
        return -2*E(i), E(i)@L + L@E(i)

    def amplitude(P, V):
        return (U.T@V@U)/norm - (U.T@P@U)*norm

    np.testing.assert_allclose(amplitude(eye, L), 0., atol=2e-13)
    for vertex in (local, basis):
        P, V = vertex(0)
        result = []
        for r in (3, 4, 5, 6):
            R, T = vertex(r)
            pair = -np.sum(amplitude(P, V)*amplitude(R, T)/np.add.outer(w, w))/4

            def integrand(nu):
                g = (U/(values+nu**2))@U.T
                return np.trace((V-nu**2*P)@g@(T-nu**2*R)@g)

            value, err = quad(integrand, 0, np.inf, epsabs=2e-13, epsrel=1e-11)
            assert err < 1e-11
            np.testing.assert_allclose(-value/(2*np.pi), pair, atol=1e-13, rtol=0)

            def vacuum(x, y):
                B = eye + x*P + y*R
                C = np.linalg.cholesky(B)
                lam = eigvalsh(C.T@(L + x*V + y*T)@C)
                assert lam[0] > 0
                return np.sqrt(lam).sum()/2

            def mixed(h):
                return (vacuum(h, h)+vacuum(-h, -h)-vacuum(h, -h)-vacuum(-h, h))/(4*h*h)
            richardson = (4*mixed(.004)-mixed(.008))/3
            np.testing.assert_allclose(richardson, pair, atol=1e-9, rtol=0)
            result.append(pair)
        print(vertex.__name__, 'W_ij', np.array(result))
        if vertex == basis:
            assert max(map(abs, result)) < 2e-13
        else:
            assert max(result) < 0


def rule(n, upper):
    # Quadratic change of variable resolves the origin in the massless kernel.
    x, w = roots_legendre(n)
    u = (x+1)/2
    return upper*u*u, upper*u*w


def bulk(r, n, cutoff):
    # Infinite Z^3, J=1. Axial Fourier transfer. All six bonds participate.
    y, wt = rule(n, min(cutoff, r*np.pi))
    theta = y/r
    c = np.cos(theta)
    s = 4*np.sin(theta/2)**2
    # Offsets 0, ±e_x, ±e_y, ±e_z. Fourier reflection cancels all sine terms.
    offset = np.vstack([np.zeros(3, dtype=int), np.eye(3, dtype=int), -np.eye(3, dtype=int)])
    delta = offset[None, :, :] - offset[:, None, :]
    dx, dy, dz = np.moveaxis(delta, -1, 0)
    cosines = np.stack([np.ones_like(c), c, np.cos(2*theta)])
    tangential = np.array([np.outer(cosines[j], cosines[k])
                           for j in range(3) for k in range(3)])
    points, weights = rule(n, cutoff)
    scale = np.outer(wt, wt)/(2*np.pi**2*r)
    e = np.eye(7)
    site = np.outer(e[0], e[0])
    B = (e[0]-e[1:]).T@(e[0]-e[1:])
    total = np.zeros(3)
    for u, weight in zip(points, weights):
        nu = u/r
        kappa = 2*np.arcsinh(.5*np.sqrt(np.add.outer(s, s)+nu**2))
        # g[a,b]=r G_nu(r e_x + offset_b - offset_a)
        axial = scale*np.exp(-r*kappa)/np.sinh(kappa)
        shifts = np.array([axial*np.exp(-j*kappa) for j in range(-2, 3)])
        moments = shifts.reshape(5, -1)@tangential.reshape(9, -1).T
        g = moments[2+dx, 3*abs(dy)+abs(dz)]
        # d=1, with or without kinetic and bond response. Third is derivative only.
        H = .4*B - .8*nu**2*site
        for i, A in enumerate((site, site+H, H)):
            total[i] += weight*np.trace(A@g@A@g.T)
    # -64 pi^3 r^3 W_ij
    return 32*np.pi**2*total


def anisotropic(r):
    # w_i is a single site shifted two units along one preferred direction.
    y, wt = rule(64, min(48., r*np.pi))
    theta = y/r
    s = 4*np.sin(theta/2)**2
    kappa = 2*np.arcsinh(.5*np.sqrt(np.add.outer(s, s)))
    kernel = r*np.outer(wt, wt)*np.exp(-r*kappa)/(2*np.pi**2*np.sinh(kappa))
    parallel = 4*np.sinh(kappa)**2
    transverse = -4*np.sin(theta)**2
    mean = (parallel + np.add.outer(transverse, transverse))/3
    return np.array([(kernel*x).sum() for x in (parallel, transverse, mean)])


def dimensions():
    def diagonal(gap):
        def integrate(theta):
            m = gap+4*np.sin(theta/2)**2
            return 1/np.sqrt(m*(m+4))
        return quad(integrate, 0., np.pi, epsabs=1e-11, epsrel=1e-11)[0]/np.pi

    slope = 4*np.pi*(diagonal(1e-8)-diagonal(1e-6))/np.log(100)
    print('2D scaled static log slope', slope)
    assert abs(slope-1) < 1e-5

    # In 4D the scaled point potential coefficient has limit 3/(1024 pi^3).
    r = 32
    for n, upper in ((32, 32.), (48, 48.)):
        p, weights = rule(n, upper)
        s = 4*np.sin(p/(2*r))**2
        lamb = np.add.outer(np.add.outer(s, s), s)
        wt = np.multiply.outer(np.outer(weights, weights), weights)/(2*r*np.pi**3)
        answer = 0.
        for u, weight in zip(p, weights):
            kappa = 2*np.arcsinh(.5*np.sqrt(lamb+(u/r)**2))
            scaled_green = np.sum(wt*np.exp(-r*kappa)/np.sinh(kappa))
            answer += weight*scaled_green**2
        normalized = answer*(512*np.pi**2/3)
        print('4D scaled vacuum', normalized)
        assert abs(normalized-1.) < .01


if __name__ == '__main__':
    finite()
    rows = []
    for r in (8, 16, 32, 64):
        a = bulk(r, 40, 32)
        b = bulk(r, 64, 48)
        print('r', r, 'scaled vacuum', b, 'grid change', np.max(np.abs(a-b)))
        rows.append(b)
        np.testing.assert_allclose(a, b, atol=3e-6, rtol=0)
    table = np.array(rows)
    assert np.all(np.diff(abs(table[:, :2]-1.), axis=0) < 0)
    assert np.max(abs(table[-1, :2]-1.)) < .002
    assert np.all(np.abs(table[1:, 2]) < np.abs(table[:-1, 2])/10)
    axes = np.array([anisotropic(r) for r in (8, 16, 32, 64)])
    print('scaled parallel, transverse, mean', axes)
    assert np.all(np.diff(abs(axes[:, -1])) < 0)
    np.testing.assert_allclose(axes[-1], [2/np.pi, -1/np.pi, 0.], atol=.002, rtol=0)
    dimensions()
