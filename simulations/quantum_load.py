"""T61. Virial defect, homogeneous quantum boundary charge and bulk suppression."""
import numpy as np
from scipy.linalg import eigh
from scipy.special import eval_genlaguerre, gammaln, roots_genlaguerre

# Two sites joined to each other and to a boundary u. Noncommuting loads.
eye = np.eye(2)
M = [.3*np.diag([0., 1.]), .2*np.array([[1., -1.], [-1., 1.]])]
m, kappa, u = 1., 1., 1.
assert np.linalg.norm(M[0]@M[1]-M[1]@M[0]) > .05


def hermite(n):
    """Unshifted canonical position and kinetic in mass-one oscillator basis."""
    a = np.diag(np.sqrt(np.arange(1, n+1)), 1)
    x, p = (a+a.T)/np.sqrt(2), (a-a.T)/(1j*np.sqrt(2))
    return x[:n,:n], (x@x)[:n,:n], (p@p).real[:n,:n]/(2*m)


def laguerre(n, power, scale):
    """Half-line y=1/x. Exact polynomial quadrature with weight t^(2p-2) exp(-t)."""
    p = power
    t, w = roots_genlaguerre(n+2, 2*p-2)
    idx = np.arange(n)
    norm = np.exp(.5*(gammaln(idx+1)-gammaln(idx+2*p+1)))[:,None]
    poly = norm*eval_genlaguerre(idx[:,None], 2*p, t)*np.sqrt(w)
    deriv = np.zeros_like(poly)
    deriv[1:] = -norm[1:]*eval_genlaguerre(idx[1:,None]-1, 2*p+1, t)*np.sqrt(w)
    dy = (p-.5*t)*poly+t*deriv
    np.testing.assert_allclose((t*poly)@(t*poly).T, np.eye(n), atol=1e-12)
    return scale*(poly*t)@poly.T, scale**2*poly@poly.T, scale**2*(dy@dy.T)/(2*m)


def two_sites(n, canonical, ordering=-2., loaded=True):
    if canonical:
        x, x2, T = hermite(n)
    else:
        power = .5+np.sqrt(ordering+2.25+2*m*kappa)
        x, x2, T = laguerre(n, power, 4.)
        T += (ordering+2)/(2*m)*x2
    I = np.eye(n)

    def at(A, s, load=eye):
        return np.kron(np.kron(A, I) if s == 0 else np.kron(I, A), load)

    mixed = np.kron(np.kron(x, x), eye)
    H = kappa*(u**2*np.eye(2*n*n)-mixed)
    for s in [0, 1]:
        H += at(T+kappa*(x2-u*x), s)+at(x2, s, M[s])*loaded
    E, vec = eigh(H, subset_by_index=[0,0])
    E = E[0]
    v = vec[:,0]

    def avg(A):
        return v@A@v
    flux = kappa*(2*u-avg(at(x, 0)+at(x, 1)))
    kinetic = avg(at(T, 0)+at(T, 1))
    A = np.array([avg(at(x2, s)) for s in [0, 1]])
    C = np.array([avg(mixed + u*at(x, s)) for s in [0, 1]])
    S = A[::-1]+u**2
    Hloc = np.array([avg(at(T, s)+at(x2, s, M[s])*loaded) for s in [0, 1]])
    if not canonical:
        assert np.all(C*C <= 16*m*Hloc*(2*A-2*C+S)+1e-10)
        assert np.all((2+np.sqrt(4/(kappa*m)))*A <= S)
    return np.array([E, u*flux/2, kinetic, 2*E-u*flux-(4*kinetic if canonical else 0), *A])


def single_site():
    # z=1, u=m=kappa=1. Compare independent spectral and quadrature calculations.
    h = .25
    for ordering in [-2.25, -2., 0.]:
        p = .5+np.sqrt(ordering+2.25+m*(kappa+2*h))
        rate = 2*m*kappa*u/p
        x, x2, T = laguerre(36,p,rate)
        H = T+((ordering+2)/(2*m)+h+kappa/2)*x2-kappa*u*x+kappa*u*u/2*np.eye(len(x))
        E, vec = eigh(H,subset_by_index=[0,2])
        pred = kappa*u*u/2-m*(kappa*u)**2/(2*(p+np.arange(3))**2)
        charge = kappa*u/2*(u-(vec*(x@vec)).sum(axis=0))
        print('one site, order, spectral max error, flux max error', ordering,
              max(abs(E-pred)), max(abs(charge-pred)))
        np.testing.assert_allclose(E, pred, rtol=0., atol=1e-9)
        np.testing.assert_allclose(charge, pred, rtol=0., atol=1e-8)


if __name__ == '__main__':
    single_site()
    print('E, u*flux/2, T, virial residual, A1, A2')
    for canonical, order in [(True,-2.), (False,-2.), (False,-2.25)]:
        for n in [8, 12, 16, 20, 24]:
            vals = two_sites(n,canonical,order)
            print('canonical, order, cutoff', canonical, order, n, vals)
            if n == 20:
                previous = vals
        assert abs(vals[3]) < 3e-8 and max(abs(vals-previous)) < 5e-7
        blank = two_sites(24,canonical,order,loaded=False)
        delta = vals-blank
        print('loaded minus blank', delta)
        assert delta[0] > 0. and delta[1] > 0.
        assert abs(delta[3]) < 1e-7
        if canonical:
            assert delta[0]-delta[1] > .03
        else:
            assert abs(delta[0]-delta[1]) < 5e-8

    for distance in [1, 8, 16, 32, 64]:
        ceiling = (1+np.sqrt(2/(6*m*kappa)))**(-distance)
        print('cubic distance and maximum squared field', distance, ceiling)
