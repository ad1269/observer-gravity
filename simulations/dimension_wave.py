"""T66. Static response versus free dispersion on Dirichlet lattices.

Run python3 check.py dimension_wave. Unit source at the origin.
Rows in each table are d=1..5. Columns correspond to spring energy,
negative log ground-state overlap for z=1, and the same for z=2.
"""
from math import gamma

import numpy as np
from scipy.special import ive, roots_legendre


POWERS = np.array([1., 1.5, 2.])
DIMENSIONS = np.arange(1, 6)
SCALES = np.array([.5, .25, .25]) / [gamma(p) for p in POWERS]


def quadrature(order, lo, hi):
    """Nodes t and quadrature weights ds for s=log(t), panel width <= 3."""
    x, w = roots_legendre(order)
    panels = int(np.ceil((hi - lo) / 3))
    h = (hi - lo) / panels
    s = lo + h * (np.arange(panels)[:, None] + (x+1)/2)
    return np.exp(s.ravel()), np.tile(w*h/2, panels)


def heat1d(t, max_site):
    """Infinite line kernel exp(-2t) I_n(2t) at n=0..max_site."""
    n = np.arange(max_site+1, dtype=float)
    out = np.empty((len(t), len(n)))
    small = t < 1.e8
    out[small] = ive(n, 2*t[small, None])
    # Fixed-order large-argument expansion. Here n^2/(4t) < .043.
    x = t[~small, None]
    a = 1.
    series = 1.
    for k in range(1, 8):
        a = a * ((2*k-1)**2 - 4*n*n)/(16*k*x)
        series = series + a
    out[~small] = series/np.sqrt(4*np.pi*x)
    assert np.all(np.isfinite(out)) and np.min(out) >= 0
    return out


def moments(t, w, heat):
    # Integral of t^(p-1) times heat^d, including dt = t ds.
    return (heat[:, None]**DIMENSIONS).T @ (t[:, None]**POWERS * w[:, None]) * SCALES


def box(N, order):
    # Side 2N-1. Only the N odd Dirichlet modes have weight at the center.
    lam = 4*np.sin(np.pi*np.arange(1, 2*N, 2)/(4*N))**2
    t, w = quadrature(order, -48., np.log(100/lam[0]))
    heat = np.exp(-t[:, None]*lam).mean(axis=1)
    return moments(t, w, heat)


def direct(N):
    """Small independent check using all sine modes and explicit d-fold sums."""
    j = np.arange(1, 2*N)
    lam = 4*np.sin(np.pi*j/(4*N))**2
    w = np.sin(np.pi*j/2)**2/N
    x = np.array([0.])
    b = np.array([1.])
    rows = []
    for _ in DIMENSIONS:
        x = np.add.outer(x, lam).ravel()
        b = np.multiply.outer(b, w).ravel()
        rows.append((b @ (x[:, None]**(-POWERS))) * [.5, .25, .25])
    return np.array(rows)


def size_tests():
    np.testing.assert_allclose(box(3, 24), direct(3), atol=1.e-12, rtol=1.e-12)
    sizes = (64, 256, 1024, 2048, 4096)
    data = np.array([box(N, 24) for N in sizes])
    coarse = np.array([box(N, 16) for N in sizes])
    print("Dirichlet maximum fractional quadrature change", np.max(abs(data/coarse-1)))
    np.testing.assert_allclose(data, coarse, atol=1.e-13, rtol=1.e-10)
    for N, y in zip(sizes, data):
        print("N = L+1", N, "energy, z1, z2", y, sep="\n")
        # Exact one-dimensional diagonal Green value on the finite path.
        assert abs(y[0, 0] - N/4) < 1.e-9
    powers = 2*POWERS - DIMENSIONS[:, None]
    exponent = np.log2(data[-1]/data[-2])
    print("Divergent powers, estimate and prediction", exponent[powers > 0], powers[powers > 0])
    np.testing.assert_allclose(exponent[powers > 0], powers[powers > 0], atol=2.e-4, rtol=0.)
    slope = ((data[-1]-data[-2])/np.log(2))[powers == 0]
    expected = 2*SCALES/(4*np.pi)**POWERS
    print("Critical log slopes, estimate and prediction", slope, expected)
    np.testing.assert_allclose(slope, expected, atol=0., rtol=2.e-6)
    t, w = quadrature(24, -48., 84.)
    infinite = moments(t, w, heat1d(t, 0)[:, 0])
    converges = powers < 0
    print("Convergent infinite values", infinite[converges])
    print("Largest-box shortfalls", (infinite-data[-1])[converges])
    assert abs(infinite[2, 0] - .25273100985866/2) < 1.e-12
    assert np.min((infinite-data[-1])[converges]) > -1.e-12
    np.testing.assert_allclose(data[-1][converges], infinite[converges], rtol=.001, atol=0.)


def shell_moments(order, radii):
    # B_R=R times a normalized product-weight average on [R,2R)^3.
    t, w = quadrature(order, -72., 84.)
    heat = heat1d(t, 2*max(radii)-1)
    mu = np.empty(len(radii))
    covariance = np.empty((len(radii), len(radii)))
    weights = []
    for i, R in enumerate(radii):
        s = (np.arange(R)+.5)/R
        weight = np.exp(-1/(s*(1-s)))
        weight /= weight.sum()
        weights.append(weight)
        mu[i] = R*((w*t) @ (heat[:, R:2*R] @ weight)**3)
        for j in range(i+1):
            S = radii[j]
            # The separation x-y runs from R-2S+1 through 2R-S-1.
            shifts = np.arange(R-2*S+1, 2*R-S)
            pairs = np.convolve(weight, weights[j][::-1])
            avg = heat[:, abs(shifts)] @ pairs
            covariance[i,j] = covariance[j,i] = (
                R*S*((w*np.sqrt(t)) @ avg**3)/(2*np.sqrt(np.pi)))
    return mu, covariance


def shell_tests():
    radii = 2**np.arange(1, 12)
    mu, cov = shell_moments(16, radii)
    mu2, cov2 = shell_moments(12, radii)
    print("Shell quadrature changes", max(abs(mu-mu2)), np.max(abs(cov-cov2)))
    np.testing.assert_allclose(mu, mu2, atol=1.e-8, rtol=0.)
    np.testing.assert_allclose(cov, cov2, atol=1.e-8, rtol=0.)
    assert np.linalg.eigvalsh(cov).min() > 0
    print("J, R_max, single mean and variance, mean and variance of average, J Var")
    scaled = []
    for j in range(1, len(radii)+1):
        var = cov[:j,:j].sum()/j**2
        scaled.append(j*var)
        print(j, radii[j-1], mu[j-1], cov[j-1,j-1], mu[:j].mean(), var, j*var)
    print("Cov(B_R, B_S) on largest shell", cov[-1])
    print("Cov(B_R, B_S) times R/S", cov[-1]*radii[-1]/radii)
    assert .02 < mu.min() < mu.max() < .04
    assert .57 < min(scaled[5:]) <= max(scaled[5:]) < .61
    assert .62 < cov[-1,-1] < .63
    # Cross-covariances are nonzero and bounded by a multiple of S/R.
    scaled_cross = cov[-1,:-1]*radii[-1]/radii[:-1]
    assert .003 < scaled_cross.min() <= scaled_cross.max() < .016


if __name__ == '__main__':
    np.set_printoptions(precision=11)
    size_tests()
    shell_tests()
