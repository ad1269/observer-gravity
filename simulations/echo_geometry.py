"""T36. Clock-free comparisons in a common affine patch.

Run python check.py echo_geometry. Products on rational cones are exact.
Floating calculations test shape control, not all possible observer triples.
"""
from fractions import Fraction as F
from itertools import product
from math import cos, pi

import numpy as np
from scipy.spatial import ConvexHull


def mixed():
    # Compare p_a q_b with p_b q_a using only one emitter.
    grid = [(l, r) for l in range(-8, -1) for r in range(2, 9)]

    def residual(A, B, z):
        def P(pair, x):
            l, r = pair
            return (r-x)*(x-l)
        return P(A, 0)*P(B, z)-P(B, 0)*P(A, z)

    pairs = [(a, b) for a, b in product(grid, repeat=2) if residual(a, b, 1) == 0]
    assert sum(residual(a, b, -1) == 0 for a, b in pairs) == len(grid)
    assert residual((-2, 2), (-8, 3), -1) == 40
    print("ordered interval pairs", len(grid)**2, "one two-way test", len(pairs),
          "both", len(grid))


def polytope():
    # Fastest routes on a square grid with independent simultaneous steps.
    # u=(0,0), v=(1/2,0), w=(1/2,1/2) lie in half the velocity body.
    o, v, w = (F(0), F(0)), (F(1, 2), F(0)), (F(1, 2), F(1, 2))

    def m(x, y):
        return max((1-s*i)/(1-s*j) for i, j in zip(x, y) for s in (1, -1))

    def tour(x, y, z):
        age = F(4)
        for a, b in ((x, y), (y, z), (z, x)):
            arrival = age*m(a, b)
            # Check on the integer grid directly, including no earlier catch.
            def feasible(t):
                return max(abs(t*j-age*i) for i, j in zip(a, b)) <= t-age
            assert arrival.denominator == 1 and feasible(arrival)
            assert not feasible(arrival-1)
            age = arrival
        return age
    times = tour(o, v, w), tour(o, w, v)
    print("square grid ages from launch at 4", *times)
    assert times == (F(24), F(18))


def gauge(points, normals):
    # Each row is the dual support point of a facet, normalized to unit offset.
    return 1-points @ normals.T


def circulation(points, normals):
    # m(x,y) = max_i (1-n_i·x)/(1-n_i·y), computed in small batches.
    vals = gauge(points, normals)
    assert vals.min() > .48
    origin = np.ones(len(normals))
    logh = np.log(vals.max(axis=1)*vals.min(axis=1))
    assert np.allclose(vals[0], origin)
    j = np.arange(1, len(vals), 2)
    ratios = vals[j] / vals[j+1]
    return np.log(ratios.max(axis=1)*ratios.min(axis=1))-logh[j]+logh[j+1]


def directions():
    # Compare facet midpoints to neighbor vertices and test the upper bound.
    for N in (6, 12, 24, 48):
        angles = 2*pi*np.arange(N)/N
        cloud = np.column_stack([np.cos(angles), np.sin(angles)])
        hull = ConvexHull(cloud)
        normals = -hull.equations[:, :-1]/hull.equations[:, -1:]
        rho = cos(pi/N)
        rows = [np.zeros(2)]
        for a, b in hull.simplices:
            rows.extend([(cloud[a]+cloud[b])/4, cloud[a]/2])
        err = max(abs(circulation(np.array(rows), normals)))
        assert err <= 4*(1-rho)+1.e-12
        assert err >= (np.linalg.norm(cloud[0]-cloud[1])/4)**2-1.e-12
        print("polygon", N, "witness %.8g N^2 times witness %.7g" % (err, N*N*err))

    # Rational 3D velocity menu, by rounding directions on the six cube faces.
    for n in (2, 4, 8):
        step = 8*n*n
        cloud = []
        for i, j in product(range(-n, n+1), repeat=2):
            p = np.array([n, i, j])
            a = np.rint(step*p/np.linalg.norm(p)).astype(int)
            cloud.extend(sign*np.roll(a, k) for k in range(3) for sign in (-1, 1))
        cloud = np.unique(cloud, axis=0)/step
        hull = ConvexHull(cloud)
        normals = -hull.equations[:, :-1]/hull.equations[:, -1:]
        outer = np.linalg.norm(cloud, axis=1).max()
        inner = 1/np.linalg.norm(normals, axis=1).max()
        rho = inner/outer
        rows = [np.zeros(3)]
        for a, b, c in hull.simplices:
            for i, j in ((a, b), (b, c), (c, a)):
                rows.extend([(cloud[i]+cloud[j])/4, cloud[i]/2])
        # Memory scales as the product of sample and facet counts.
        score = 0.
        for i in range(1, len(rows), 256):
            sub = np.array(rows[:1]+rows[i:i+256])
            score = max(score, np.max(abs(circulation(sub, normals))))
        count = len(hull.vertices)
        assert rho >= 1-.5/n**2
        assert 1/(2*(2*count-4)) <= score <= 4*(1-rho)+1.e-11
        print("3D vertices", count, "in/out %.6f witness %.6g N times witness %.6g"
              % (rho, score, count*score))


def quadratic():
    # A tilted anisotropic cone with Q(1,v)=1+b·v-vᵀA v.
    A = np.array([[1., .25, 0.], [.25, 1.5, .125], [0., .125, 2.]])
    b = np.array([.125, -.125, .25])
    G = np.block([[np.ones((1, 1)), b[None, :]/2],
                  [b[:, None]/2, -A]])
    coords = np.array(list(product((-.2, 0., .2), repeat=3)))
    rays = np.column_stack([np.ones(len(coords)), coords])
    bilinear = rays @ G @ rays.T
    h = np.diag(bilinear)
    disc = bilinear**2-np.outer(h, h)
    np.fill_diagonal(disc, 0.)
    m = (bilinear+np.sqrt(disc))/h[None, :]
    assert np.allclose(m/m.T, h[:, None]/h[None, :], rtol=0, atol=2e-14)
    # Independent clock units alter one-way factors but cancel in cycles.
    units = np.arange(1, len(coords)+1)
    raw = m*units[None, :]/units[:, None]
    a = np.log(raw/raw.T)
    assert np.max(abs(a[:, :, None]+a[None, :, :]-a[:, None, :])) < 5.e-14
    # Recover the metric using two-way factors alone, up to scale and basis.
    s = np.sqrt(raw*raw.T)
    gram = (s+1/s)/2
    assert np.max(abs(gram-bilinear/np.sqrt(np.outer(h, h)))) < 2.e-14
    eig = np.linalg.eigvalsh(gram)
    assert (sum(eig > 1.e-10), sum(eig < -1.e-10)) == (1, 3)
    print("27 observers, two-way Gram eigenvalues above tolerance", eig[abs(eig) > 1.e-10])


if __name__ == "__main__":
    mixed()
    polytope()
    directions()
    quadratic()
