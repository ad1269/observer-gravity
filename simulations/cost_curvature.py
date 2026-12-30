"""T20. Six marked ports, optical curvature, conversion bias and static response."""
from itertools import combinations
from math import asinh, asin, sqrt

import numpy as np
from scipy.sparse import coo_matrix, bmat, eye
from scipy.sparse.csgraph import dijkstra
import sympy as sy


def certificates():
    # Trapezoid average of t(1-t) on the straight polygon. End terms vanish.
    m, j = sy.symbols('m j', integer=True, positive=True)
    a, b, r, L, c = sy.symbols('a b r L c', real=True)
    t = j / m
    avg = sy.simplify(sy.summation(t*(1-t), (j, 1, m-1)) / m)
    assert sy.simplify(avg - (1 - 1/m**2)/6) == 0
    # Each pair has chart distance L, common chart radius r.
    d = L/a - b*L*(r**2 - L**2*avg)/a**2 + c*r**3
    D = 2*d.subs(L, 2*r)**2 - 4*d.subs(L, sy.sqrt(2)*r)**2
    leading = sy.expand(D).coeff(r, 4)*3*a**4/4
    assert sy.simplify(leading - 4*a*b*(1 - 1/m**2) + 6*(sy.sqrt(2)-1)*c*a**3) == 0
    # For f = -log q, K_ij = q (q_ii + q_jj) - |grad q|^2.
    x = sy.symbols('x:3')
    q = a + b*sum(z*z for z in x)
    for i, j in combinations(x, 2):
        assert sy.expand(q*(q.diff(i, 2) + q.diff(j, 2)) -
                         sum(q.diff(z)**2 for z in x)) == 4*a*b
    print("Exact sectional, subdivision and conversion coefficients verified.")


def stencil(m):
    """Straight subdivisions only, fixed before loading. Merge the central vertex."""
    ports = np.vstack([np.eye(3), -np.eye(3)]).astype(int) * m
    ids = {tuple(v): i for i, v in enumerate(ports)}
    links = []
    for i, j in combinations(range(6), 2):
        u = i
        for k in range(1, m+1):
            coords = tuple((ports[i]*(m-k) + ports[j]*k)//m)
            v = ids.setdefault(coords, len(ids))
            links.append((u, v))
            u = v
    return np.array(list(ids)) / m, np.array(links).T


def layer(pos, edges, a, b):
    i, j = edges
    q = a + b*np.sum(pos**2, axis=1)
    assert q.min() > 0
    w = np.linalg.norm(pos[i]-pos[j], axis=1) / np.sqrt(q[i]*q[j])
    g = coo_matrix((w, (i, j)), shape=(len(q), len(q))).tocsr()
    return g + g.T


def estimate(d):
    # T05 on the three planes, actual half diagonal for normalization.
    result = []
    for i, j in combinations(range(3), 2):
        cycle = [i, j, i+3, j+3]
        diag = [d[i, i+3], d[j, j+3]]
        sides = [d[v, cycle[k-1]] for k, v in enumerate(cycle)]
        D = sum(x*x for x in diag) - sum(x*x for x in sides)
        result.append(3*D / (4*(sum(diag)/4)**4))
    assert np.ptp(result) < 1e-8
    return np.mean(result)


def exact_distance(L, r, a, b):
    chord = L / (a+b*r*r)
    K = 4*a*b
    if K == 0:
        return chord
    g = sqrt(abs(K))/2
    return (asin if K > 0 else asinh)(g*chord) / g


def distances(g):
    return dijkstra(g, indices=np.arange(6))[:, :6]


def check_stencil():
    fast, slow = (1.25, -0.25), (0.75, 0.25)
    print("m     r          fast       slow       switch r^3    switch r^4    max distance error/r^3")
    for m in (1, 4, 8, 16, 32, 64, 128):
        r = min(0.25, 1/m)
        nodes, edges = stencil(m)
        pos = nodes*r
        g, h = [layer(pos, edges, *p) for p in (fast, slow)]
        d, e = distances(g), distances(h)
        assert abs(estimate(distances(layer(pos, edges, 1., 0.)))) < 1e-8
        assert abs(estimate(distances(layer(pos, edges, fast[0], 0.)))) < 1e-8
        err = 0.
        for mat, (a, b) in ((d, fast), (e, slow)):
            for i, j in combinations(range(6), 2):
                L = np.linalg.norm(pos[i]-pos[j])
                err = max(err, abs(mat[i, j] - exact_distance(L, r, a, b)))
            assert abs(estimate(mat) - 4*a*b*(1-1/m**2)) < 3*r**2 + 1e-8
        # Two connected layers. Launch slow, accept either output.
        def switched(c):
            hop = c*eye(len(nodes), format="csr")
            graph = bmat([[h, hop], [hop, g]], format="csr")
            out = dijkstra(graph, indices=np.arange(6))
            best = np.minimum(out[:, :6], out[:, len(nodes):len(nodes)+6])
            assert np.max(abs(best - np.minimum(e, c+d))) < 1e-12
            return estimate(best)
        s3, s4 = switched(r**3), switched(r**4)
        assert abs(switched(1.) - estimate(e)) < 1e-8
        print(f"{m:3d} {r:9.6f} {estimate(d):11.6f} {estimate(e):10.6f}"
              f" {s3:14.6f} {s4:14.6f} {err/r**3:18.8f}")
        if m > 1:
            assert err/r**3 < 2*(r**2 + 1/m**2)
            bias = 6*(sqrt(2)-1)*fast[0]**3
            assert abs(s3 - estimate(d) + bias) < 20*r**2
            assert abs(s4 - estimate(d) + r*bias) < 20*r**2


def response():
    # One shared zero-mass projection, different massive couplings.
    v = np.array([[1., 1.], [1., -2.]])
    broken = np.array([[1., 2.], [1., -2.]])
    gapped = np.diag([0.25, 1.])
    mass = np.diag([0., 1.])
    def gain(k, v, mass):
        return 2*k*k * v.T @ np.linalg.solve(k*k*np.eye(2) + mass, v)
    print("k       shared max error    split max-min    screened max abs")
    for k in (0.5, 0.125, 0.03125, 0.0078125, 0.001953125):
        g, s, t = gain(k, v, mass), gain(k, broken, mass), gain(k, v, gapped)
        assert np.max(abs(g - 2)) <= 8*k*k
        assert abs(np.ptp(s) - 6) <= 16*k*k
        assert np.max(abs(t)) <= 16*k*k
        print(f"{k:.7f} {np.max(abs(g-2)):15.8f} {np.ptp(s):16.8f} {np.max(abs(t)):19.8f}")


if __name__ == "__main__":
    certificates()
    check_stencil()
    response()
