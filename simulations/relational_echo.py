"""T45 and T46. Unscheduled local records and the Hamiltonian on legal cuts.

Run python check.py relational_echo. Entries compressed by the exact history
isometry, not by postselecting an update order. No sampling or fitted times.
"""
from collections import Counter, deque
from fractions import Fraction
from itertools import combinations, product
from math import factorial
import numpy as np
from scipy.linalg import eigh
from scipy.sparse import csr_matrix
from scipy.sparse.linalg import expm_multiply

X = slice(0, 2)
Y = slice(2, 6)
Z = slice(6, 10)
IDLE = (0,)*10
TOL = 3e-10


def graph(n, pairs):
    adj = [set() for _ in range(n)]
    for i, j in pairs:
        adj[i].add(j)
        adj[j].add(i)
    return tuple(tuple(sorted(row)) for row in adj)


def chart(adj, a):
    dist = [-1]*len(adj)
    paths = [0]*len(adj)
    dist[a], paths[a] = 0, 1
    queue = deque([a])
    while queue:
        i = queue.popleft()
        for j in adj[i]:
            if dist[j] < 0:
                dist[j] = dist[i]+1
                queue.append(j)
            if dist[j] == dist[i]+1:
                paths[j] += paths[i]
    return dist, paths


def initial(n, a, u):
    pulse = tuple(int(i == u) for i in range(10))
    return tuple((IDLE, pulse if i == a else IDLE, ()) for i in range(n))


def force(incoming, here, at_a, at_b, v, modulus):
    # modulus=None: OR of contacts and injection, XOR into previous value.
    # Otherwise use the linear recurrence mod m, keeping all ten channels.
    vals = [sum(row[j] for row in incoming) for j in range(10)]
    if at_b:
        for u in (0, 1):
            vals[2+2*u+v] += here[u]
    if at_a:
        for j in range(4):
            vals[6+j] += here[2+j]
    return tuple(int(x > 0) for x in vals) if modulus is None else tuple(vals)


def advance(h, data, i, adj, a, b, v, modulus=None):
    """h selects a blank log slot. Append is the restriction of adding to it."""
    assert all(h[i] <= h[j] <= h[i]+1 for j in adj[i])
    old, here, logs = data[i]
    incoming = [data[j][1-(h[j]-h[i])] for j in adj[i]]
    src = force(incoming, here, i == a, i == b, v, modulus)
    m = modulus or 2
    nxt = tuple((x-y) % m for x, y in zip(src, old))
    assert tuple((x-y) % m for x, y in zip(src, nxt)) == old
    if i == a or i == b:
        assert len(logs) == h[i]
        logs += (here[X]+(here[Y] if i == a else here[Z]),)
    return (here, nxt, logs)


def update(h, data, i, *rule):
    out = advance(h, data, i, *rule)
    return h[:i]+(h[i]+1,)+h[i+1:], data[:i]+(out,)+data[i+1:]


def first(log, part):
    return next(((i, row[part]) for i, row in enumerate(log) if any(row[part])), None)


def decode(data, a, b, u, v, d, counts=(1, 1, 1)):
    la, lb = data[a][2], data[b][2]
    send, receive = first(la, X), first(lb, X)
    reply, ack = first(la, slice(2, 6)), first(lb, slice(2, 6))
    one = lambda size, ix, w: tuple(w if j == ix else 0 for j in range(size))
    assert send == (0, one(2, u, 1)) and receive == (d, one(2, u, counts[0]))
    assert reply == (2*d+1, one(4, 2*u+v, counts[1]))
    assert ack == (3*d+2, one(4, 2*u+v, counts[2]))
    assert (reply[0]-send[0]-1)//2 == (ack[0]-receive[0]-2)//2 == d


def run(adj, a, b, u, v, L, modulus=None):
    h, data = (0,)*len(adj), initial(len(adj), a, u)
    for t in range(L):
        data = tuple(advance(h, data, i, adj, a, b, v, modulus) for i in range(len(adj)))
        h = (t+1,)*len(adj)
    return data


def exhaustive():
    count = pairs = 0
    for n in range(2, 6):
        edges = list(combinations(range(n), 2))
        for mask in range(1 << len(edges)):
            adj = graph(n, [e for j, e in enumerate(edges) if mask >> j & 1])
            if -1 in chart(adj, 0)[0]:
                continue
            count += 1
            # Both orientations by relabeling. Vary all payloads in cut tests.
            for a, b in combinations(range(n), 2):
                pairs += 1
                ds, ns = chart(adj, a)
                d, N = ds[b], ns[b]
                decode(run(adj, a, b, 1, 0, 3*n), a, b, 1, 0, d)
                decode(run(adj, a, b, 1, 0, 3*n, 2**(3*n)), a, b, 1, 0, d, (N, N*N, N**3))
    assert count == 771
    square = graph(4, [(0, 1), (1, 2), (2, 3), (3, 0)])
    fail = run(square, 0, 2, 1, 1, 12, 2)
    assert first(fail[2][2], X) is None
    # Disable one relay while keeping the same contact graph and A pulse.
    silent = run(square, 0, -1, 1, 1, 12)
    assert first(silent[0][2], slice(2, 6)) is None
    print(f"{count} connected labelled graphs, {pairs} pairs per rule. Linear mod 2 fails on C4.")


def cut_graph(adj, L, a=0, b=None, payload=(0, 0), verify=True):
    n = len(adj)
    b = n-1 if b is None else b
    u, v = payload
    d = chart(adj, a)[0][b]
    root = (0,)*n
    hs, ix = [root], {root: 0}
    states = [initial(n, a, u)]
    edges = []
    for k, h in enumerate(hs):
        for i in range(n):
            if h[i] == L or any(h[i] > h[j] for j in adj[i]):
                continue
            if verify:
                dest, y = update(h, states[k], i, adj, a, b, v)
            else:
                dest = h[:i]+(h[i]+1,)+h[i+1:]
            if dest not in ix:
                ix[dest] = len(hs)
                hs.append(dest)
                if verify:
                    states.append(y)
            z = ix[dest]
            if verify:
                assert y == states[z]  # every incoming edge, including diamonds
            edges.append((k, z, i))
        if verify and h[a] >= 2*d+2 and h[b] >= 3*d+3:
            decode(states[k], a, b, u, v, d)
    return np.array(hs), np.array(edges)


def laplacian(size, edges, rates):
    x, y, i = edges.T
    w = np.array(rates, float)[i]
    return csr_matrix((np.r_[w, w, -w, -w], (np.r_[x, y, x, y], np.r_[x, y, y, x])),
                      shape=(size, size))


def close(x, y):
    np.testing.assert_allclose(x, y, rtol=0, atol=TOL)


def leading(adj, hs, edges, b, k):
    # First legal receiver height k requires an entire minimal cone.
    ds = np.array(chart(adj, b)[0])
    cone = np.maximum(k-ds, 0)
    active = hs[:, b] >= k
    depth = int(cone.sum())
    assert np.all(hs[active] >= cone)
    assert sum((hs.sum(1) == depth) & active) == 1
    # Count DAG extensions independently of the matrix powers.
    ways = [1]+[0]*(len(hs)-1)
    for x, y, _ in edges:
        ways[y] += ways[x]
    target = np.flatnonzero(np.all(hs == cone, axis=1)).item()
    assert len(adj) == 3 and tuple(cone) == (1, 2, 3)
    reflect = {tuple(h): j for j, h in enumerate(hs)}
    perm = np.array([reflect[tuple(h[::-1])] for h in hs])
    assert perm[0] == 0
    coefs = []
    for rates in ([1, 1, 1], [.5, 1, 2], [2, 1, .5]):
        H = laplacian(len(hs), edges, rates)
        vec = np.eye(1, len(hs)).ravel()
        for _ in range(depth):
            assert not np.any(vec[active])
            vec = H@vec
        expected = (-1)**depth*ways[target]*np.prod(np.array(rates, float)**cone)
        close(vec[target]/expected, 1)
        assert np.count_nonzero(vec[active]) == 1
        coef = (vec[target]/factorial(depth))**2
        coefs.append(coef)
        close(coef/coefs[0], np.prod(np.array(rates, float)**cone)**2)
        if len(coefs) == 2:
            plus = H
    # Same bare cost at the center. Reflection fixes the ready boundary,
    # so even the total energy distributions coincide in the loaded cases.
    assert (plus[perm, :][:, perm]-H).nnz == 0
    base = coefs[0]
    close(coefs[1]/coefs[2], 256)
    print("Matched loaded spectra. B leading coefficient ratios:", np.array(coefs)/base)
    # A common static trit at the center mixes three oriented load profiles.
    # Also match each one-star energy marginal. Compare exact leading factors.
    a, b_rate, c = (Fraction(j, 8) for j in (3, 6, 12))
    profiles = [(a, 1, b_rate), (b_rate, 1, c), (c, 1, a)]
    mirrors = [row[::-1] for row in profiles]
    for j in range(3):
        assert Counter(row[j] for row in profiles) == Counter(row[j] for row in mirrors)
    for left, right in zip(profiles, mirrors):
        u = laplacian(len(hs), edges, left)
        v = laplacian(len(hs), edges, right)
        assert (u[perm, :][:, perm]-v).nnz == 0
    def mean_factor(rows):
        return sum(x**2*y**6 for x, _, y in rows)/3
    f, g = mean_factor(profiles), mean_factor(mirrors)
    assert f > 1 > g
    print("Matched one-star marginals as well:", f, g)
    print(f"k={k} cone={tuple(map(int, cone))} depth={depth} paths={ways[target]} "
          f"leading probability={base:.10g} t^{2*depth}")


def closed_and_open(adj, L):
    n = len(adj)
    d = chart(adj, 0)[0][-1]
    for payload in product(range(2), repeat=2):
        hs, edges = cut_graph(adj, L, payload=payload)
    done = (hs[:, 0] >= 2*d+2) & (hs[:, -1] >= 3*d+3)
    diameter = max(max(chart(adj, i)[0]) for i in range(n))
    assert done.mean() >= 1-(3*d+3)/(L-diameter+1)-1e-14
    H = laplacian(len(hs), edges, np.ones(n))
    close(H@np.ones(len(hs)), 0)
    # Quantum dynamics from a ready boundary and the exact symmetric jump chain.
    ready = np.eye(1, len(hs)).ravel()
    times = [1., 3., 10., 30.]
    values = []
    for t in times:
        amp = expm_multiply(-1j*t*H, ready)
        prob = expm_multiply(-t*H, ready)
        close(np.vdot(amp, amp), 1)
        close(np.vdot(amp, H@amp), n)
        close(prob.sum(), 1)
        values.append((float(abs(amp[done])@abs(amp[done])), prob[done].sum()))
    print(f"n={n}, L={L}: cuts={len(hs)}, edges={len(edges)}, complete={done.sum()}, "
          f"stationary={done.mean():.6f}; closed/open at {times}:",
          [(round(x, 6), round(float(y), 6)) for x, y in values])
    if n == 3:
        # On the legal ready-history sector a Gibbs reference gives the same step.
        e, v = eigh(H.toarray())
        beta = .7
        weights = np.exp(-beta*e)
        weights /= weights.sum()
        phi = (v*weights**(1j*3/beta))@v.T@ready
        close(abs(phi)**2, abs(expm_multiply(-3j*H, ready))**2)
        leading(adj, hs, edges, n-1, d+1)


if __name__ == "__main__":
    exhaustive()
    for n in (3, 4):
        closed_and_open(graph(n, [(i, i+1) for i in range(n-1)]), 6*n)
