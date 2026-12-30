"""Computational checks for 'Can two observers recover an area operator?'

Use Python 3 with NumPy. This file constructs finite states explicitly, tests
a conditional dictionary and checks classical coordinate identities. It does
not infer a metric, prove a continuum limit or simulate quantum gravity.
All logarithms are natural. No data files or network access are needed.
"""
from itertools import product
from math import exp, expm1, log, pi, prod, sqrt
import numpy as np

rng = np.random.default_rng(1729)
sites = range(4)


def check(a, b, tol=2e-10):
    np.testing.assert_allclose(a, b, rtol=tol, atol=tol)


def vector(n):
    z = rng.normal(size=n) + 1j*rng.normal(size=n)
    return z / np.linalg.norm(z)


def entropy(p):
    p = np.asarray(p)
    p = p[p > 1.e-13]
    return float(-p @ np.log(p))


def ranks(model, alpha):
    return (2, 4 if model == 1 and alpha == 1 else 2, 2)


def encoded(model, amps, payload):
    """Nonzero physical amplitudes keyed by (label, payload, end indices) per site."""
    entries = {}
    for alpha, amp in enumerate(amps):
        ds = ranks(model, alpha)
        for j, bits in enumerate(product(range(2), repeat=4)):
            c = amp*payload[alpha][j]/sqrt(prod(ds))
            if c == 0:
                continue
            for l, m, r in product(*(range(d) for d in ds)):
                ends = [(l,), (l, m), (m, r), (r,)]
                key = tuple((alpha, bits[s], *ends[s]) for s in sites)
                entries[key] = c
    check(sum(abs(x)**2 for x in entries.values()), 1.)
    return entries


def density(entries, region, logical=False):
    """Trace out complementary sites, and optionally all edge indices.

    The extra copies of the sector label are compressed to a single label.
    Every nonempty proper region has a copy on both sides.
    """
    region = tuple(sorted(region))
    rows, cols, triples = {}, {}, []
    for key, amp in entries.items():
        if logical:
            row = (key[0][0],) + tuple(key[s][1] for s in region)
            col = tuple(k if s not in region else k[2:] for s, k in enumerate(key))
        else:
            row = tuple(key[s] for s in region)
            col = tuple(key[s] for s in sites if s not in region)
        triples.append((rows.setdefault(row, len(rows)), cols.setdefault(col, len(cols)), amp))
    mat = np.zeros((len(rows), len(cols)), complex)
    for i, j, c in triples:
        mat[i, j] += c
    dm = mat @ mat.conj().T
    check(dm.trace(), 1)
    if logical:
        inds = [rows[k] for k in sorted(rows)]
        dm = dm[np.ix_(inds, inds)]
    return dm


def edge_check():
    p = np.array([.37, .63])
    amps = np.sqrt(p)*np.array([1, 1j])
    psi = [vector(16), vector(16)]
    states = [encoded(m, amps, psi) for m in range(2)]
    changed_phase = encoded(1, amps*np.array([1, -1]), psi)
    regions = [set(s for s in sites if mask & (1 << s)) for mask in range(1, 15)]
    for region in regions:
        logical = density(states[0], region, True)
        check(logical, density(states[1], region, True))
        check(density(states[1], region), density(changed_phase, region))
        remainder = [s for s in sites if s not in region]
        for a in range(2):
            mat = psi[a].reshape((2,)*4).transpose(sorted(region)+remainder)
            mat = mat.reshape(2**len(region), -1)
            n = len(mat)
            check(logical[a*n:(a+1)*n, a*n:(a+1)*n], p[a]*mat @ mat.conj().T)
        check(logical[:n, n:], 0)
        for m in range(2):
            e = entropy(np.linalg.eigvalsh(density(states[m], region)))
            l = entropy(np.linalg.eigvalsh(logical))
            cut = [j for j in range(3) if (j in region) != (j+1 in region)]
            expected = sum(p[a]*sum(log(ranks(m, a)[j]) for j in cut) for a in range(2))
            check(e-l, expected)
    print("All 14 proper nonempty regions agree on the sampled logical state.")
    print("Both encodings passed the physical entropy and lost-phase tests.")
    zero = np.eye(16)[0]
    for m in range(2):
        residual = []
        for a in range(2):
            state = encoded(m, np.eye(2)[a], [zero, zero])
            def h(*region):
                return entropy(np.linalg.eigvalsh(density(state, region)))
            residual.append(h(0, 1))
            check(h(0, 1)+h(1, 2)-h(1)-h(0, 1, 2), 0)
            check((h(1)+h(2)-h(1, 2))/2, residual[-1])
        gap = residual[1]-residual[0]
        check(gap, m*log(2))
        print(f"  Model {m+1} has a central gap of {gap:.9f} nats.")


def modular_check():
    # V maps a logical payload of dimension two to payload x left x right.
    for p in [.5, .8, .99]:
        chi = np.array([p, 1-p])
        ket = np.diag(np.sqrt(chi)).reshape(4, 1)
        v = np.kron(np.eye(2), ket)
        check(v.conj().T @ v, np.eye(2))
        for q in [.2, .51, .79]:
            logstate = np.array([q, 1-q])
            energy = -np.log(np.kron(logstate, chi)).repeat(2)
            logical = -np.log(logstate)
            def compression(diag):
                return v.conj().T @ (diag[:, None]*v)
            check(compression(energy)-np.diag(logical), entropy(chi)*np.eye(2))
            def amplitude(t):
                return compression(np.exp(1j*t*energy)) @ np.diag(np.exp(-1j*t*logical))
            for t in [0., .38, 2., 5.4, .5j, 1j]:
                check(amplitude(t), sum(chi**(1-1j*t))*np.eye(2))
            check(amplitude(1j)[0, 0], chi@chi)
            var = chi @ np.log(chi)**2-entropy(chi)**2
            t = .0002
            check((1-abs(amplitude(t)[0, 0])**2)/t**2, var, 2e-7)
        print(f"  Edge p={p:.2f}, entropy={entropy(chi):.6f}, "
              f"return at t=2 is {abs(amplitude(2)[0, 0])**2:.6f}.")
    # Aggregate the small tail analytically rather than allocating exp(1/eps) entries.
    for eps in [.02, .01, .002]:
        log_d = log(round(exp(1/eps)))
        b = 1-eps
        h = entropy([eps, b])+eps*log_d
        for t in np.linspace(0, 10, 50):
            f = b*np.exp(-1j*t*log(b))+eps*np.exp(-1j*t*(log(eps)-log_d))
            if abs(f) < 1-2*eps-1.e-12:
                raise AssertionError("Tail bound violated")
        print(f"  Tail mass {eps:.3f}, entropy {h:.5f}, return at least {(1-2*eps)**2:.5f}.")


def geometric_check():
    def boost(cut, eta, u):
        return cut+exp(eta)*(u-cut)
    for _ in range(100):
        a, b, u = sorted(rng.uniform(-2, 5, 3))
        eta = rng.uniform(-1, 1)
        moved = boost(a, eta, boost(b, -eta, u))
        check(moved-u, expm1(eta)*(b-a))
        def signal(t):
            return np.sin(boost(a, 2*pi*t, boost(b, -2*pi*t, u)))
        dt = 1.e-6
        check((signal(dt)-signal(-dt))/(2*dt), 2*pi*(b-a)*np.cos(u), 2e-8)
    z = boost(0, log(2), boost(1, -log(2), 3))
    check(z, 4.)
    # A genuine nested pair B(C^2) + B(C^2) inside B(C^4), each tensored
    # with a shared central binary label. The smaller algebra resolves both labels.
    lab_a = np.kron(np.diag([.31, .72]), np.eye(4))
    lab_b = np.kron(np.diag([.1, .4, .3, .8]), np.eye(2))
    probe = np.kron(np.eye(4), np.array([[0, 1], [1, 0]]))
    U = np.diag(np.exp(1j*np.diag(lab_a-lab_b)))
    check(U @ probe @ U.conj().T, probe)
    print("100 geometric compositions and derivatives passed. The example moves 3 to 4.")
    print("The nested matrix centers leave their shared probe fixed.")


def frame_check():
    """Test the exact action on coordinates and a smooth packet, never finite CCR."""
    def mul(g, h):
        x, z = g
        y, r = h
        return np.array([x+exp(z)*y, z+r])

    def translation(y):
        return np.array([y, 0.])

    def dilation(a, t):
        return np.array([-a*expm1(t), t])

    def psi(g):
        x, z = g
        return np.exp(-.4*(x*x+z*z)+1j*(.9*x+.7*z))

    dt = 1.e-5
    for _ in range(100):
        g, h, k = rng.uniform(-1, 1, (3, 2))
        x, z = g
        a, b = h
        t, lam = k
        check(mul(g, mul(h, k)), mul(mul(g, h), k))
        check(mul(dilation(a, t), dilation(b, -t)), translation(expm1(t)*(b-a)))
        lhs = mul(translation(lam), mul(dilation(a, t), translation(-lam)))
        rhs = mul(translation(-lam*expm1(t)), dilation(a, t))
        check(lhs, rhs)
        jac = np.column_stack([(mul(g+v*dt, h)-mul(g-v*dt, h))/(2*dt)
                               for v in np.eye(2)])
        check(np.linalg.det(jac), 1., 2.e-9)
        def generator(cut):
            return (psi(mul(g, dilation(cut, dt)))-psi(mul(g, dilation(cut, -dt))))/(2j*dt)
        mom = -1j*exp(z)*(-.8*x+.9j)*psi(g)
        check(generator(a)-generator(b), (b-a)*mom, 2.e-8)
        check(generator(a), -1j*(-.8*z+.7j)*psi(g)-a*mom, 2.e-8)
    # Clipping to zero gives the minimal expectation error at the adverse endpoint.
    for j, p, L in [(3., 2., 1.), (3., -2., 2.), (1., 0., 9.)]:
        ideal = j-np.linspace(-L, L, 201)*p
        error = np.max(np.abs(np.maximum(ideal, 0.)-ideal))
        check(error, max(L*abs(p)-j, 0))
    print("100 affine-frame, group and packet examples and the window inequality passed.")


def refinement_check():
    k = .71
    f = lambda x: np.exp(k*x)
    ripple = lambda x: f(x)*np.exp(.12*np.cos(2*pi*k*x/log(2)))
    x = np.linspace(-3., 3., 130)
    for d in [2, 3, 6, 11]:
        check(d*f(x-log(d)/k), f(x))
    check(2*ripple(x-log(2)/k), ripple(x))
    bad = np.max(np.abs(3*ripple(x-log(3)/k)/ripple(x)-1))
    if bad < .1:
        raise AssertionError("Periodic counterexample did not separate refinements")
    p = np.array([2/3, 1/3])
    check(sum(f(x+log(v)/k) for v in p), f(x))
    coarse = .47*np.eye(2)-np.diag(np.log(p))
    T = np.array([[0., 0.], [1., 0.]])
    check(coarse@T-T@coarse, log(2)*T)
    print(f"Binary ripple passes binary refinement but misses ternary by up to {bad:.2%}.")
    print("The resolved-mode commutator has gap ln 2.")


def phase_check():
    # Synthetic observations. Infer frequencies from boost action on matrix units.
    ranks = np.array([2, 3, 5])
    s = np.log(ranks)
    weights = np.exp(-s)
    check(weights*ranks, 1)
    eta = .27
    def observed(generator):
        U = np.diag(np.exp(1j*eta*generator/(2*pi)))
        gaps = []
        for i, j in [(0, 1), (1, 2), (2, 0)]:
            T = np.zeros((3, 3))
            T[j, i] = 1
            coeff = (U @ T @ U.conj().T)[j, i]
            # The chosen eta and small spectrum avoid phase wrapping.
            gaps.append(2*pi*np.angle(coeff)/eta)
        return np.array(gaps)
    diffs = observed(s)
    check(sum(diffs), 0)
    check(diffs, np.log(np.roll(ranks, -1)/ranks))
    check(diffs, -np.log(np.roll(weights, -1)/weights))
    check(np.r_[0, np.cumsum(diffs[:-1])], s-s[0])
    check(observed(s+4.7), diffs)
    wrong = observed(s+np.array([0, .13, 0]))
    check(sum(wrong), 0)
    check(np.max(abs(diffs-wrong)), .13)
    print(f"Rank 2 to 3 gives frequency {diffs[0]/(2*pi):.9f}, "
          f"weight ratio {weights[1]/weights[0]:.9f} and conditional area gap "
          f"{4*diffs[0]:.9f} Planck areas.")
    print("A rival generator passes cycle closure while failing the independent rank test.")


if __name__ == '__main__':
    edge_check()
    modular_check()
    geometric_check()
    frame_check()
    refinement_check()
    phase_check()
    print("All checks passed.")
