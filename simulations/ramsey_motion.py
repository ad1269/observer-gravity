"""T79. Two-copy spectral test with an autonomous finite interferometer.
No random samples. Energies and hopping parameters use T75 units.
"""
from functools import lru_cache
from itertools import permutations
from math import isqrt

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq


def head(p):
    return 1 + .5*(1-np.cos(p))


@lru_cache(None)
def bound(n, index):
    """Lower A pole of the actual periodic box. Verify the whole eigenvector."""
    x = np.arange(n)*2*np.pi/n
    p = x[index % n]
    a = 1 + 1.5*(1-np.cos(x)) + head(p-x)
    b = (2.25 + 2*(1-np.cos(x[:, None])) + 2.5*(1-np.cos(x))
         + head(p-x[:, None]-x))
    g = 1.65

    def secular(e):
        return 1 - g**2*np.mean(1/(e-a))*np.mean(1/(e-b))

    e = brentq(secular, -1., min(a.min(), b.min())-1e-9, xtol=1e-14)
    u = np.ones(n)/np.sqrt(n)
    v = np.ones_like(b)/n
    x0 = u/(e-a)
    x1 = g*np.vdot(x0, u)*v/(e-b)
    scale = np.sqrt(np.vdot(x0, x0)+np.vdot(x1, x1))
    x0, x1 = x0/scale, x1/scale
    assert np.linalg.norm((a-e)*x0 + g*u*np.vdot(v, x1)) < 2e-11
    assert np.linalg.norm((b-e)*x1 + g*v*np.vdot(u, x0)) < 2e-11
    return e, np.vdot(x0, u)**2, np.vdot(x1, x1)


N = 128
STEP = 2*np.pi/N
CENTER = 10
TAU = 1.
LIMIT = .2
SLOPE = TAU/4 - LIMIT*TAU**2
START = np.eye(6)[0]
FIRST = np.array([[1, 1], [1, -1]])/np.sqrt(2)
LAST = FIRST @ np.diag([1, 1j])
V = np.zeros((6, 6), complex)
V[2:4, :2] = FIRST
V[4:, 2:4] = LAST
V = (V+V.conj().T)*np.pi/(TAU*np.sqrt(2))
Z = np.diag([0, 1]*3)
assert abs(np.linalg.norm(V, 2) - np.pi/TAU) < 2e-14


def detector(d, time=TAU):
    H = V+d*Z
    psi = expm(-1j*time*H) @ START
    assert abs(np.vdot(psi, H@psi)) < 1e-13
    prob = abs(psi)**2
    assert abs(prob.sum()-1) < 1e-13
    if time == TAU:
        assert prob[:4].sum() <= (time*d/2)**2 + 2e-14
    # Last two events. The remaining four are failures.
    return prob[4:], np.vdot(psi, Z@psi).real


def signed(d):
    a, b = detector(d)[0]
    return a-b


def bands(model, k):
    p = k*STEP
    if model == 'bound':
        return head(p), bound(N, k)[0]
    if model == 'common':
        return np.sqrt(1+.5*p*p), np.sqrt(1.25**2+.5*p*p)
    if model == 'tuned':
        return head(p), 1.25+.4*(1-np.cos(p))
    assert model == 'head'
    return head(p), head(p)+.25


def detuning(model, k, r=0):
    a, b = bands(model, k+r)
    c, d = bands(model, r)
    return np.array([(b-d)-(a-c), (b-d)+(a-c)])


def residual(model, g, s):
    a, b = bands(model, 0)
    return (b+a)*g+(b-a)*s+g*s


def comparison(model, k, radius):
    # Exchange K and opposite recoil L, each with correlated mode spread.
    weights = np.array([1., 4., 6., 4., 1.])/16 if radius == 2 else np.ones(1)
    d = np.array([detuning(model, k, r) for r in range(-radius, radius+1)])
    assert np.max(abs(d)) < LIMIT
    est = []
    raw = []
    for column in d.T:
        results = [detector(x) for x in column]
        counts = weights @ np.array([r[0] for r in results])
        exchanged = weights @ np.array([r[1] for r in results])
        raw.append(counts)
        contrast = counts[0]-counts[1]
        delta = brentq(lambda x: signed(x)-contrast, -LIMIT, LIMIT, xtol=1e-14)
        mean = weights @ column
        var = weights @ ((column-mean)**2)
        assert abs(delta-mean) <= var*TAU**2/(2*SLOPE)+1e-12
        assert column.min()-1e-12 <= delta <= column.max()+1e-12
        est.append(delta)
        if model in ('bound', 'head') and radius:
            print("  yield, contrast, swapped, inverse", counts.sum(),
                  contrast, exchanged, delta)
    point = detuning(model, k)
    result = residual(model, *est)
    expected = residual(model, *point)
    if radius == 0:
        assert np.max(abs(point-est)) < 1e-12
    print(model, radius, "residual recovered, target", result, expected)
    if model == "common" and radius == 0:
        assert abs(result) < 1e-12
    if model in ("head", "bound"):
        assert result > .02
    return np.array(raw)


def checks():
    # Recoil with the same two-mode input labels. The comparison has equal
    # priors between the actual head and a relativistic dispersion control.
    eps = 1e-5
    assert abs(signed(0)) < 1e-14
    assert abs((signed(eps)-signed(-eps))/(2*eps)-TAU/4) < 1e-9
    assert detector(0, 2*TAU)[0].sum() < 1e-25
    aliases = [signed(x) for x in (-5., -3., -1.)]
    assert aliases[0] > aliases[2] > aliases[1]
    print("frequency ambiguity", aliases)
    print("zero-detuning yield at 0.95, 1, 1.05, 2",
          [detector(0, t)[0].sum() for t in (.95, 1., 1.05, 2.)])
    for n in (64, 128, 256):
        e, z, w = bound(n, 0)
        ep = bound(n, CENTER*n//N)[0]
        print("box, rest, bare weight, pair weight, moving", n, e, z, w, ep)
    for model in ("head", "bound", "tuned", "common"):
        comparison(model, CENTER, 0)
        packet = comparison(model, CENTER, 2)
        if model == 'head':
            actual = packet
        if model == 'common':
            ctl = packet
        print("sharp detunings", detuning(model, CENTER))
    # Fixed sign convention, '+' guesses head and '-' guesses common in
    # the exchange setting only. Do not condition the reported yield on success.
    accuracy_joint = (actual[0, 0]+ctl[0, 1])/2
    yield_ = (actual[0].sum()+ctl[0].sum())/2
    print("single exchange yield, joint correct, conditional accuracy",
          yield_, accuracy_joint, accuracy_joint/yield_)
    assert .5 < accuracy_joint/yield_ < .51
    for n in (64, 128, 256):
        # Same p=±2π/64 on each grid for comparing finite differences.
        m = n//64
        k = 2*np.pi*m/n
        e = bound(n, 0)[0]
        print("box and squared-speed proxy", n,
              (bound(n, m)[0]**2-e**2)/k**2)



# Rigorous box certificate. Every interval endpoint below is a Python int.
Q = 10**13
UNIT = 4*Q


def neg(x):
    return -x[1], -x[0]


def plus(*xs):
    return sum(x[0] for x in xs), sum(x[1] for x in xs)


def times(x, y):
    products = [a*b for a in x for b in y]
    return min(products), max(products)


@lru_cache(None)
def cosine(k):
    """Bounds for Q*cos(2*pi*k/N), N a power of two."""
    k %= N
    if k == 0:
        return Q, Q
    if k > N//2:
        return cosine(N-k)
    if k > N//4:
        return neg(cosine(N//2-k))
    if k == N//4:
        return 0, 0
    a, b = cosine(2*k)
    return isqrt(Q*(Q+a)//2), isqrt(Q*(Q+b)//2)+1


def energy(k, hopping):
    """hopping is 4*t. Bounds for UNIT*E."""
    a, b = cosine(k)
    return UNIT+2*hopping*(Q-b), UNIT+2*hopping*(Q-a)


def certify_pole(k):
    h0 = [energy(k-r, 1) for r in range(N)]
    single = [plus(energy(i, 3), h0[i]) for i in range(N)]
    pair = [plus(energy(i, 4), energy(j, 5), h0[(i+j)%N], (Q, Q))
            for i in range(N) for j in range(N)]

    def green(free, target):
        lo = hi = 0
        for a, b in free:
            assert a > target
            lo += UNIT**2//(b-target)
            hi += UNIT**2//(a-target) + 1
        return lo, hi  # UNIT * unnormalized positive resolvent sum

    # Floats nominate the bracket only. Check both signs independently.
    mid = int(UNIT*bound(N, k)[0])
    lo, hi = mid-400, mid+400
    rhs = 20**2 * N**3 * UNIT**2
    assert 33**2 * green(single, lo)[1] * green(pair, lo)[1] < rhs
    assert 33**2 * green(single, hi)[0] * green(pair, hi)[0] > rhs
    return lo, hi


def certificate():
    assert N == 128
    base = certify_pole(0)
    rows = []
    for k in (4, 8, 12):
        change = plus(certify_pole(k), neg(base))
        bare = plus(energy(k, 1), (-UNIT, -UNIT))
        g, s = plus(change, neg(bare)), plus(change, bare)
        assert max(map(abs, g+s))*5 < UNIT
        rows.append((g, s, times(g, s)))
    det = (0, 0)
    for i, j, k in permutations(range(3)):
        term = times(times(rows[0][i], rows[1][j]), rows[2][k])
        det = plus(det, term if j == (i+1)%3 else neg(term))
    assert -241*UNIT**4 < 10**12*det[0] <= 10**12*det[1] < -240*UNIT**4
    print("certified determinant (scaled integers)", det, "unit", UNIT**4)
    print("determinant, displayed decimals", *(d/UNIT**4 for d in det))


if __name__ == "__main__":
    checks()
    certificate()
