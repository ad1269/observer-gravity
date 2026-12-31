"""T70. Autonomous crossing slots and a two-reading Gauss meter.

Run python3 check.py moving_cut. hbar=1. Deterministic sparse evolution
of all sectors (including no crossing), with an independent analytic target.
"""
from math import pi, sqrt
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.stats import binom

J, W = 1., 1.5
LOOP = np.arange(-1, 2)
SHIFT = np.diag(np.ones(2), 1) + np.diag(np.ones(2), -1)
H0 = np.diag(2*LOOP**2+1.) - SHIFT/2
INIT = np.array([1., 1j, 0.])/sqrt(2)


def tags(k, f):
    # Columns are normalized timing tags for arrivals 1..k.
    u = np.ones((k, k))/k
    return sqrt(k*f)*u+sqrt((1-f)*k/(k-1))*(np.eye(k)-u)


def circuit(k, eps, compensate=True):
    # Axes within each clock block. The last route has no crossing.
    shape = (k+1, 2, 2, 2, k, 3)
    size = np.prod(shape)
    inds = np.arange(size).reshape(shape)
    s, q, a, b, x, t = np.indices(shape).reshape(len(shape), -1)
    lam = LOOP[t]
    fields = np.stack((lam, lam+q, lam, lam))
    np.testing.assert_array_equal(fields-np.roll(fields, 1, axis=0),
                                  np.stack((0*q, q, -q, 0*q)))
    elec = (fields**2).sum(axis=0)/2
    local = -q*(lam+q)+q/2
    diag = elec+local+1+eps*q+eps*(1-q)
    np.testing.assert_allclose(diag, 2*lam**2+1+eps)
    eye = sp.eye(size, format="csr")

    def perm(rows):
        return eye[rows, :]

    # The magnetic loop hop is multiplied by the active transposition.
    def field(swap):
        if not compensate:
            swap = np.arange(size)
        assert np.all(swap % 3 == t)
        magnetic = sp.kron(sp.eye(size//3), -SHIFT/2, format="csr")
        return sp.diags(diag)+magnetic[swap, :]

    idle = field(np.arange(size))
    gates, blocks = [], [idle]
    for r in range(k+1):
        if r == 0:
            swap = inds[s, q, 1-a, b, x, t]
        elif r == k:
            swap = inds[s, q, a, 1-b, x, t]
        else:
            y = np.where(x == r-1, k-1, np.where(x == k-1, r-1, x))
            swap = inds[s, q, a, b, y, t]
        active = field(swap)
        gates.append(perm(np.where((lam+q) % 2, swap, inds.ravel())))
        blocks.append(active)
        if r < k:
            gates.append(perm(inds[s, q ^ (s == r), a, b, x, t]))
            blocks.append(active)
        gates.append(perm(np.where(lam % 2, swap, inds.ravel())))
        blocks.append(idle)
    m = len(gates)
    assert m == 3*k+2
    # Locked clock + battery, j + battery index = m.
    clock = np.arange(m+1)*W/m
    battery = clock[::-1]
    joint = sp.block_diag(blocks, format="csr")
    joint += sp.kron(sp.diags(J+clock+battery), eye, format="csr")
    off = sp.block_diag([J*sqrt((j+1)*(m-j))/m*u
                         for j, u in enumerate(gates)], format="coo")
    forward = sp.csr_matrix((off.data, (off.row+size, off.col)), shape=joint.shape)
    joint += forward+forward.T
    assert sp.linalg.norm(joint-joint.T)<1.e-10
    return joint, (m+1,)+shape


def evolve(k, f, eps=0.75, compensate=True):
    h, shape = circuit(k, eps, compensate)
    m = shape[0]-1
    p = tags(k, f)
    # First input crosses in a uniform coherent superposition of slots.
    # Controls reverse the transfer or leave the entire carrier outside.
    psi = np.zeros(shape+(3,), complex)
    initial = p[:, -1, None]*INIT
    psi[0, :k, 0, 0, 0, :, :, 0] = initial/sqrt(k)
    psi[0, 0, 1, 0, 0, :, :, 1] = initial
    psi[0, k, 0, 0, 0, :, :, 2] = initial
    psi = psi.reshape(-1, 3)
    duration = m*pi/(2*J)
    mid, end = expm_multiply(-1j*h, psi, start=0, stop=duration, num=3)[1:]
    e0 = np.diag(psi.conj().T@(h@psi))
    np.testing.assert_allclose(e0, J+W+eps+np.vdot(INIT, H0@INIT), atol=1.e-10, rtol=0)
    np.testing.assert_allclose(np.diag(end.conj().T@(h@end)), e0, atol=1.e-8, rtol=0)
    mid, end = mid.reshape(shape+(3,)), end.reshape(shape+(3,))
    val, vec = np.linalg.eigh(H0)
    free = vec@(np.exp(-1j*duration*(val+J+W+eps))*(vec.T@INIT))*(-1j)**m
    target = np.zeros_like(end)
    target[m, :k, 1, 0, 1, :, :, 0] = p.T[:, :, None]*free/sqrt(k)
    target[m, 0, 0, 1, 0, :, :, 1] = p[:, -1, None]*free
    target[m, k, 0, 0, 0, :, :, 2] = p[:, -1, None]*free
    overlap = abs(np.vdot(target[..., 0], end[..., 0]))**2
    if not compensate:
        print("uncompensated clean overlap", overlap)
        assert overlap < .99
        return
    assert np.linalg.norm(target-end)<1.e-9
    prob = np.sum(abs(mid[..., 0])**2, axis=(1, 2, 3, 4, 5, 6))
    np.testing.assert_allclose(prob, binom.pmf(np.arange(m+1), m, .5), atol=1.e-10)
    assert abs(prob@np.linspace(W, 0, m+1)-W/2)<1.e-9
    expected = np.mean(binom.sf(np.arange(2, m, 3)-1, m, .5))
    assert abs(np.linalg.norm(mid[:, :, 1, ..., 0])**2-expected)<1.e-9
    output = end[m, :k, 1, 0, 1, :, :, 0]
    bright = np.linalg.norm(output.sum(axis=0))**2/k
    success = np.linalg.norm(output[np.arange(k), np.arange(k)])**2
    assert abs(bright-f)<1.e-9
    assert abs(sqrt(k*success)-sqrt(f)-sqrt((k-1)*(1-f)))<1.e-9
    print("slots, epsilon, bright, timing success, target fidelity", k, eps, bright, success, overlap)


def contrasts(k, m, slots):
    # Optimal p solves P(Bin(m,p)=lo-1)/P(Bin(m,p)=hi-1)
    # with m replaced by m-1 in both masses (derivative of the two tails).
    lo, hi = slots[:-1], slots[1:]
    logit = (binom.logpmf(lo-1, m-1, .5)-binom.logpmf(hi-1, m-1, .5))/(hi-lo)
    p = 1/(1+np.exp(-logit))
    c = binom.cdf(hi-1, m, p)-binom.cdf(lo-1, m, p)
    assert len(c)==k-1
    return c.min()


if __name__=="__main__":
    for k, f in [(2, 1.), (2, .75), (2, .5), (3, .75), (4, .25)]:
        evolve(k, f)
    evolve(2, .75, eps=2.)
    evolve(2, .75, compensate=False)
    for k in [4, 16, 64, 256, 1024]:
        thin = contrasts(k, 3*k+2, 3*np.arange(k)+2)
        padded = contrasts(k, 4*k*k, 4*k*np.arange(k)+2*k)
        assert 1 < thin*sqrt(k) < 1.5 and padded>.94
        print("slots, minimum optimal snapshot contrast, padded contrast", k, thin, padded)
