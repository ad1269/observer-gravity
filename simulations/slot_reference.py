"""T31. Exact local stencil in the one-walker sector, finite open chain.

All matrix products are computed BEFORE projecting the reference. No sampling:
a row of either commutator can see at most six reference spins in the bulk.
"""
from itertools import product
import numpy as np

X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
basis = np.array(list(product([-1., 1.], repeat=6)))  # X eigenvalues
mid = slice(4, 6)


def operators(a, n, m, ell, k, gamma=1, moving=True):
    # Rows -2..2. Six adjacent links have midpoints -5/2..5/2.
    x = a*np.arange(-2, 3)
    y = a*(np.arange(6)-2.5)
    c = 1+(basis[:, :-1]-basis[:, 1:])/n
    S = (-0.5j/a)*(np.eye(5, k=1)-np.eye(5, k=-1))
    d = np.kron(S, np.eye(2))
    K = np.kron(S, X)
    norm = np.repeat(c**(-gamma/2), 2, axis=1)
    H = m*np.kron(np.eye(5), Z) + norm[:, :, None]*K*norm[:, None, :]

    def local(T, q):
        f = np.repeat(np.exp(1j*q*x), 2)
        return T*(f[:, None]+f[None, :])/2

    def bracket(A, B):
        return (A@B-B@A)[:, mid]

    qk, ql = local(H, k), local(H, ell)
    dk, dl = (np.broadcast_to(local(d, t), H.shape) for t in [k, ell])
    # In the X basis Y_e has entry i*x_e from -x_e to x_e.
    # This is [D_ref(ell),Q(k)] applied to the ready Z-up product.
    extra = np.zeros_like(qk[:, mid])
    if moving:
        for j in range(6):
            flipped = np.arange(64) ^ (1 << (5-j))
            coeff = 1j*n/(2*a) * np.exp(1j*ell*y[j])*basis[:, j]
            extra += coeff[:, None, None]*(qk[flipped, mid]-qk[:, mid])
    return dict(QQ=bracket(ql, qk), DQ=bracket(dl, qk)+extra,
                DD=bracket(dl, dk), extra=extra, Q=local(H, k+ell)[:, mid],
                d=np.broadcast_to(local(d, k+ell), H.shape)[:, mid])


def packets(L, m, components):
    a, K = 1/L, 1/L
    radius = 4*np.pi*L
    r = int(np.ceil(radius/a))+6
    x = a*np.arange(-r, r+1)
    env = np.cos(np.pi*np.clip(x/radius, -1, 1)/2)**4
    env[np.abs(x) >= radius] = 0
    waves = []
    for p, amplitude in components:
        s = np.sin(a*p)/a
        _, eig = np.linalg.eigh(m*Z+s*X)
        u = eig[:, -1]*np.sign(eig[0, -1])
        waves.append(amplitude*np.outer(env*np.exp(1j*p*x), u))
    psi = sum(waves)
    psi /= np.linalg.norm(psi)
    assert np.all(psi[:6] == 0) and np.all(psi[-6:] == 0)
    return x, psi


def statistics(ops, psi, k, ell, K):
    # Remove the common output phase exp(i(k+ell)x). The bra is the
    # same packet with precisely that phase. Pad by zero at the ends.
    window = np.lib.stride_tricks.sliding_window_view(
        np.pad(psi, ((2, 2), (0, 0))), 5, axis=0)
    w = window.transpose(0, 2, 1).reshape(len(psi), 10)
    # Retain a thin square root for norms, with the complex phases intact.
    R = np.linalg.qr(w, mode="r")
    def rms(row):
        v = row.reshape(-1, 10)
        ans = np.linalg.norm(R@v.T)/8
        if len(psi) < 500:
            assert abs(ans-np.linalg.norm(w@v.T)/8) < 1e-11
        return ans
    def read(row):
        return np.vdot(psi, w@row.mean(0).T)
    def lost(row):
        return rms(row-row.mean(0))

    target = dict(QQ=(k-ell)*ops['d'], DD=(k-ell)*ops['d'], DQ=k*ops['Q'])
    return dict(
        errors=np.array([rms(ops[key]-t)/K for key, t in target.items()]),
        leakage=max(lost(ops[key]) for key in target)/K,
        read=np.array([read(ops[key])/K for key in ['QQ', 'DQ', 'extra', 'DD']]),
        single_q=lost(ops['Q']))


def test(L, components, mass=1., gamma=1., moving=True):
    a, K, n = 1/L, 1/L, L**4
    x, psi = packets(L, mass, components)
    def run(l, j):
        ops = operators(a, n, mass, l*K, j*K, gamma, moving)
        return statistics(ops, psi, j*K, l*K, K)
    forward, reverse, both = run(0, 1), run(1, 0), run(-1, 2)
    readings = np.array([*forward['read'][:2], *reverse['read'][1:3]])
    assert np.max(abs(readings.imag)) < 1e-8
    single_d = n/a*np.sqrt(len(x)-1)/2
    return (len(x), readings.real, max(max(r['errors']) for r in
            [forward, reverse, both]), max(r['leakage'] for r in
            [forward, reverse, both]), reverse['single_q'], single_d)


def dense_check():
    # Explicit full spin product at the central row for a 7-cell chain.
    # Work in the X basis. Construct all 64 sectors and two off-diagonal
    # reference rotations (uniform and varying), before compression.
    from scipy.sparse import block_diag, diags, eye, kron, csr_matrix
    a, m, n = 0.5, 1.4, 7
    pos = a*np.arange(-3, 4)
    S = (-.5j/a)*(np.eye(7, k=1)-np.eye(7, k=-1))
    b = np.pad(basis, ((0, 0), (1, 1)))
    c = np.repeat(1+(b[:, :-1]-b[:, 1:])/n, 2, axis=1)
    H = block_diag([np.kron(np.eye(7), m*Z)+np.kron(S, X)/np.sqrt(np.outer(v, v))
                    for v in c], format='csr')
    d = kron(eye(64), np.kron(S, np.eye(2)))
    def local(A, q):
        f = diags(np.tile(np.repeat(np.exp(1j*q*pos), 2), 64))
        return (A@f+f@A)/2
    def D(q):
        ref = 0
        for j in range(6):
            Y = np.array([[0, -1j], [1j, 0]])
            ref = ref + np.exp(1j*q*(pos[j]+a/2))*kron(kron(eye(2**j), Y), eye(2**(5-j)))
        return local(d, q) + n/a*kron(ref, eye(14))/2
    ready = csr_matrix(np.tile(np.eye(14)[:, 2:12], (64, 1))/8)
    for ell, k in [(0., .4), (.4, 0.), (-.4, .8)]:
        data = operators(a, n, m, ell, k)
        for tag, A, B in [('QQ', local(H, ell), local(H, k)),
                          ('DQ', D(ell), local(H, k)), ('DD', D(ell), D(k))]:
            out = ((A@B-B@A)@ready).toarray().reshape(64, 14, 10)[:, 6:8]*8
            assert np.max(abs(data[tag]-out)) < 1e-12


if __name__ == '__main__':
    dense_check()
    np.set_printoptions(precision=7, suppress=True)
    print("L cells [QQ/K DQ/K reverse/K reference/K] max-error/K loop-loss/K Q-loss D-loss")
    for parts, m in [([(1., 1.)], 1.), ([(2., 1.)], 1.),
                     ([(1., 1.), (2., 1j)], 1.), ([(1., 1.)], 2.)]:
        print("components", parts, "m", m)
        for L in (4, 8, 16, 32, 64):
            result = test(L, parts, m)
            print(L, *result)
        _, values, err, leak, _, _ = result
        E = np.array([np.hypot(p, m) for p, _ in parts])
        p = np.array([p for p, _ in parts])
        assert np.max(abs(values-[p.mean(), E.mean(), 0, (p**2/E).mean()])) < .025
        assert err < .02 and leak < .02
    print("controls at L=64, p=m=1")
    for g, move in [(1., False), (0., True), (-1., True)]:
        _, obs, *_ = test(64, [(1., 1.)], 1., g, move)
        print("gamma, moving, reverse/K", g, move, obs[2])
        s = 64*np.sin(1/64)
        assert abs(obs[2]-obs[3]+s/np.hypot(1, s)*obs[0]) < 1e-7
        assert abs(obs[2]-(g*move-1)/np.sqrt(2)) < .015
