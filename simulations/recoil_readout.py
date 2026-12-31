"""T50. A local pair of records at a dynamical source.
Run python check.py recoil_readout. No trajectory samples.
"""
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from dressed_source import contacts


def stats(d, mixed, f):
    r, g = contacts(d, mixed)
    p = g*g/(g@g)
    z, s = p@(f*f), p@f
    l, m = (1+z)/2, (1+z-2*s)/4
    var = np.sum(p*(f-s)**2)
    np.testing.assert_allclose([2*l-1, l-2*m, 4*m-(l-1-2*m)**2],
                               [z, s, var], atol=1e-14, rtol=0)
    # Retain both transfer and failure arms of a unitary local calibration.
    # Data basis (parked,active) x (arrived,rejected).
    pair = np.array([[1., 0., t, np.sqrt(1-t*t)] for t in f])/np.sqrt(2)
    np.testing.assert_allclose((pair**2).sum(1), 1, atol=1e-14, rtol=0)
    ok = pair[:, [0, 2]]
    rho = ok.T@(p[:, None]*ok)
    minus = np.array([1, -1])/np.sqrt(2)
    np.testing.assert_allclose([np.trace(rho), minus@rho@minus, 4*np.linalg.det(rho)],
                               [l, m, var], atol=1e-14, rtol=0)
    if d == 3:
        A = r.T@np.diag(g*g*f*f)@r
        assert np.linalg.norm(A-z*np.eye(3), 2) <= 2*np.sqrt((g@g-1)*var)+1e-12
    return l, m, var


def single(d, mixed, f, u=1):
    # One genuinely mobile two-rail load, initially at the launch. Same
    # finite quotients as T51, with one charged probe on a cell or link.
    r, g = contacts(d, mixed)
    n, v = (5, [1, 2]) if d == 2 else (10, [1, 2, 4])
    offsets = r@v % n
    modes, rail = n*(1+len(r)), 2*n
    states = modes*rail
    def pair(i, j, h):
        tile = np.array([[1, -1], [-1, 1]], float)*h
        return sp.csr_matrix((tile.ravel(), ([i, i, j, j], [i, j, i, j])), shape=(n, n))
    lap = sum(pair(x, (x+a) % n, .25) for x in range(n) for a in v)
    # X polarizations +,- ; loaded arm projector in this basis.
    active = np.ones((2, 2))/2
    R = sp.kron(lap, np.eye(2))+sp.kron(sp.eye(n), np.diag([0., 12.]))
    S = sp.kron(sp.eye(modes), R).tocsr()
    ham = S.tolil()
    # Probe rest cost 5 and source rest 3q (n_slot=2, q=2).
    ham.setdiag(ham.diagonal()+11)
    for x in range(n):
        ctl = np.zeros((rail, rail))
        ctl[2*x:2*x+2, 2*x:2*x+2] = active
        for a, h in enumerate(offsets):
            link = n*(a+1)+x
            sl = slice(link*rail, (link+1)*rail)
            matrix = g[a]*(np.eye(rail)+(f[a]-1)*ctl)
            for i, sign in ((x, -1), ((x+h) % n, 1)):
                c = slice(i*rail, (i+1)*rail)
                ham[sl, c] = sign*matrix
                ham[c, sl] = sign*matrix.T
        for k in range(len(r)+1):
            i = (k*n+x)*rail+2*x
            for j in [i, i+1]:
                ham[j, j] += u/4
    H = ham.tocsr()
    assert (H-H.T).nnz == 0
    ready = np.zeros(states)
    ready[0] = 1
    e = np.vdot(ready, H@ready)
    assert abs(e-(11+u/4+d/2)) < 1e-12
    ports = np.arange(1, len(r)+1)*n*rail
    def signals(psi):
        w = abs(psi.reshape(modes, rail)[n::n])**2
        return np.array([w.sum(), w[:, 1].sum()])/(g@g)
    l, m, var = stats(d, mixed, f)
    np.testing.assert_allclose(signals(H@ready), [l, m], atol=1e-14, rtol=0)
    # Stamp both bits by a conditional XOR isometry onto a four-valued log.
    codes = np.zeros(states, dtype=int)
    for port in ports:
        codes[port:port+rail] = 1
        codes[port+1] = 3
    # Exact dressed one-step column intertwining, no stale copy after reversal.
    dressed = sp.csr_matrix((np.ones(states), (4*np.arange(states)+codes,
                                               np.arange(states))), shape=(4*states, states))
    perm = (4*np.arange(states)[:, None] +
            (codes[:, None] ^ np.arange(4)[None, :])).ravel()
    recorded = sp.kron(H, np.eye(4), format="csr")[perm][:, perm]
    assert (recorded@dressed-dressed@H).nnz == 0
    def get(t):
        w = expm_multiply(-1j*t*H, ready)
        assert abs(np.vdot(w, H@w)-e) < 1e-10
        return w
    # One internal two-level clock under X. A common short time cancels.
    steps = [1e-3, 5e-4]
    a, b = (signals(get(t))/np.sin(t)**2 for t in steps)
    np.testing.assert_allclose((4*b-a)/3, [l, m], atol=3e-9, rtol=0)
    w = get(.2)
    load_spread = (abs(w.reshape(modes, rail)[:, 2:])**2).sum()
    assert load_spread > 0
    # Free source energy change relative to the same initial charge,
    # and the compensating change of all other terms.
    delta = np.vdot(w, S@w).real-S[0, 0]
    assert abs(delta + np.vdot(w, (H-S)@w).real-(e-S[0, 0])) < 1e-10
    print(f"d={d} ports={len(r)} l={l:.8f} m={m:.8f} variance={var:.8f} "
          f"source moved={load_spread:.7f} energy shift={delta:.7f}")
    return delta


if __name__ == "__main__":
    for d in (2, 3):
        for mixed in (False, True):
            count = d*d if mixed else d
            single(d, mixed, np.full(count, 1/np.sqrt(2)))
    # At the one-load crossing of T49, pinned tensors agree but recoil differs.
    f = 1/np.sqrt(1+np.array([2.]*3+[.5]*6))
    r, g = contacts(3, True)
    np.testing.assert_allclose(r.T@np.diag((g*f)**2)@r, .5*np.eye(3), atol=1e-14)
    assert stats(3, True, f)[2] > .01
    single(3, True, f)
    # Same initial label, no density term. The extra source energy vanishes
    # exactly for disabled loading, but changes for controlled hopping.
    assert abs(single(3, False, np.ones(3), 0)) < 1e-11
    assert single(3, False, np.full(3, .5), 0) > .01
