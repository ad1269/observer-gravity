"""T38. Read a conditional modular orbit. No dynamics simulated in lab units."""
from itertools import combinations
import numpy as np

rng = np.random.default_rng(41581)
pi = np.pi


def close(x, y):
    np.testing.assert_allclose(x, y, atol=2e-10, rtol=2e-10)


def outer(v):
    return np.outer(v, v.conj())


def phase(k, n):
    return np.exp(-2j*pi*k/n)


def bound(n, delta):
    return np.tanh(pi/(2*delta))/(n*np.tanh(pi/(2*n*delta)))


def ladder(n, delta):
    j = np.arange(n)
    p = np.exp(-2*pi*j/(n*delta))
    p /= sum(p)
    # Measured half of the pure Schmidt state, rows are conditional bras.
    F = phase(np.outer(j, j), n)/np.sqrt(n)
    raw = F @ np.diag(np.sqrt(p))
    close((abs(raw)**2).sum(1), np.full(n, 1/n))
    states = np.sqrt(n)*raw
    U = (p/p[0])**(1j*delta)
    close(states*U, np.roll(states, -1, axis=0))
    close(sum(map(outer, states))/n, np.diag(p))
    close(np.abs(F.conj() @ states.T).diagonal()**2, np.full(n, bound(n, delta)))
    # Independent minimum-error dual certificate Y >= |psi_t><psi_t|/n.
    Y = np.diag(np.sqrt(p))*sum(np.sqrt(p))/n
    assert min(np.linalg.eigvalsh(Y-outer(v)/n)[0] for v in states) > -1e-11
    close(Y.trace(), bound(n, delta))
    assert bound(n, delta) < 1


def winding(n, delta):
    best, count = 0., 0
    for size in range(1, n+1):
        for levels in combinations(range(3*n), size):
            if len({k % n for k in levels}) != size:
                continue
            p = np.exp(-2*pi*np.array(levels)/(n*delta))
            p /= sum(p)
            best = max(best, sum(np.sqrt(p))**2/n)
            count += 1
    close(best, bound(n, delta))
    return count


def mixed():
    # Two blocks of U^N, unequal degeneracies, missing phases and windings.
    n, delta = 4, 3.
    blocks = [[0, 4, 1, 9, 2, 3, 7], [.25, 2.25, 6.25, 3.25]]
    levels = np.array(sum(blocks, []))
    p = np.exp(-2*pi*levels/(n*delta))
    p /= sum(p)
    U = (p/p[0])**(1j*delta)
    groups = {}
    for i, level in enumerate(levels):
        groups.setdefault(level % n, []).append(i)
    rows = {}
    for residue, ids in groups.items():
        for rank, i in enumerate(ids):
            rows.setdefault((residue % 1, rank), []).append(i)
    sigma, M, Y = [np.zeros((len(p), len(p))) for _ in range(3)]
    for row in rows.values():
        a = np.sqrt(p[row])
        sigma[np.ix_(row, row)] = outer(a)
        M[np.ix_(row, row)] = 1/n
        Y[row, row] = a*sum(a)/n
    mean = sum(outer(U**t) for t in range(n))/n
    close(mean*sigma, np.diag(p))
    close(n*mean*M, np.eye(len(p)))
    close(np.trace(M@sigma), Y.trace())
    assert np.linalg.eigvalsh(Y-sigma/n)[0] > -1e-10
    assert Y.trace() < bound(n, delta)
    print("mixed success, universal maximum", Y.trace(), bound(n, delta))


def perturbed(n, delta):
    # Uniform ensemble, projective reader, actual modular powers of its mean.
    F = phase(np.outer(np.arange(n), np.arange(n)), n)/np.sqrt(n)
    weights = np.exp(-2*pi*np.arange(n)/(n*delta))
    states = F*np.sqrt(n*weights/sum(weights))
    for noise in (0., 1e-5, .002, .1):
        v = states + noise*(rng.normal(size=states.shape)+1j*rng.normal(size=states.shape))
        v /= np.linalg.norm(v, axis=1)[:, None]
        rho = sum(map(outer, v))/n
        p, W = np.linalg.eigh(rho)
        U = (W * (p**(1j*delta))) @ W.conj().T
        eps = 1-np.mean(np.abs(np.diag(F.conj() @ v.T))**2)
        advanced = (U@v.T).T
        off = 1-np.mean(np.abs(np.diag(F.conj() @ advanced.T))**2)
        gamma = np.mean([np.linalg.norm(outer(x)-outer(y), ord='nuc')/2
                         for x, y in zip(advanced, np.roll(v, -1, axis=0))])
        assert off >= 1-eps-gamma-2e-10
        assert off <= (1+2*np.sqrt(2+4*delta**2))**2 * eps+2e-10
        if noise == 0.:
            close(gamma, 0.)
            close(1-eps, bound(n, delta))


if __name__ == "__main__":
    for n in (2, 3, 4, 6, 16):
        for delta in (1., 3., 10., 100.):
            ladder(n, delta)
            perturbed(n, delta)
        print("ticks, optimal success for steps 1,3,10,100", n,
              [round(float(bound(n, d)), 8) for d in (1., 3., 10., 100.)])
    print("winding cases", sum(winding(n, d) for n in range(2, 7) for d in (1., 4.)))
    mixed()
