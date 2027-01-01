"""T103. Transport energy at an actual T100 turn coupled to two local spins."""
from dataclasses import replace
import numpy as np
from scipy.sparse import diags, eye, kron
from scipy.sparse.linalg import expm_multiply

from frontier_walk import history, prefix_steps
from self_model import Belief, Rig, TRAIN

X = np.array([[0., 1.], [1., 0.]])
Z = np.diag([1., -1.])
I = np.eye(2)
near, far = np.kron(Z, I), np.kron(I, Z)
field = -.19*np.kron(X, I) - .13*np.kron(I, X) + .17*near@far


def branch(fault=False, y=1):
    rig = Rig(2, 1, 3, 4)
    tape = TRAIN + (('build', 3, 2), ('probe', (0, y), (1, 1)),
                    ('probe', (0, 0), (1, 1)))
    def policy(s, cell):
        if fault and cell[0] == 'build':
            s = replace(s, shift=s.shift % 4 + 1)
        return rig.step(s, cell)
    return list(history(tape, Belief(), policy, to_wall=True))


def load(path, gain=.35, surcharge=0.):
    # Recover the actual positive-site turn from the local head configurations.
    k, = (j for j, (s, t) in enumerate(zip(path, path[1:]))
          if s.position == t.position == 16 and s.payload is None)
    n = len(path)
    assert path[k+1].payload is not None
    yread = path[k+1].payload[-1][1]
    walk = diags([-1., 2., -1.], [-1, 0, 1], shape=(n, n))
    # Laplacian of one turn is already part of the bare path Hamiltonian.
    v = np.zeros(n)
    v[k:k+2] = [1, -1]
    local = diags([v[:-1]*v[1:], v*v, v[:-1]*v[1:]], [-1, 0, 1])
    w = 1 + surcharge*yread
    return (kron(walk, eye(4)) + kron(eye(n), field)
            + kron(local, (w-1)*np.eye(4) + w*gain*near)).tocsr()


def propagate(h):
    start = np.zeros(h.shape[0])
    start[:4] = .5
    # Summing over path configurations traces out the controller and cells.
    a = expm_multiply(-1j*h, start, start=0., stop=440., num=12, traceA=-1j*h.trace())
    assert max(abs(np.sum(abs(a)**2, axis=1)-1)) < 2e-10
    e = np.sum(a.conj()*(h@a.T).T, axis=1)
    assert max(abs(e-e[0])) < 2e-10
    v = a.reshape((len(a), -1, 4))
    rho = v.transpose(0, 2, 1) @ v.conj()
    return np.trace(rho @ far, axis1=1, axis2=2).real, np.sum(abs(v[:, prefix_steps(17):])**2, axis=(1, 2))


def tests():
    good, wrong, zero = branch(), branch(True), branch(y=0)
    assert len(good) == len(wrong) == 664
    assert good[-1].archive[-1][2] == (1, 1)
    assert wrong[-1].archive[-1][2] == zero[-1].archive[-1][2] == (0, 0)
    assert [(s.position, s.opened, len(s.archive)) for s in good] == [
        (s.position, s.opened, len(s.archive)) for s in wrong]
    h = load(good)
    assert (h != load(wrong)).nnz == 0 and (h != load(zero)).nnz == 0
    assert (h != load(wrong, surcharge=.5)).nnz == 0
    assert (h != load(zero, surcharge=.5)).nnz == 0
    assert (h != load(good, surcharge=.5)).nnz > 0
    z, prob = propagate(h)
    free, _ = propagate(load(good, gain=0.))
    paid, _ = propagate(load(good, surcharge=.5))
    signal, split = abs(z-free), abs(z-paid)
    assert signal.max() > 1e-6 and split.max() > 1e-6 and prob[-1] > .01
    print('field dimension', h.shape, 'prefix at 440', prob[-1])
    print('max grid |far Z change| coupling vs free, extra cost vs equal:',
          signal.max(), split.max(), 'at', signal.argmax()*40, split.argmax()*40)


if __name__ == '__main__':
    tests()
