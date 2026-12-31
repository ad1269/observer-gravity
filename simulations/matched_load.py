"""T63. Equal mean boundary fields can retain different quantum records.

Use python3 check.py matched_load on the five-site finite Dirichlet path.
"""
from itertools import combinations

import numpy as np
from scipy.optimize import root
from scipy.sparse import bmat, csr_matrix, eye, kron
from scipy.sparse.linalg import eigsh, expm_multiply


def basis(length, p):
    return [tuple(np.diff((-1,) + x) - 1)
            for x in combinations(range(p + length), length)]


def lower(states, i):
    index = {t: j for j, t in enumerate(states)}
    rows, cols, vals = [], [], []
    for j, t in enumerate(states):
        if t[i]:
            rows.append(index[t[:i] + (t[i] - 1,) + t[i+1:]])
            cols.append(j)
            vals.append(np.sqrt(t[i]))
    return csr_matrix((vals, (rows, cols)), shape=(len(states), len(states)))


class Path:
    """Total displaced-number cutoff. Store endpoints in sum and difference modes."""
    def __init__(self, p):
        states = basis(5, p)
        n = len(states)
        b, d, l, m, r = [lower(states, i) for i in range(5)]
        sites = [(b+d)/np.sqrt(2), l, m, r, (b-d)/np.sqrt(2)]
        edges = [sites[0], sites[-1]] + [y-x for x,y in zip(sites, sites[1:])]
        self.free = kron(sum(x.T @ x for x in edges), eye(2), format='csr')
        self.modes = [kron(x, eye(2), format='csr') for x in sites]
        self.counts = [(eye(n)+x.T) @ (eye(n)+x) for x in [l,m,r]]
        self.seed = np.random.default_rng(63).normal(size=2*n)
        out = {t:j for j,t in enumerate(basis(2,p))}
        inside = {t:j for j,t in enumerate(basis(3,p))}
        self.a = [out[t[:2]] for t in states]
        self.b = [inside[t[2:]] for t in states]
        self.shape = (len(out), len(inside), 2)
        self.click = [t[1] > 0 for t in out]

    def hamiltonian(self, loads):
        return self.free + sum(kron(x,h,format='csr') for x,h in zip(self.counts,loads))

    def ground(self, loads, init=None):
        H = self.hamiltonian(loads)
        (E,), v = eigsh(H, k=1, which='SA', v0=self.seed if init is None else init,
                        tol=3.e-14)
        v = v[:,0]
        assert np.linalg.norm(H @ v - E*v) < 1.e-10
        q = np.array([-v @ (x @ v) for x in self.modes])
        return np.r_[E,q[0]+q[-1],q], v

    def cut(self, v):
        C = np.zeros(self.shape)
        C[self.a,self.b] = v.reshape(-1,2)
        return C.reshape(self.shape[0],-1)

    def compare(self, a, b):
        A, B = self.cut(a), self.cut(b)
        rho, sigma = A @ A.T, B @ B.T
        def sqrt(h):
            d, v = np.linalg.eigh(h)
            return (v*np.sqrt(d.clip(min=0))) @ v.T
        F = np.linalg.svd(sqrt(rho) @ sqrt(sigma), compute_uv=False).sum()
        norm = np.linalg.svd(A.T @ B, compute_uv=False).sum()
        D = np.abs(np.linalg.eigvalsh(rho-sigma)).sum()/2
        clicks = [np.diag(state)[self.click].sum() for state in [rho,sigma]]
        assert abs(F-norm) < 1.e-9
        assert abs(a@b) <= norm+1.e-10
        assert abs(clicks[0]-clicks[1]) <= D+1.e-10
        assert 1-F-1.e-10 <= D <= np.sqrt(max(0,1-F*F))+1.e-9
        return np.array([abs(a@b), F, norm, D, *clicks])


def loads(t, params=None):
    if params is None:
        p, d = [1,1,1], [1,-1,0]
    else:
        p, r = params[:3], params[3]
        d = [r,0,-r]
    return t*np.array([[[x,y],[y,x+1]] for x,y in zip(p,d)])


def matched(box,t,guess):
    x,a = box.ground(loads(t))
    # Match the three inner means and the removal moment.
    # Harmonic extension then matches both outer means and the energy.
    def residual(params):
        err = box.ground(loads(t,params),a)[0]-x
        return np.r_[err[3:6]/t,(err[1]-err[0])/t**3]
    sol = root(residual,guess,tol=1.e-9)
    y,b = box.ground(loads(t,sol.x))
    assert np.linalg.eigvalsh(loads(t,sol.x)).min()>0
    print('E flux deficits, params, mismatch',x,sol.x,max(abs(y-x)),flush=True)
    assert max(abs(y-x)) < 2.e-10
    data = box.compare(a,b)
    print('overlap F norm D clicks, scaled click difference',data,(data[5]-data[4])/t**2,flush=True)
    return sol.x, np.r_[x,data]


def translated(box):
    Z = np.diag([1.,0.])
    X = np.ones((2,2))/2
    O = np.zeros((2,2))
    x,a = box.ground([Z,X,O])
    y,b = box.ground([O,Z,X])
    data = box.compare(a,b)
    print('translation',x,y,data,flush=True)
    assert max(abs(x[:2]-y[:2])) < 1.e-11
    assert max(abs(x[2:]-y[:1:-1])) < 1.e-11
    return np.r_[x,data]


def mixer(box, t, params):
    # Truncated dynamics with a constant label coupling.
    ha, hb = loads(t), loads(t,params)
    x,a = box.ground(ha)
    _,b = box.ground(hb)
    A, B = box.hamiltonian(ha), box.hamiltonian(hb)
    target, initial = np.r_[0*b,b], np.r_[a,0*a]
    eps = .025
    V = eps*eye(len(a))
    joint = bmat([[A,V],[V,B]],format='csr')
    time = np.pi/(2*eps*abs(a@b))
    final = expm_multiply((-1j*time)*joint,initial)
    assert abs(np.linalg.norm(final)-1)<1.e-10
    assert abs(final.conj() @ (joint @ final) - x[0])<1.e-10
    prob = abs(target @ final)**2
    print('time, dressed success, static ceiling',time,prob,box.compare(a,b)[1]**2)
    return prob


if __name__ == '__main__':
    np.random.seed(63)
    base = np.array([1.,1.,1.,np.sqrt(19/40)])
    guess = base.copy()
    table, success = [], []
    for p in [8,10,12]:
        print('cutoff',p)
        box = Path(p)
        trans = translated(box)
        guess,res = matched(box,.1,guess)
        table.append(np.r_[trans,guess,res])
        if p <= 10:
            success.append(mixer(box,.1,guess))
    assert min(success) > .99997 and abs(success[1]-success[0]) < 1.e-8
    np.testing.assert_allclose(table[-2],table[-1],atol=2.e-8,rtol=0)
    assert .00025 < res[-3] < .00026
    assert .99998 < res[-4] < .99999
    for t in [.01,.005,.0025,.00125]:
        _,res=matched(Path(6),t,base)
        print('loss coefficient', (1-res[-4])/t**2)
    assert abs((res[-1]-res[-2])/t**2 - 1/20)<.002
    loss = .5*(np.sqrt(1/18)-np.sqrt(19/180))**2
    assert abs((1-res[-4])/t**2-loss)<.0002
