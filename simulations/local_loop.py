"""T89. Limited transport tests and three cyclic orders with local recoil."""
from collections import defaultdict
from itertools import product
from math import pi, cos, sqrt
import numpy as np
from scipy.sparse import eye, kron, bmat, csr_matrix
from scipy.sparse.linalg import expm_multiply


def ports(L, d):
    # Frame operator after dephasing the two seed projectors by ring energy.
    k = np.arange(L)
    fourier = np.exp(2j*pi*np.outer(k,k)/L)/sqrt(L)
    g = fourier[[0,d]]
    frame = g.conj().T@g/2
    frame *= (k[:,None]==k) | (k[:,None]+k==L)
    mu = np.linalg.eigvalsh(frame)[0]
    assert abs(mu-min([1.] + [1-abs(cos(2*pi*j*d/L))
                            for j in range(1,(L+1)//2)])/L)<1e-12
    print("port frame L,d, minimum", L,d,mu)
    T = np.roll(np.eye(L),1,axis=0)
    K = T+T.T
    # Change sign of one standing wave. At d=3 on six sites both ports miss it.
    v = np.sin(2*pi*k/L)
    v /= np.linalg.norm(v)
    V = np.eye(L)-2*np.outer(v,v)
    assert np.allclose(K@V,V@K)
    assert np.linalg.norm(V-np.eye(L),2)>1.99
    omega = np.eye(L)
    for s in (+1,-1):
        P = np.linalg.matrix_power(T,s)
        # Slots ordered as load and vacuum in each of two orthogonal placements.
        seed = np.stack([np.kron(omega[0],omega[d]),
                         np.kron(omega[d],omega[0])])/sqrt(2)
        def test(guess):
            M = np.kron(guess.T@P,guess.T@P@V)
            return abs(sum(v@M@v for v in seed))**2
        p = test(P)
        a = (V[0,0]+V[d,d])/2
        assert abs(p-abs(a)**2)<1e-12 and test(P.T)<1e-12
        z = 1 if a>=0 else -1
        assert mu*np.linalg.norm(V-z*np.eye(L),2)**2 <= 2*(1-sqrt(p))+1e-12
        if L==6 and d==3:
            assert abs(p-1)<1e-12


def switch(s, phase, capacity):
    """Local unitary. j+r is conserved as an ordinary integer, even at wrap."""
    l = capacity+1
    H = kron(eye(3),kron(np.array([[1.,1.],[1.,-1.]])/sqrt(2),eye(l)))
    destinations,weights,charges = [],[],[]
    for j,b,r in product(range(3),range(2),range(l)):
        q = j+r
        groups = [a for a in range(3) if 0<=q-a<=capacity]
        end = groups[(groups.index(j)+s*b)%len(groups)]
        destinations.append((2*end+b)*l+q-end)
        weights.append(phase if b else 1.)
        charges.append(q)
    assert sorted(destinations)==list(range(6*l))
    assert np.array_equal(np.array(charges)[destinations], charges)
    P = csr_matrix((weights,(destinations,np.arange(6*l))),shape=(6*l,6*l))
    U = (H@P@H).tocsr()
    assert np.linalg.norm((U.conj().T@U-eye(6*l)).toarray())<1e-11
    return U


def distribution(s, phase, tape, capacity):
    """Three independent switches. tape(j) returns amplitudes keyed by r."""
    l = capacity+1
    U = switch(s,phase,capacity)
    source = defaultdict(complex)
    for a in range(3):
        j = tuple((i+a)%3 for i in range(3))
        for r, amp in tape(j).items():
            assert all(2 <= j[i]+r[i] <= capacity for i in range(3))
            source[tuple(2*x*l+y for x,y in zip(j,r))] += amp/sqrt(3)
    assert abs(sum(abs(z)**2 for z in source.values())-1)<1e-12
    out = defaultdict(complex)
    cols = U.tocsc()
    rows = [list(zip(cols.indices[i:j],cols.data[i:j]))
            for i,j in zip(cols.indptr,cols.indptr[1:])]
    for channels,c in source.items():
        for route in product(*(rows[t] for t in channels)):
            ends, z = zip(*route)
            out[ends] += c*z[0]*z[1]*z[2]
    counts = defaultdict(float)
    for ends,c in out.items():
        counts[tuple(t//l for t in ends)] += abs(c)**2
    assert abs(sum(counts.values())-1)<1e-11
    return counts


def signed(counts):
    total, contrast = 0.,0.
    for row,p in counts.items():
        if len({j//2 for j in row})==3:
            total += p
            contrast += (-1)**(sum(row)%2)*p
    assert abs(total-.25)<1e-11
    return contrast


def check_tape(tape,capacity,visibility):
    for s in (-1,1):
        left,right = [distribution(s,phase,tape,capacity) for phase in (1,-1)]
        assert abs(signed(left)-visibility/4)<1e-11
        assert abs(signed(right)+visibility/4)<1e-11
        tv = sum(abs(left[k]-right[k]) for k in left.keys()|right.keys())/2
        assert abs(tv-visibility/4)<1e-11


def graph(N):
    vertices = [(a,b,N-a-b) for a in range(N+1) for b in range(N-a+1)]
    index = {v:i for i,v in enumerate(vertices)}
    A = np.zeros((len(vertices),)*2)
    for i,v in enumerate(vertices):
        for j in range(3):
            w = tuple(v[t]+3*(t==j)-1 for t in range(3))
            if w in index:
                A[i,index[w]] += 1/6
                A[index[w],i] += 1/6
    eig,U = np.linalg.eigh(A)
    r = abs(U[:,-1])
    lam = eig[-1]
    assert abs(r@A@r-lam)<1e-12
    assert lam < 1 and lam <= cos(pi/(N//2+2))+1e-12
    support = {tuple(2+c for c in v):a for v,a in zip(vertices,r) if a>1e-14}
    if N<=9:
        check_tape(lambda _:support,N+4,lam)
    print("order-independent counters, excess N, max visibility, TV",N,lam,lam/4)


def encoded(j):
    return {tuple(2-t for t in j):1.}


def blank():
    # Equal phase on each shifted route. Blank cancels a stationary offset.
    for s in (-1,1):
        def scan(phi):
            return 4*sum((1j)**i*signed(distribution(
                s,np.exp(1j*(.21+s*phi-i*pi/2)/3),encoded,2)) for i in (0,1))
        base = scan(0)
        assert abs(base-np.exp(.21j))<1e-11
        assert abs(scan(pi/2)/base-1j*s)<1e-11


def autonomous():
    # Reduced j+r=2 subspace of each switch. Three switches touch separate cells.
    init = np.zeros(6**3)
    perm = []
    for a in range(3):
        perm.append(np.ravel_multi_index(tuple(2*((i+a)%3) for i in range(3)),(6,)*3))
    init[perm[0]]=1
    F = np.eye(len(init),dtype=complex)
    F[np.ix_(perm,perm)] = np.exp(2j*pi*np.outer(np.arange(3),np.arange(3))/3)/sqrt(3)
    J = eye(6)
    for s in (-1,1):
        ix = [((2*j+b)*3+2-j) for j in range(3) for b in range(2)]
        W = switch(s,-1,2)[ix,:][:,ix]
        gates = [csr_matrix(F),kron(W,eye(36)),kron(J,kron(W,J)),kron(eye(36),W)]
        # Walking backward applies the adjoints without retaining an order mark.
        H = [[None]*5 for _ in range(5)]
        for i,g in enumerate(gates):
            H[i+1][i] = sqrt((i+1)*(4-i))*g/4
            H[i][i+1] = H[i+1][i].conj().T
        chain = bmat(H,format='csr')
        expected = init
        for g in gates:
            expected = g@expected
        states = expm_multiply(-1j*chain,np.r_[init,np.zeros(4*len(init))],
                               start=0,stop=2*pi,num=3)
        for t,row in zip((0,pi,2*pi),states):
            stop = row[-len(init):]
            q = np.sin(t/4)**8
            assert np.linalg.norm(stop-q**.5*expected)<1e-11
        counts = {idx:abs(expected[i])**2 for i,idx in
                  enumerate(np.ndindex(6,6,6))}
        assert abs(signed(counts)+.25)<1e-11
        print("orientation, endpoint probabilities",s,
              np.sum(abs(states[:,-len(init):])**2,axis=1))


def joint():
    from common_source import clicks, compare
    broad = compare(16,56,503,(96,192))[:,:2]
    stop = [broad,*clicks(96)]
    # Dark hypotheses differ only in the output register phase. Mechanical
    # packets and the sign record are retained in the joint data.
    for s in (1,-1):
        probs = [distribution(s,p,encoded,2) for p in (1,-1)]
        for kind in stop:
            for rates in kind:
                obs = []
                for row in probs:
                    signs = [y*row.get(out,0.) for out in product(range(6),repeat=3)
                             for y in rates]
                    obs.append(np.array([1-sum(rates),*signs]))
                tv = abs(obs[0]-obs[1]).sum()/2
                assert max(abs(t.sum()-1) for t in obs) < 1.e-12
                assert abs(tv-sum(rates)/4)<1.e-14
                print('orientation, joint yield, TV with all misses',s,sum(rates),tv)


if __name__ == '__main__':
    for args in [(6,1),(6,3),(8,3),(12,5)]:
        ports(*args)
    for N in [0,1,2,3,4,6,9,12,18]:
        graph(N)
    check_tape(encoded,2,1.)
    blank()
    autonomous()
    joint()
