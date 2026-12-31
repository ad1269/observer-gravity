"""T72. Autonomous transfer meter and P01 ambiguity. Reference gap = hbar = 1."""
from collections import deque
from math import comb, pi
import numpy as np
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply

M, J, W = 6, 1., 1.5
time = pi*M/(2*J)
tol = 2.e-10


def cell():
    # Dimer basis 00,01,10,11. Gauge loop basis circulations 0,1.
    n = np.diag([0., 1.])
    plus = np.array([[0., 0.], [1., 0.]])
    d = (3*(np.kron(n, np.eye(2))+np.kron(np.eye(2), n))
         - np.kron(plus, plus.T) - np.kron(plus.T, plus) - np.kron(n, n))
    b = plus+plus.T
    loop = 9/20*4*n - 6/5*b + 3/5*np.eye(2)
    g = np.array([2., 1.])/np.sqrt(5)
    x = np.array([-1., 2.])/np.sqrt(5)
    e = np.eye(4)
    u, v = (e[1]+e[2])/np.sqrt(2), (e[1]-e[2])/np.sqrt(2)
    def ket(a,j,r):
        return np.kron(np.eye(2)[a],np.kron(j,r))
    code = np.array([ket(0,e[0],g), ket(1,e[0],g), ket(0,u,g),
                     ket(0,e[0],x), ket(0,v,g), ket(0,e[3],g)]).T
    h = (np.kron(n,np.eye(8)) + np.kron(np.eye(2),np.kron(d,np.eye(2)))
         + np.kron(np.eye(8),loop))
    assert np.linalg.norm(h@code-code*np.arange(6)) < tol
    assert np.linalg.norm(code.T@code-np.eye(6)) < tol
    print("physical target energies", np.diag(code.T@h@code))
    print("loop electric, magnetic changes", (x@n@x-g@n@g)*9/5,
          -6/5*(x@b@x-g@b@g))
    assert np.linalg.norm(loop@n-n@loop) > 1


def word(k):
    return (1 << k)-1


def seed(k, inside):
    # Outside slots, buffer slots, inside reserve, target, route flag, meter
    return (0,0,k,0,0,0) if inside else (word(k),0,0,0,0,0)


last = {}
for level in range(1,6):
    for internal in [0,1]:
        before = (0,level,0,0) if internal else (word(level),0,0,0)
        after = (0,0,level,internal)
        last[before], last[after] = after, before


def gate(i, data):
    s,c,b,t,f,z = data
    if i == 5:
        return (s, *last.get((c,b,t,f), (c,b,t,f)), z)
    delta = ((s >> i) & 1) - ((c >> i) & 1)
    if delta and abs(z+delta) <= 5:
        return (s ^ (1<<i), c ^ (1<<i), b,t,f,z+delta)
    return data

def check():
    # Close data under all six gates independent of rail position.
    starts = [seed(0,0)]+[seed(k,a) for k in range(1,6) for a in [0,1]]
    keys, queue = {}, deque(starts)
    while queue:
        state = queue.popleft()
        if state not in keys:
            keys[state] = len(keys)
            queue.extend(gate(i,state) for i in range(M))
    size = len(keys)
    lab = np.array([c.bit_count()+b+t for s,c,b,t,f,z in keys])
    outside = np.array([s.bit_count() for s,c,b,t,f,z in keys])
    read = np.array([z for s,c,b,t,f,z in keys])
    bare = lab+outside
    blocks = [[None]*(M+1) for _ in range(M+1)]
    for i in range(M+1):
        blocks[i][i] = sp.diags(bare+W+J)
        if i == M:
            continue
        perm = np.array([keys[gate(i,d)] for d in keys])
        assert np.array_equal(perm[perm],np.arange(size))
        for conserved in [bare, lab-read, outside+read]:
            assert np.array_equal(conserved[perm],conserved)
        g = sp.csr_matrix((np.ones(size),(perm,np.arange(size))),shape=(size,size))
        blocks[i+1][i] = blocks[i][i+1] = J/M*np.sqrt((i+1)*(M-i))*g
    h = sp.bmat(blocks,format="csr")
    v = np.zeros((h.shape[0],len(starts)),dtype=complex)
    v[[keys[s] for s in starts],np.arange(len(starts))]=1
    ini = (v.conj()*(h@v)).sum(axis=0).real
    assert np.max(abs(np.linalg.norm(h@v-v*ini,axis=0)**2-J**2/M)) < tol
    print("joint orbit dimensions",h.shape,"terminal time",time)
    for j,x in enumerate(expm_multiply(-1j*time*h,v,start=0,stop=1,num=3)):
        prob = abs(x.reshape(M+1,size,-1))**2
        assert np.max(abs((x.conj()*(h@x)).sum(axis=0)-ini)) < tol
        assert np.max(abs((lab-read)@prob.sum(axis=0)-lab[[keys[s] for s in starts]])) < tol
        if j == 1:
            law = np.array([comb(M,i) for i in range(M+1)])/2**M
            assert np.max(abs(prob.sum(axis=1)-law[:,None])) < tol
    print("gap, net imported, inner conversion, max amplitude error")
    expected = np.zeros_like(x)
    for col,state in enumerate(starts):
        n = bare[keys[state]]
        dest = (0,0,0,n,int(state[2]>0),state[0].bit_count())
        expected[M*size+keys[dest],col] = (-1j)**M*np.exp(-1j*time*(n+J+W))
    errs = np.linalg.norm(x-expected,axis=0)
    assert max(errs)<tol
    out = read@prob.sum(axis=0)
    for k in range(1,6):
        print(k, out[2*k-1], out[2*k], max(errs[2*k-1:2*k+1]))

    # Opposite spin eigenstates, with zero vs five internal units.
    # Their conversion differs, but outside slots, meter and clock position agree.
    waves = []
    for k,sign in [(0,-1),(5,1)]:
        y = np.zeros((M+1,size))
        state = seed(k,1)
        for j in range(M+1):
            y[j,keys[state]] = sign**j*np.sqrt(comb(M,j)/2**M)
            if j < M:
                state = gate(j,state)
        energy = W+J+k+sign*J
        assert np.linalg.norm(h@y.ravel()-energy*y.ravel())<tol
        assert np.linalg.norm(y*(outside**2+read**2)) < tol
        waves.append(y)
    assert np.linalg.norm((waves[0]**2-waves[1]**2).sum(axis=1)) < tol
    D = np.repeat(np.arange(M+1)-M/2,size)
    # A phase kick and clock position at T/2 recover the switch energy.
    for y,sign in zip(waves,[-1,1]):
        z = expm_multiply(-.5j*time*h,np.exp(-.5j*pi*D)*y.ravel())
        assert abs((2*J/M)*(D@abs(z)**2)-sign*J)<tol
    print("stationary ambiguity, with clock intervention, prepared entrance",
          5+2*J,5,5)


if __name__ == "__main__":
    cell()
    check()
