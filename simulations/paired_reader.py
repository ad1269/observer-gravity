"""T58. Evolve the two-site signed wave experiment with the T57 reader."""
from itertools import combinations
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply

a, b, gap, J = .75, .5, .55, .25
d = b*b/a
L = np.array([[gap+J,-J],[-J,gap+J]])
frequencies, modes = np.linalg.eigh(L)
frequencies = np.sqrt(frequencies)


def one_body(v):
    psi = 1-d*v
    k = (L@v)/psi
    r = np.sqrt(psi[1]/psi[0])
    B = np.vstack([[np.sqrt(J)*r,-np.sqrt(J)/r], np.diag(np.sqrt(gap/psi))])
    np.testing.assert_allclose(B.T@B, L+d*np.diag(k), atol=1e-14, rtol=0)
    assert abs(a*k.sum()-b*b*k@v)<1e-14
    F = np.block([[np.zeros((2,2)),B.T],[B,np.zeros((3,3))]])
    # All 10 states of two fermions in five orbitals, including the zero mode.
    pairs = list(combinations(range(5),2))
    wedge = np.zeros((25,10))
    for col,(i,j) in enumerate(pairs):
        wedge[5*i+j,col], wedge[5*j+i,col] = 1., -1.
    wedge /= np.sqrt(2)
    HF = wedge.T@(np.kron(F,np.eye(5))+np.kron(np.eye(5),F))@wedge
    w2, basis = np.linalg.eigh(B.T@B)
    W = (basis*np.sqrt(w2)) @ basis.T
    ev, vec = np.linalg.eigh(HF)
    assert abs(ev[0]+np.trace(W))<1e-12
    return k, W, HF, vec[:,0]


def wave(p, k, source):
    # Exact compression onto levels 0..p of each unloaded normal mode.
    # Use one extra level on each side of the quadratic products.
    n = p+2
    c = np.diag(np.sqrt(np.arange(1,n)),1)
    x = np.array([np.kron(c+c.T,np.eye(n)),np.kron(np.eye(n),c+c.T)])
    X = np.einsum('ij,jkl->ikl',modes/np.sqrt(2*frequencies),x)
    bare = (frequencies@(np.indices((n,n)).reshape(2,-1)+.5))
    H = np.diag(bare)
    for t, u in zip(k,X):
        H += d*t/2*(u@u)
        if source:
            H -= np.sqrt(2)*b*t*u
    keep = np.arange(n*n).reshape(n,n)[:-1,:-1].ravel()
    return H[np.ix_(keep,keep)]


def branch(p,g,sign,paired):
    v = sign*np.array([.5,-.5])
    _, W0, HF0, f0 = one_body(0*v)
    k, W, HF, f = one_body(v)
    displacement = np.sqrt(2)*b*v
    w = np.sqrt(np.linalg.det(W0)*np.linalg.det(W))/np.linalg.det((W0+W)/2)
    w *= np.exp(-.5*displacement@np.linalg.solve(
        np.linalg.inv(W)+np.linalg.inv(W0),displacement))
    if paired:
        w *= abs(f0@f)
    else:
        # Remove the fermions. Retain the source-dependent zero-point cost.
        HF0, HF = [np.array([[-np.trace(W0)]])]*2
        f0, f = np.ones(1), np.ones(1)

    def model(load, fermions):
        heads = [wave(p,load,True),wave(p,load,False),fermions]
        H = sp.csr_matrix((1,1))
        vacuum = np.ones(1)
        energy = a*load.sum()
        for head in heads:
            H = sp.kronsum(sp.csr_matrix(head),H,format='csr')
            ev, vec = np.linalg.eigh(head)
            vacuum = np.kron(vacuum,vec[:,0])
            energy += ev[0]
        return H+a*load.sum()*sp.eye(H.shape[0]),vacuum,energy

    H0, x, E0 = model(0*k,HF0)
    H1, y, E1 = model(k,HF)
    # Anchor the ready ray for both arms.
    if x[np.argmax(abs(x))]<0:
        x = -x
    assert abs(E0)<1e-12 and abs(abs(x@y)-w)<{1:.016,2:.002,3:.0001,4:.00001}[p]
    # Rotate the two endpoints into arm coordinates, absorbing the phase.
    # In one arm the odd endpoint is stationary and the even couples to
    # the middle by sqrt(2)*g/w. Reconstruct the transmitted amplitude.
    hop = (np.sqrt(2)*g/w)*sp.eye(len(x))
    H = sp.bmat([[H0,hop],[hop,H1]],format='csr')
    T = np.pi/(np.sqrt(2)*g)
    mid,end = expm_multiply(-1j*T/2*H,np.r_[x,0*x],start=1,stop=2,num=2)
    arm = abs(y@mid[len(x):])**2/2
    out = (end[:len(x)]-x)/2
    assert abs(np.linalg.norm(end)-1)<1e-9
    return out,arm,E1,w,(H0,H1,x,T)


def check(p,g,paired):
    x,arm,E,w,first = branch(p,g,1,paired)
    y,arm2,E2,w2,second = branch(p,g,-1,paired)
    np.testing.assert_allclose([arm,E,w],[arm2,E2,w2],atol=1e-10,rtol=0)
    # P0 and P1 for phase zero. A pi phase swaps the bits exactly.
    good, bad = [np.linalg.norm((x+sign*y)/2)**2 for sign in (1,-1)]
    print('paired, p, g, arm, ground energy, w, P0, P1',
          paired,p,g,arm,E,w,good,bad)
    if p == 1:
        # Independently evolve all six controller labels and both phases.
        H0,H1,ready,T = first
        U = np.array([[1.,1.],[1.,-1.]])/np.sqrt(2)
        for phase in (1,-1):
            hop = np.zeros((6,6))
            hop[2:4,:2] = np.diag([1,phase])@U
            hop[4:,2:4] = U
            H = sp.block_diag([H0,H0,H1,second[1],H0,H0],format='csr')
            H += (g/w)*sp.kron(hop+hop.T,sp.eye(len(ready)),format='csr')
            state = expm_multiply(-1j*T*H,np.kron(np.eye(6)[0],ready))
            expected = np.array([x+phase*y,x-phase*y])/2
            np.testing.assert_allclose(state.reshape(6,-1)[4:],expected,
                                       atol=1e-10,rtol=0)
    return good, E


if __name__ == '__main__':
    np.random.seed(57)  # Krylov norm estimation
    for p,g in [(1,.05),(2,.05),(3,.05),(3,.03),(4,.03)]:
        good, E = check(p,g,True)
    check(3,.03,False)
    cold, shift = check(4,.03,False)
    assert abs(E)<1e-5 and good>.999 and shift>.01 and cold<good-.1
