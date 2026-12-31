"""T68. Autonomous local closed-cut interferometer on a dynamical plaquette.

One number-conserving head, a locked battery and five-state curl flag.
Compare the direct Hamiltonian evolution to undisturbed free evolution.
Run python3 check.py flux_reader. No random inputs.
"""
from itertools import product
from math import comb, pi
import numpy as np
import scipy.sparse as sp
from scipy.sparse.linalg import expm_multiply

J, W = 1., 1.5                # hopping norm and battery capacity
NFLAG = 5
I = np.eye(2)
HAD = np.array([[1., 1.], [1., -1.]])/np.sqrt(2)


def plaquette(q, n, h, angle):
    """Loop lambda=k*h. Hard electric cutoff n on every link.

    h=1 gives a truncated U(1) rotor. h=1/m is the finite-difference
    model of a noncompact loop with the same unit matter charge.
    """
    m = round(1/h)
    assert abs(m*h-1)<1.e-13
    basis = []
    for k, a in product(range(-m*n, m*n+1), range(q+1)):
        links = np.array([k+m*a, k+m*q, k, k])
        assert np.array_equal(links-np.roll(links,1), m*np.array([a,q-a,-q,0]))
        if max(abs(links))<=m*n:
            basis.append((k,a))
    lam = np.array([k*h for k,_ in basis])
    elec = [((k*h+a)**2+(k*h+q)**2+2*(k*h)**2)/2 for k,a in basis]
    bare = np.diag(np.array(elec)+1/h**2)
    shift = np.zeros_like(bare)
    for j,(k,a) in enumerate(basis):
        if (k+1,a) in basis:
            shift[basis.index((k+1,a)),j] = -1/(2*h**2)
        if q:
            bare[basis.index((k,1-a)),j] = -.37
    # Conjugating at a prefix changes the magnetic shift and nothing else.
    def field(flag):
        forward = np.exp(-1j*angle*flag*h)*shift
        return bare+forward+forward.conj().T
    for r in range(-2,3):
        d = np.exp(-1j*angle*r*lam)
        assert np.linalg.norm(field(r)-d[:,None]*field(0)*d.conj()[None,:]) < 1.e-10
    return lam, field


def gates(lam, q, omit, offsets):
    # Order of indices at fixed position is head bit, memory, flag, field.
    n = len(lam)
    blank = sp.eye(4*NFLAG*n,format="csr")
    had = sp.kron(HAD,sp.eye(2*NFLAG*n),format="csr")
    copy = sp.kron(np.eye(4)[[0,1,3,2]],sp.eye(NFLAG*n),format="csr")

    angle = pi/len(offsets)

    def touch(s, v, offset):
        trans = np.roll(np.eye(NFLAG),s,axis=0)
        phase = sp.diags(np.exp(-1j*angle*(s*v+offset)))
        arm = sp.kron(sp.eye(2),sp.kron(trans,phase))
        return sp.block_diag([sp.eye(2*NFLAG*n),arm],format="csr")

    steps = [had]
    for first, second in offsets:
        steps.extend([touch(1,lam+q,first),blank,
                      blank if omit else touch(-1,lam,second),blank])
    return steps+[had,copy]+[blank]*3


def experiment(q, n=2, h=1., compensate=True, omit=False, offsets=((0.,0.),)):
    K = len(offsets)
    assert K == 1 or not omit
    M = 6+4*K
    lam, field = plaquette(q,n,h,pi/K)
    size = len(lam)
    f0 = field(0)
    energy, vec = np.linalg.eigh(f0)
    # Fix the phases in the two-level preparation across LAPACK builds.
    assert abs(vec[0,:2]).min()>1.e-6
    vec[:,:2] *= np.conj(vec[0,:2])/abs(vec[0,:2])
    init = (vec[:,0]+1j*vec[:,1])/np.sqrt(2)   # nonstationary loop
    state = np.zeros((M+1,2,2,NFLAG,size),complex)
    state[0,0,0,2] = init
    diag = sp.block_diag([field(r if compensate else 0) for r in range(-2,3)])
    joint = sp.kron(sp.eye((M+1)*4),diag,format="csr")
    # Work on the invariant subspace j+b=M.
    clock = np.arange(M+1)*W/M
    battery = clock[::-1]
    joint += sp.kron(sp.diags(clock+battery),sp.eye(4*NFLAG*size),format="csr")
    for j,gate in enumerate(gates(lam,q,omit,offsets)):
        hop = J*np.sqrt((j+1)*(M-j))/M
        forward = sp.csr_matrix(([hop],([j+1],[j])),shape=(M+1,M+1))
        link = sp.kron(forward,gate,format="csr")
        joint += link + link.getH()
    assert sp.linalg.norm(joint-joint.getH()) < 1.e-11
    psi = state.ravel()
    t = pi*M/(2*J)
    e0 = np.vdot(psi,joint@psi).real
    assert abs(e0-(energy[:2].mean()+W)) < 1.e-10
    assert abs(np.linalg.norm(joint@psi-e0*psi)**2 -
               (J**2/M+(energy[1]-energy[0])**2/4)) < 1.e-9
    mid, end = expm_multiply(-1j*joint,psi,start=0,stop=t,num=3)[1:]
    assert abs(np.vdot(end,joint@end).real-e0)<1.e-8
    assert abs(np.linalg.norm(end)-1)<1.e-9
    mid = mid.reshape(state.shape)
    end = end.reshape(state.shape)
    if compensate:
        prob = np.sum(abs(mid)**2,axis=(1,2,3,4))
        np.testing.assert_allclose(prob,[comb(M,j)/2**M for j in range(M+1)],
                                   rtol=0,atol=1.e-9)
        assert abs(prob@battery-W/2)<1.e-9
    free = (vec[:,0]*np.exp(-1j*t*energy[0])+1j*vec[:,1]*np.exp(-1j*t*energy[1]))/np.sqrt(2)
    bit = np.linalg.norm(end[M,:,q])**2
    clean = abs(np.vdot(free,end[M,q,q,2]))**2
    if compensate and not omit:
        expected = np.cos(pi*np.sum(offsets)/(2*K))**2
        assert abs(bit-expected)<1.e-9 and abs(clean-expected)<1.e-9
        if not np.any(offsets):
            ideal = (-1j)**M*np.exp(-1j*t*W)*free
            assert np.linalg.norm(end[M,q,q,2]-ideal)<1.e-9
    if omit and compensate:
        assert abs(bit-.5)<1.e-9
    return bit,clean


def routing():
    # Prefix flags for a rectangular cube, face-by-face, in d=2..5.
    # A cut link is identified by its inner site and outward direction.
    for d in range(2,6):
        frontier = []
        for side in [2,4,8]:
            flags = {}
            peak = touched = 0
            for axis,sign in product(range(d),(-1,1)):
                for rest in product(range(side),repeat=d-1):
                    x = list(rest)
                    x.insert(axis,0 if sign<0 else side-1)
                    x[axis] -= int(sign<0)  # lower endpoint for positive link
                    for b in range(d):
                        if b==axis:
                            continue
                        for off in [0,-1]:
                            p = x.copy()
                            p[b] += off
                            label = (tuple(p),min(axis,b),max(axis,b))
                            c = (1 if axis<b else -1)*(1 if off==0 else -1)
                            r = flags.get(label,0)+sign*c
                            assert abs(r)<=2
                            if r:
                                flags[label] = r
                            else:
                                flags.pop(label)
                    peak = max(peak,len(flags))
                    touched += 1
            assert not flags and touched==2*d*side**(d-1)
            frontier.append(peak)
        print("d, max active flags at side 2,4,8",d,frontier)


if __name__ == "__main__":
    routing()
    print("q, h, P(correct return), P(clean transfer), no compensation, missing link")
    for q,h in product([0,1],[1.,.5,.25]):
        a = experiment(q,h=h)
        b = experiment(q,h=h,compensate=False)
        c = experiment(q,h=h,omit=True)
        print(q,h,*a,b,c)
        assert b[1]<.999
        if h==1:
            print("per-contact offset .05",experiment(q,h=h,offsets=[(.05,.05)]))
    # Verify dynamics with three complete passes and fixed nonuniform offsets.
    for q in (0,1):
        print("three passes", q, experiment(q,offsets=np.zeros((3,2))),
              experiment(q,offsets=[(.03,.07),(-.02,.06),(.01,-.03)]))
    # Analytic Gaussian characteristic function. Each contact has unit signal
    # coefficient before sharing its angle over independent passes.
    for N in [2,10,100,1000]:
        probs = []
        for K in (1,N,N*N):
            v = (pi*.02)**2*N/K
            probs.append(-.5*np.expm1(-.5*v))
        assert probs[0]>probs[1]>probs[2]
        print("contacts, iid sigma=.02 error for K=1,N,N^2",N,probs)
    # A shared static offset on each link survives every repeated scan.
    for K in (1,2,4):
        covariance = .02**2*np.ones((K,K))
        theta = np.full(K,pi/K)
        assert abs(theta@covariance@theta-(.02*pi)**2) < 1.e-14
