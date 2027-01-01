"""T91. Recover a graph, irregular cyclic markings and coupling ratios from a
stationary state. Use only two-counter reductions. Deterministic seed.
"""
import numpy as np
from itertools import product, combinations, permutations

SEED = 93091
EDGES = [(2,0,.6),(0,3,.48),(3,1,.52),(1,2,.4)]
GAPS = np.array([.44,.70,.96,1.7,1.9,2.1])
TAU = 2*np.pi
X = np.array([[0.,1.],[1.,0.]])
Z = np.diag([1.,-1.])
Y = 1j*X@Z


def spin(angle, sign, b, excited=False):
    c,d = np.sqrt((1+sign*b)/2), np.exp(1j*angle)*np.sqrt((1-sign*b)/2)
    return np.array([-d.conjugate(),c] if excited else [c,d])


def tensor(vs):
    x = np.array([1.])
    for v in vs:
        x = np.kron(x,v)
    return x


def history(angles,signs,edges,load=None):
    n,K = angles.shape
    h = np.indices((K,)*n).reshape(n,-1)
    psi = np.ones((K**n,1),complex)/np.sqrt(K**n)
    for e,(i,j,b) in enumerate(edges):
        for k in (range(3) if e==0 and load is not None else [-1]):
            v = spin(angles[i,h[i]],signs[j,h[j]],b,k==load)
            psi = (psi[:,:,None]*v.T[:,None,:]).reshape(K**n,-1)
    assert np.max(abs(np.sum(abs(psi)**2,axis=1)-K**(-n)))<1.e-14
    return psi.reshape((K,)*n+(-1,))


def reductions(psi):
    # C[i,j,b,a,a'] = K^2 rho_ij[a,b ; a',b].
    n,K = psi.ndim-1,psi.shape[0]
    C = {}
    for i,j in permutations(range(n),2):
        M = np.moveaxis(psi,[j,i],[0,1]).reshape(K,K,-1)
        C[i,j] = K*K*M@M.conj().transpose(0,2,1)
    return C


def decode(C,tol=1.e-8):
    result = {}
    for (i,j),M in C.items():
        K = len(M)
        different = np.max(abs(M-M[0]),axis=(1,2))>tol
        if not different.any():
            continue
        # Divide away every factor independent of the target mark, including
        # unknown local phase conventions. The other group is the opposite sign.
        A,B = M[0],M[np.flatnonzero(different)[0]]
        # A second balanced outgoing head may erase an antipodal pair.
        # On this promise the missing ratio is -1. Check it by phase closure.
        known = abs(B)>tol
        R = np.divide(A,B,out=-np.ones_like(A),where=known)
        assert np.max(abs(abs(R)-1))<tol
        # Choose the least singular three-mark calibration.
        abc = max(combinations(range(K),3),
                  key=lambda u:min(abs(R[a,b].imag)
                                   for a,b in combinations(u,2)))
        w = np.tan(np.angle(R)/2)
        vals = [w[a,b] for a,b in zip(abc,abc[1:]+abc[:1])]
        b2 = np.prod(vals)/sum(vals)
        assert 0<b2<1
        b = np.sqrt(b2)
        ray = (b+1j*w[0])/(b-1j*w[0])
        # Independent held-out ratios (including antipodal pairs).
        u = ray.conj()[:,None]*ray
        predicted = ((1+b)*u+(1-b))/((1-b)*u+(1+b))
        assert np.max(abs(predicted-R))<tol
        assert np.max(abs(M-np.where(different[:,None,None],B,A)))<tol
        result[i,j]=(b,ray,different)
    return result


def verify(angles,signs,edges,load=None):
    n,K=angles.shape
    state=history(angles,signs,edges,load)
    C=reductions(state)
    # Rephase each local pointer by an uncontrolled, reproducible phase.
    rng=np.random.default_rng(SEED+n)
    phase=np.exp(1j*rng.uniform(0,TAU,(n,K)))
    for (i,j) in C:
        C[i,j]*=phase[i,:,None]*phase[i,None,:].conj()
    result=decode(C)
    assert set(result)=={(i,j) for i,j,b in edges}
    errors=[]
    for i,j,b in edges:
        est,z,cls=result[i,j]
        assert np.all(cls==(signs[j]!=signs[j,0]))
        target=np.exp(1j*signs[j,0]*(angles[i]-angles[i,0]))
        errors.extend([abs(est-b),np.max(abs(z-target))])
    print('load, edges, max recovered parameter error',load,list(result),max(errors))
    assert max(errors)<1.e-10
    return state,C


def sample(n,K):
    rng=np.random.default_rng(SEED)
    theta=np.array([rng.permutation(TAU*(np.arange(K)+rng.uniform(-.23,.23,K))/K)
                    for _ in range(n)])
    signs=np.array([rng.permutation(np.where(np.arange(K)%2,-1,1)) for _ in range(n)])
    return theta,signs


def gap_test():
    # Reconstruct pairwise orthogonality from constant spectral diameter.
    for a,b,c in ((.3,.4,np.sqrt(.75)),(.5,.5,0.)):
        norms=np.array([np.linalg.norm([a*i,b*j,c]) for i,j in product([-1,1],repeat=2)])
        assert np.ptp(norms)<1.e-14
    # Constant gap on irregular faces, broken by a longitudinal contamination.
    angles,signs=sample(2,6)
    b=.6
    for err in (0.,.05):
        gaps=[]
        for t,s in product(angles[0],signs[1]):
            H=-.5*(.8*(np.cos(t)*X+np.sin(t)*Y)+b*s*(Z+err*X))
            gaps.append(np.diff(np.linalg.eigvalsh(H))[0])
            if not err:
                assert np.linalg.norm((H+.5*np.eye(2))@spin(t,s,b))<1.e-14
        print('tilt, gap spread',err,np.ptp(gaps))
        assert (np.ptp(gaps)>1.e-4)==bool(err)


if __name__=='__main__':
    gap_test()
    ang,sgn=sample(4,6)
    ring=EDGES
    verify(ang,sgn,ring)
    base,C=verify(ang,sgn,ring,0)
    for flavor in (1,2):
        alt,D=verify(ang,sgn,ring,flavor)
        assert max(np.max(abs(C[key]-D[key])) for key in C)<1.e-13
        # Full clock state equality follows by swapping matter factors.
        order=list(range(6))
        order[0],order[flavor]=order[flavor],order[0]
        swap=base.reshape(-1,*([2]*6)).transpose([0]+[i+1 for i in order])
        assert np.max(abs(swap.reshape(alt.shape)-alt))<1.e-14
    # Branching and missing outgoing contacts. No cycle prior in the decoder.
    verify(ang,sgn,[(2,0,.6),(2,3,.48),(1,2,.4)])
    bipartite=[(i,j,.55) for i in range(4) for j in (4,5)]
    verify(*sample(6,5),bipartite)
    # Uniform markings and a half turn, the singular case for tangent.
    verify(np.tile(TAU*np.arange(6)/6,(4,1)),sgn,[(2,0,.6),(2,3,.48),(1,2,.4)])
    verify(np.tile(TAU*np.arange(6)/6,(4,1)),sgn,ring)
