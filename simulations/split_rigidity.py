"""T94. Midpoint rigidity checks for split interaction strengths."""
from itertools import product
import numpy as np
from hidden_stress import B,GAPS,RING,OMEGA,ground
from relational_faces import Z,X,tensor

BITS=np.array(list(product((0,1),repeat=3)))
A=GAPS[:3]
D=np.array([.2,.9,1.])
J=OMEGA/2


def bound(U,c,W):
    p=abs(U[0,0])**2
    block=tensor([U]*3)
    upper=1-3*p*(1-p)
    cats=[0,7]
    groups=[cats]+[[q] for q in range(1,7)]
    for i,j in product(groups,repeat=2):
        val=np.linalg.norm(block[np.ix_(i,j)],ord=2)**2
        assert val<upper+1.e-12
        if i==cats and j==cats:
            assert abs(val-upper)<1.e-12
    vals=np.sort(np.r_[0.,D-A,A-D])
    rho=.5*min(c)*min(np.diff(vals))
    r=3*J**2*p*(1-p)
    return rho**2/(4*W)*r/(W**2+r)


def local(U,c):
    def test(ds):
        d=np.diag((BITS-.5)@ds)
        L=tensor([U]*3)
        H=np.block([[c[0]*d-.2*np.eye(8),-J*L],[-J*L.conj().T,c[1]*d+.2*np.eye(8)]])
        v=np.linalg.eigvalsh(H)
        return v[0],np.ptp(v)
    l,w=test(A)
    r,t=test(D)
    m,_=test((A+D)/2)
    cost=m-(l+r)/2
    assert cost>=bound(U,c,max(w,t))-1.e-12
    return cost


def check():
    rng=np.random.default_rng(9401)
    for _ in range(128):
        U=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
        assert local(U,rng.uniform(.6,1.4,2))>1.e-10
    for link in (Z,X):
        assert abs(local(link,[.8,1.2]))<1.e-12
    g=.12
    c=np.hypot(1+g*np.array([-1,1]),g/2)
    angles=np.arctan2(g/2*np.array([-1,1]),1+g*np.array([-1,1]))
    half=np.diff(angles)[0]/2
    U=np.eye(2)*np.cos(half)+Z@X*np.sin(half)
    W=2*(4*(J+RING)+max(c)*sum(GAPS)/2)
    floor=bound(U,c,W)
    states=[ground(g,x)[0] for x in (A,(A+D)/2,D)]
    cost=states[1]-.5*(states[0]+states[2])
    print('p, full width allowance, lower bound, ring excess',U[0,0]**2,W,floor,cost)
    assert 0<floor<=cost
    # Common axis condition is load-bearing. In the one-spin-flip subspace
    # an entangling link can act arbitrarily without changing the aligned minimum.
    from scipy.linalg import expm
    R=np.zeros((8,8))
    R[1,2]=R[2,1]=.4
    link=expm(1j*R)
    assert abs(link[2,1])>.3
    def e0(ds):
        diag=np.diag((BITS-.5)@ds)
        H=np.block([[c[0]*diag,-J*link],[-J*link.conj().T,c[1]*diag]])
        return np.linalg.eigvalsh(H)[0]
    assert abs(e0(A)-e0(D))<1.e-12


if __name__=='__main__':
    check()
