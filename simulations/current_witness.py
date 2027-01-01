"""T96–97. Real, finite T94 field and a single T95 mobile excitation.
Exact nested-derivative formula versus dense matrix propagation. The stationary
average uses sums grouped by equal gaps, independently checked on a small copy.
"""
from math import comb
import numpy as np
from hidden_stress import RING, OMEGA, field, B, ALPHA, GAPS, IDX
from return_clock import route, laps, project, freeze_probability
from relational_faces import X, Z

F=OMEGA/2
g=.12
z=np.array([1.,-1.])
c=np.hypot(1+g*z, .5*g)
gain=(c[0]-c[1])/c.sum()
probe=(B[2]*(1+g*z)+.5*g*ALPHA[2]*z)/c
I=np.eye
kron=np.kron

def array_ops(k):
    H,ops=field(4,k)
    H=H.toarray()
    zz=[a.toarray() for a in ops]
    # T94 all-lower spectators, in their transported spin frames.
    for i,d in zip(IDX,GAPS):
        H-=.5*d*(c.mean()*I(16)+.5*(c[0]-c[1])*zz[i])
    return H,zz

def loaded(h,V,U=None,target=2,held=False,k=RING,hop_gain=0.,load=0.):
    """Basis slot, field, storage. hop_gain multiplies edge energy by
    1+hop_gain*(Zleft+Zright)/2. Zero for the inverse theorem.
    """
    if U is None:
        U=I(len(h))
    n=len(h)
    m=1 if held else 8
    assert np.allclose(U.T@U,I(n)) and np.allclose(h,h.T) and np.allclose(V,V.T)
    edges=[] if held else route(target)
    L=np.zeros((1,1)) if held else laps(edges)
    F0,zz=array_ops(k)
    H=kron(I(m),kron(F0,I(n))+kron(I(16),h))
    for i in range(m):
        P=project(I(m)[i])
        H+=kron(P,kron(zz[i%4],V))
        if i==target:
            H+=load*kron(P,kron(I(16)+gain*zz[i%4],I(n)))
    for a,b,j in edges:
        A=I(16)+hop_gain*(zz[a%4]+zz[b%4])/2
        H+=j*kron(project(I(m)[a]-I(m)[b]),kron(A,I(n)))
    # Replace the flip on bond 0 precisely when the source slot is occupied.
    Q=kron(I(8),U-I(n))
    T=np.block([[0*Q,Q],[Q.T,0*Q]])
    H-=F*kron(project(I(m)[0]),T)
    A=kron(I(m),kron(zz[2],I(n)))
    assert np.allclose(H,H.T)
    return H,A,L

def ready(m,v):
    return kron(I(m)[0],kron(np.ones(16)/4,v))

def pair(m,n,a=0,b=1):
    w=ready(m,(I(n)[a]+1j*I(n)[b])/np.sqrt(2))
    return w,w.conj()

def moments(H,A,w,N=7):
    # Form contrasts directly from iterated commutators with a centered H.
    C=A
    out=[]
    for _ in range(N+1):
        out.append((np.vdot(w,C@w)-w@(C@w.conj())).real)
        C=1j*(H@C-C@H)
    return np.array(out)

def path_weight(L):
    # All slots reached without a turn in at most two steps on shortest paths.
    total=0.
    for p in range(min(4,len(L))):
        l=min(p,4-p)
        s=2-l
        field_paths=2 if s==2 else 1
        total+=(4*F*RING)**s*field_paths*(2*l+1)*comb(2*l,l)*np.linalg.matrix_power(L,l)[0,p]**2
    return total

def pair_spectrum(H,A,w):
    E,W=np.linalg.eigh(H)
    u=W.T@w
    v=W.T@w.conj()
    assert max(abs(abs(u)**2-abs(v)**2))<1.e-13
    C=(project(u)-project(v))*(W.T@A@W).T
    return (E[:,None]-E[None,:]).ravel(), C.ravel()

def average(gaps,coef,tol):
    # For exact equal gaps combine amplitudes before squaring.
    order=np.argsort(gaps)
    x=gaps[order]
    ix=np.r_[0,np.where(np.diff(x)>tol)[0]+1]
    assert max(x[np.r_[ix[1:]-1,len(x)-1]]-x[ix])<3*tol
    return np.linalg.norm(np.add.reduceat(coef[order],ix))**2

def stationary(H,A,w):
    gaps,coef=pair_spectrum(H,A,w)
    zero=abs(gaps)<1.e-11
    assert abs(coef[zero].sum())<1.e-10
    witness=average(gaps,coef,1.e-11)
    assert abs(witness-average(gaps,coef,1.e-10))<1.e-10
    # Separately report the maximum and mean square on a finite sample grid.
    ts=np.arange(0.,20.,.05)
    keep=abs(coef)>1.e-13
    signal=np.array([np.dot(coef[keep],np.exp(-1j*gaps[keep]*t)).real for t in ts])
    return witness,np.max(abs(signal)),np.mean(signal**2)

def check_twirling():
    # Small independent check of the two-copy energy projection method.
    h=np.array([[.22,.35],[.35,.8]])
    V=.17*Z
    H=kron(-F*X,I(2))+kron(I(2),h)+kron(Z,V)
    A=kron(Z,I(2))
    w=kron(np.ones(2),[1.,1j])/2
    W=stationary(H,A,w)[0]
    D=project(w)-project(w.conj())
    E,B0=np.linalg.eigh(kron(H,I(4))+kron(I(4),H))
    D2=B0.T@kron(D,D)@B0
    D2[abs(E[:,None]-E[None,:])>1.e-11]=0
    assert abs(np.trace(D2@B0.T@kron(A,A)@B0)-W)<1.e-12 and W>.0001

def run():
    check_twirling()
    h=.7*I(2)+.175*X
    angle=.17
    U=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
    print('c, gain, opposite sensor coefficients',c,gain,probe)
    print('held law, D5, D7, stationary square, peak contrast, sampled square, signed freeze Z and phase difference')
    for held in (True,False):
        for label,V,Q in [('aligned',gain*h,I(2)),('missing exchange',gain*.7*I(2),I(2)),
                          ('biased',gain*h+.12*Z,I(2)),('rotated',gain*h,U)]:
            H,A,L=loaded(h,V,Q,held=held)
            w,v=pair(len(L),2)
            jets=moments(H,A,w)
            assert abs(jets[:5]).max()<1.e-9
            assert abs(jets[5]+2*F*2*(4*F*RING)**2*(Q-Q.T)[0,1])<1.e-8
            if label!='rotated':
                assert abs(jets[7]-8*F*path_weight(L)*(h@V-V@h)[0,1])<1.e-7
            vals=stationary(H,A,w)
            means=np.array([freeze_probability(H,x,A,1.) for x in (w,v)])
            phases=2*np.arctan(np.sqrt(3)*(probe.mean()+.5*(probe[0]-probe[1])*means))
            print(held,label,jets[5],jets[7],*vals,means[0]-means[1],phases[0]-phases[1])
            assert (vals[0]<1.e-18)==(label in ('aligned','missing exchange'))
            if label in ('biased','rotated'):
                assert vals[0]>1.e-8 and abs(phases[0]-phases[1])>1.e-8
            if held and label=='biased':
                # Isolate the effect of field propagation.
                K,A,_=loaded(h,V,held=True,k=0.)
                assert stationary(K,A,w)[1]<1.e-10
    # Three storage levels. Distinct link gains are exposed only by a
    # coherence spanning the wedge when the on-site energies coincide.
    h=.7*I(3)
    h[0,1]=h[1,0]=.17
    h[1,2]=h[2,1]=.21
    V=gain*h
    V[1,2]=V[2,1]=.061
    for held in (True,False):
        H,A,L=loaded(h,V,held=held)
        for a,b in [(0,1),(1,2),(0,2)]:
            w,_=pair(len(L),3,a,b)
            jets=moments(H,A,w)
            assert np.max(abs(jets[:7]))<1.e-8
            assert abs(jets[7]-8*F*path_weight(L)*(h@V-V@h)[a,b])<1.e-7
            print('wedge',held,a,b,jets[7])
        assert stationary(H,A,w)[0]>1.e-10
    # C4 internal exchange graph admits distinct opposite-edge weights.
    A=kron(X,I(2))
    B0=kron(I(2),X)
    h=.7*I(4)+.21*A+.13*B0
    V=.1*I(4)+.02*A+.08*B0
    assert np.max(abs(h@V-V@h))<1.e-15
    assert np.linalg.matrix_rank(np.stack([I(4),h,V]).reshape(3,16))==3
    H,R,_=loaded(h,V,held=True)
    for a in range(4):
        for b in range(a):
            assert stationary(H,R,pair(1,4,a,b)[0])[0]<1.e-18

if __name__=='__main__':
    run()
