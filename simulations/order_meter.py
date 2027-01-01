"""T92. Classify two orders with the T91 counters, paid spin flips and a stop.
Exact energy-shell restriction, including all flag failures.
"""
from itertools import product
import numpy as np
from scipy.sparse import bmat, csr_matrix, eye
from scipy.sparse.linalg import expm_multiply
from relational_faces import spin, tensor, X, Z, TAU, history, reductions, EDGES, GAPS

D=64
K=6
BASIS=np.array(list(product((0,1),repeat=6)))


def frame(h):
    matrices=[]
    for e,(i,j,b) in enumerate(EDGES):
        for _ in range(3 if e==0 else 1):
            matrices.append(np.column_stack([spin(TAU*h[i]/K,(-1)**h[j],b,q)
                                             for q in (0,1)]))
    return tensor(matrices)


def shell(load):
    initial=1<<(5-load)
    # Each spin with q=0,1 has energy gap*(q-1/2).
    # Keep its battery plus q fixed and include every possible excited spin.
    batteries=1+BASIS[initial]-BASIS
    assert batteries.min()==0 and batteries.max()==2
    energies=(BASIS-.5+batteries)@GAPS
    assert np.ptp(energies)<1e-13
    assert np.all(batteries[initial]==1)
    return initial,energies[initial]


def swap_leg(U,initial,bit):
    # Comparator writes whether any battery differs from its ready value.
    # The XOR leaves a reversible extension even on stale flags.
    T=np.kron(np.eye(4),U)
    dest=np.arange(4*D)
    mask=dest%D!=initial
    dest[mask]^=bit*D
    return T[dest]


def experiment(load,i=2,j=0,d=1,q=1,phase=0.,flag=True,release=False):
    init,paid=shell(load)
    x=np.zeros(4,dtype=int)
    a=x.copy()
    a[i]=d
    b=x.copy()
    b[j]=q
    y=a+b
    # These are two marked pairs of *physical* clock and battery slots.
    for h in (x,a,b,y):
        assert np.sum(h+(K-1-h))==4*(K-1)
    v0,va,vb,vf=map(frame,(x,a,b,y))
    f=va.conj().T@v0
    g=vb.conj().T@v0
    l=vf.conj().T@va
    r=vf.conj().T@vb
    assert np.max(abs(l@f-r@g))<1e-13
    # Unitary links with a nontrivial Wilson phase are a separate control.
    A=swap_leg(f,init,int(flag))
    B=swap_leg(g,init,int(flag))
    C=swap_leg(l,init,2)*np.exp(1j*phase)
    E=swap_leg(r,init,2)
    z=np.zeros(4*D,complex)
    z[init]=1.
    arms=np.array([C@(A@z),E@(B@z)])
    comp=arms[:,init]
    sumprob=np.vdot(comp,comp).real/2
    assert abs(abs(comp[0])-abs(comp[1]))<1e-12
    ports=np.array([abs(comp[0]+s*comp[1])**2/4 for s in [1,-1]])
    assert abs(ports.sum()-sumprob)<1.e-12
    if not flag and phase==0.:
        assert np.max(abs(arms[0]-arms[1]))<1.e-12
    if flag and i==2 and j==0:
        delta=d*TAU/K
        phi=phase+2*(q%2)*np.angle(np.cos(delta/2)+.6j*np.sin(delta/2))
        assert abs(comp[0]/comp[1]-np.exp(1j*phi))<1.e-12
    if release:
        # Both arms, including every syndrome. Progress coordinates are
        # 00, one changed, 11. The terminal coin is read in the X basis.
        H=(X+Z)/np.sqrt(2)
        F=np.block([[A,np.zeros_like(A)],[np.zeros_like(B),B]])
        G=np.kron(H,np.eye(4*D))@np.block([[C,np.zeros_like(C)],[np.zeros_like(E),E]])
        F,G=map(csr_matrix,(F,G))
        m=8*D
        path=eye(3*m)-bmat([[None,F.getH(),None],[F,None,G.getH()],
                            [None,G,None]],format='csr')/np.sqrt(2)
        ready=np.r_[z,z]/np.sqrt(2)
        middle=F@ready
        out=G@middle
        steady=np.r_[ready/2,middle/np.sqrt(2),out/2]
        assert np.linalg.norm(path@steady)<1.e-12
        assert abs(np.vdot(steady,steady)-1)<1.e-12
        t0=np.r_[ready,np.zeros(2*m)]
        assert abs(np.vdot(t0,path@t0)-1)<1.e-12
        for time in (0.,np.pi-.1,np.pi,np.pi+.1,2*np.pi):
            v=expm_multiply(-1j*time*path,t0)
            click=v[2*m:].reshape(2,-1)
            stop=np.sin(time/2)**4
            assert abs(np.vdot(click,click)-stop)<1.e-11
            assert np.max(abs(abs(click[:,init])**2-stop*ports))<1.e-11
        print('dimension, initial spin+battery, energy above stationary, stop allowance',
              3*m,paid,1.,1-np.cos(.05)**4)
    return np.r_[ports,1-sumprob,np.angle(comp[0]/comp[1])]


def sharp_bound():
    # All corners with the same spectral gap. Verify lift saturation at finite J.
    delta,J=1.2,.19
    for alpha in (0.,.25,1.3):
        L=np.diag(np.exp([1j*alpha/4,-1j*alpha/4]))
        for p in np.linspace(0,.5,17):
            u=np.array([np.sqrt(1-p),np.sqrt(p)])
            v=u*np.array([1,-1j])
            z=v.conj()@L@u
            s,phi=abs(z),abs(np.angle(z**4))
            assert abs(s*np.cos((np.pi-phi)/4)-np.cos((np.pi-alpha)/4))<1.e-12
            def positive(w):
                return delta*(np.eye(2)-np.outer(w,w.conj()))
            H=np.block([[positive(u),-J*L.conj().T],[-J*L,positive(v)]])
            lift=np.linalg.eigvalsh(H)[0]+J
            assert abs(lift-(delta+2*J-np.sqrt(delta**2+4*J**2+4*delta*J*s))/2)<1.e-12
        print('Wilson allowance, lift at projected pi',alpha,lift)


def clock_ambiguity():
    # In the sector frames every gate cancels. Vary the two local penalties.
    from scipy.linalg import expm
    ready=np.eye(3)[:,0]
    steady=np.array([.5,1/np.sqrt(2),.5])
    x=np.array([1.,-1/np.sqrt(2),0.])
    y=x[::-1]
    for u,v in ((1.,1.),(1.5,.5),(.5,1.5)):
        Q=u*np.outer(x,x)+v*np.outer(y,y)
        assert np.linalg.norm(Q@steady)<1.e-14
        # Ratio to an internal event probability eliminates even the
        # common unit of time. No rare-event noise in this calculation.
        mid,stop=abs((expm(-1j*1.e-4*Q)@ready)[1:])**2
        ratio=stop/mid**2
        assert abs(ratio-(v/u)**2/4)<1.e-7
        print('local costs, trace and short-time ratio',u,v,np.trace(Q),ratio)


def cross_check():
    # Match the passive conditional ratios to terminal quadrature counts,
    # with no use of the analytic phase formula in the comparison.
    angles=np.tile(TAU*np.arange(K)/K,(4,1))
    signs=np.tile((-1)**np.arange(K),(4,1))
    C=reductions(history(angles,signs,EDGES,load=0))
    for i,j in ((2,0),(2,3),(0,3),(3,1),(1,2)):
        for d in (1,2):
            R=C[i,j][0,0,d]/C[i,j][1,0,d]
            scores=[]
            for offset in (0.,-np.pi/2):
                plus,minus,_,_=experiment(0,i,j,d=d,phase=offset)
                scores.append((plus-minus)/(plus+minus))
            assert abs(R-complex(*scores))<1e-12


if __name__=='__main__':
    cross_check()
    clock_ambiguity()
    sharp_bound()
    np.set_printoptions(precision=10,suppress=True)
    for i,j in ((2,0),(0,2),(2,3)):
        cases=np.array([experiment(k,i,j,release=(i==2 and j==0)) for k in range(3)])
        assert np.max(abs(cases-cases[0]))<1.e-12
        print('i,j, plus minus rejected phase',i,j,cases[0])
        if j==3:
            assert cases[0,1]<1.e-20
    print('no intermediate check',experiment(0,flag=False))
    print('scalar extra phase',experiment(0,phase=.37))
    for d in (1,2,3,4,5):
        for q in (1,2):
            experiment(0,d=d,q=q)
    print('half turn',experiment(0,d=3))
