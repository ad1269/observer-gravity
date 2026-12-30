"""Numerical and finite checks for 'What must a new observer inherit?'

Python 3.10+, numpy, mpmath. Run without -O. No files, external data, or network
needed. Includes high-precision harmonic-chain calculations (several seconds).
These examples test the derivations, not a theory of quantum gravity.
"""
from itertools import product
from math import pi, expm1, log, sqrt
import numpy as np
import mpmath as mp

rng = np.random.default_rng(20261229)
I, X, Y, Z = (np.eye(2, dtype=complex),
              np.array([[0,1],[1,0]],complex),
              np.array([[0,-1j],[1j,0]],complex),
              np.diag([1.,-1.]))
axes = (X,Y,Z)


def construction():
    # Empty token -1. Sites 0 blank, 1/2 armed, 3/4 mature.
    alphabet = set(product((-1,0,1),range(5)))
    gate = {state:state for state in alphabet}
    for p in (0,1):
        cycle = [(p,0),(-1,1+p),(p,3+p)]
        gate.update(zip(cycle, cycle[1:]+cycle[:1]))
    charge = lambda t,s: int(t!=-1)+int(s in (1,2))
    assert set(gate.values()) == alphabet
    assert all(charge(*a)==charge(*b) for a,b in gate.items())
    for p in (0,1):
        row=[(-1,1+p)]+[(-1,0)]*20
        for j in range(1,17):
            for _ in range(2):
                tokens, sites=zip(*(gate[pair] for pair in row))
                row=list(zip(tokens[-1:]+tokens[:-1],sites))
            assert row[:j]==[(-1,3+p)]*j and row[j]==(-1,1+p)
        row[:16]=[(-1,0)]*16
        for _ in range(2):
            tokens, sites=zip(*(gate[pair] for pair in row))
            row=list(zip(tokens[-1:]+tokens[:-1],sites))
        assert row[17]==(-1,1+p)
        # A reversible local sensor, policy and readout. Test a fresh challenge.
        def task(x,u,v,r,a,y):
            r ^= x
            a ^= r ^ u ^ p
            y ^= a ^ v
            return x,u,v,r,a,y
        assert len({task(*b) for b in product((0,1),repeat=6)})==64
        for x,u,v in product((0,1),repeat=3):
            assert task(x,u,v,0,0,0)[3:]==(x,x^u^p,x^u^p^v)
    # A retained copy of the parent recipe removes the phase in the child.
    for sign in (1,-1):
        psi=np.diag([1.,sign])/sqrt(2)
        assert np.allclose(psi.T@psi,I/2)
    print("Construction: 15-state rule is bijective. Both recipes reproduce after removal.")


def random_channel():
    # Haar isometry with a small environment.
    d=int(rng.integers(1,5))
    A=rng.normal(size=(2*d,2))+1j*rng.normal(size=(2*d,2))
    K=np.linalg.qr(A)[0].reshape(d,2,2)
    return np.array([[sum(np.trace(x@k@y@k.conj().T) for k in K).real/2
                      for y in axes] for x in axes])


def q2(M):
    return np.prod(np.linalg.svd(M,compute_uv=False)[:2])**2


def score(M):
    return np.linalg.norm(M[:,0])**2+np.linalg.norm(M[:,2])**2-1


def descendants():
    for _ in range(150):
        cumulative=np.eye(3)
        bound=1.
        for _ in range(8):
            M=random_channel()
            cumulative=M@cumulative
            bound*=q2(M)
            assert score(cumulative)<=q2(cumulative)+2e-13
            assert q2(cumulative)<=bound+2e-13
    n=np.array([1,0,1])/sqrt(2)
    P=np.outer(n,n)
    for q in [0,.45,.9,.999,1.]:
        for depth in (1,4,20,100):
            M=np.linalg.matrix_power(P+q*(np.eye(3)-P),depth)
            assert abs(score(M)-q**(2*depth))<2e-12
            assert np.isclose(np.linalg.norm(M[:,0]),np.linalg.norm(M[:,2]))
    # Joint POVMs on a single qubit. Maximum scores when each outcome is kept.
    for _ in range(100):
        V=np.linalg.qr(rng.normal(size=(8,2))+1j*rng.normal(size=(8,2)))[0]
        effects=[k.conj().T@k for k in V.reshape(4,2,2)]
        a=[sum(abs(np.trace(E@A).real) for E in effects)/2 for A in (X,Z)]
        assert np.dot(a,a)<=1+1e-13
    S=2*(2*.9-1)**2-1
    print(f"Classical/branch threshold {(1+1/sqrt(2))/2:.9f}. "
          f"100 identical transfers at 90% require s1*s2 >= {S**(1/200):.9f}.")
    print("Finite energy per downhill handoff, p=.90")
    for m in [1,10,100,1000]:
        r=sqrt(-expm1(log(S)/m))
        print(f"m={m:4}  Emax/delta >= {(1/r-1)/2:.7f},  delta/Emax <= {2*r/(1-r):.7f}")


def battery():
    for N in [1,2,3,7,19,42,96]:
        for prob in [np.ones(N)/N,
                     2/(N+1)*np.sin(pi*np.arange(1,N+1)/(N+1))**2,
                     *rng.dirichlet(np.ones(N),size=20)]:
            E=prob@np.arange(N)
            assert prob.max()+1e-12>=1/(2*E+1)
            amp=np.sqrt(prob)
            a,b=np.r_[amp,0.],np.r_[0.,amp]
            # gap A=2, gap B=1, equally spaced battery levels, unit spacing.
            low=np.arange(N+1)
            high=low+1
            assert np.isclose(np.dot(a*a,low),E)
            assert np.isclose(np.dot(b*b,high),E+2)
            overlap=a@b
            actual_D=np.sum(np.abs(a*a-b*b))/2
            assert actual_D>=prob.max()-1e-12
            assert overlap**2 <= 1-1/(2*E+1)**2+1e-12
        sine=np.sqrt(2/(N+1))*np.sin(pi*np.arange(1,N+1)/(N+1))
        assert np.isclose(sine[1:]@sine[:-1],np.cos(pi/(N+1)))
    # Random energy-preserving isometries into B plus an environment.
    # Input apparatus has levels 1..7. Output env levels 0..9. In each total
    # energy block choose an orthonormal set in span{|0,k>, |1,k-1>}.
    for _ in range(200):
        amp=np.sqrt(rng.dirichlet(np.ones(7)))
        E=amp**2@np.arange(1,8)
        V=np.zeros((2,10,2),complex)
        for k in range(1,10):
            U=np.linalg.qr(rng.normal(size=(2,2))+1j*rng.normal(size=(2,2)))[0]
            for i,j in product((0,1),repeat=2):
                a=k-2*i
                if 1<=a<=7:
                    V[j,k-j,i]=amp[a-1]*U[j,i]
        assert np.allclose(V.reshape(20,2).conj().T@V.reshape(20,2),I)
        env=[V[:,:,i].T@V[:,:,i].conj() for i in (0,1)]
        D=sum(abs(np.linalg.eigvalsh(env[0]-env[1])))/2
        K=V.transpose(1,0,2)
        M=np.array([[sum(np.trace(x@k@y@k.conj().T) for k in K).real/2
                     for y in axes] for x in axes])
        assert q2(M)<=1-D*D+2e-12 and D>=1/(2*E+1)-1e-12
    print("Battery bounds checked for sine, flat and random references, and 200 coupled isometries.")


def local_processor():
    # Program is consumed. Only one half of a Bell pair is accessible.
    for t in (.1,.25,.5,.78,1.,1.3,pi/4):
        q=np.cos(t)
        prog=[np.array([1.,0.]),np.array([q,np.sin(t)])]
        Q=sum(np.exp(-1j*s*t)*np.outer(p,p)/2 for s,p in zip((1,-1),prog))
        U,r,Vh=np.linalg.svd(Q)
        control=Vh.conj().T@U.conj().T
        # Isometry |p,0> -> |0> control|p>, |p,1> -> |1>|p>.
        actual=np.mean([np.linalg.norm((np.exp(-1j*s*t)*control@p+p)/2)**2
                        for s,p in zip((1,-1),prog)])
        assert np.isclose(r.sum(),sqrt(1-q*q*np.sin(t)**2))
        assert np.isclose(actual,(1+r.sum())/2)
    print(f"Local Bell-pair processor at pi/4: {actual:.9f}. Global isometry: 1.")


def fields():
    # Coherent states under passive mixing; common displacement offsets need
    # not vanish. Full off-diagonal energy cancels apparatus moves.
    f=rng.normal(size=7)+1j*rng.normal(size=7)
    work=rng.normal(size=7)+1j*rng.normal(size=7)
    w=np.arange(1,8)
    E=lambda a:np.vdot(a,w*a).real
    diff=lambda a,b:E(a)+E(b)-2*np.vdot(a,w*b).real
    assert np.isclose(diff(work+f,work-f),4*E(f))
    # Analytic Gaussian pulse truncated to the slab [-.6,.6], speed v.
    z=np.linspace(-.6,.6,4001)
    density=np.exp(-20*(z-.2)**2)
    density/=density.sum()
    for L,v in product([1.,2.,9.],[.5,1.,1.6]):
        ds=[2*pi/v*((L+sign*z)@density) for sign in (-1,1)]
        assert np.isclose(sum(ds),4*pi*L/v)
    # Irreducible stochastic matrix. The nonconstant vector fails the test.
    P=np.array([[.5,.5,0],[0,.5,.5],[.5,0,.5]])
    u=1/np.array([1.,.8,.5])
    assert np.allclose(P@np.ones(3),1)
    assert np.allclose(P@u/u-1,[.125,.3,-.25])
    assert np.linalg.matrix_rank(P-np.eye(3))==2
    for eps in (1.e-2,1.e-5):
        R=np.array([[1-eps,eps],[eps,1-eps]])
        assert np.all(R@np.array([1.,2.])<=(1+eps)*np.array([1.,2.])+1e-13)
    # Reconstruct a real symmetric directional speed matrix.
    A=np.array([[1,.02,.07],[.02,.75,-.1],[.07,-.1,1.12]])
    assert min(np.linalg.eigvalsh(A))>0
    dirs=list(np.eye(3))+[(np.eye(3)[i]+np.eye(3)[j])/sqrt(2) for i,j in [(0,1),(0,2),(1,2)]]
    rates=np.array([1/sqrt(n@A@n) for n in dirs])
    B=np.diag(rates[:3]**-2)
    for a,(i,j) in zip(rates[3:],[(0,1),(0,2),(1,2)]):
        B[i,j]=B[j,i]=1/a**2-(B[i,i]+B[j,j])/2
    assert np.allclose(A,B)
    print("Opposite cuts, directed network, vanishing exchange loophole and six directions checked.")


def half_chain(n=32,speed='1',gap='0.15',prec=105):
 with mp.workdps(prec):
    v=mp.mpf(speed);m=mp.mpf(gap)
    # unit mass oscillators, Dirichlet ends, left boundary outside site 1
    w=[mp.sqrt(m*m+4*v*v*mp.sin(mp.pi*k/(2*(n+1)))**2) for k in range(1,n+1)]
    U=mp.matrix([[mp.sqrt(mp.mpf(2)/(n+1))*mp.sin(mp.pi*j*k/(n+1)) for k in range(1,n+1)] for j in range(n//2+1,n+1)])
    Q=U*mp.diag([1/(2*a) for a in w])*U.T
    P=U*mp.diag([a/2 for a in w])*U.T
    a,O=mp.eigsy(Q)
    sq=O*mp.diag([mp.sqrt(i) for i in a])*O.T
    u,V=mp.eigsy(sq*P*sq)
    assert min(u)>mp.mpf('.25')
    sv=[mp.sqrt(i) for i in u]
    Gp=sq*V*mp.diag([mp.log((i+mp.mpf('.5'))/(i-mp.mpf('.5')))/i for i in sv])*V.T*sq
    # momentum-only displacement, D= .5 G_p, emission energy .5
    return [float(2*mp.pi*(j+mp.mpf('.5'))/Gp[j,j]) for j in range(n//2)]


def lattice():
    print("Inferred speed from the restricted state and equal-energy opposite kicks")
    print("sites  input   depth=1.5   depth=2.5   depth=4.5")
    for n,v in [(24,'1'),(32,'1'),(48,'1'),(48,'.65')]:
        out=half_chain(n,v,prec=3*n+40)
        print(f"{n:5}  {float(v):5.2f}   {out[1]:.7f}   {out[2]:.7f}   {out[4]:.7f}")
        if n==48:
            assert abs(out[2]/float(v)-1)<.004
            check=half_chain(n,v,prec=3*n+64)
            assert np.max(np.abs(np.array(out)-check))<1e-10


def hermitian_log(A):
    d,V=np.linalg.eigh(A)
    assert d.min()>0
    return (V*np.log(d))@V.conj().T


def entropy(rho):
    return -np.trace(rho@hermitian_log(rho)).real


def relative(rho,sigma):
    return np.trace(rho@(hermitian_log(rho)-hermitian_log(sigma))).real


def state(d):
    a=rng.normal(size=(d,d))+1j*rng.normal(size=(d,d))
    a=a@a.conj().T+np.eye(d)
    return a/np.trace(a)


def compensation():
    # Qubit interacting with an identical Gibbs state via an energy-conserving
    # partial swap. Fresh bath, no reference correlations at equilibrium.
    sigma=np.diag([.72,.28])
    K=-hermitian_log(sigma)
    SW=np.eye(4)[[0,2,1,3]]
    U=lambda t:np.cos(t)*np.eye(4)+1j*np.sin(t)*SW
    def process(rho,t):
        a=(U(t)@np.kron(rho,sigma)@U(t).conj().T).reshape(2,2,2,2)
        return np.trace(a,axis1=1,axis2=3),np.trace(a,axis1=0,axis2=2)
    def cost(t):
        adj=np.array([[np.trace(K@process(np.outer(I[j],I[i]),t)[0])
                       for j in range(2)] for i in range(2)])
        return K-adj
    for _ in range(50):
        r=state(2)
        a,b=rng.uniform(.05,1.57,size=2)
        y,env=process(r,a)
        z,_=process(y,b)
        price=np.trace(r@cost(a)).real
        assert np.isclose(price,np.trace((env-sigma)@K).real)
        assert np.isclose(price+entropy(y)-entropy(r),relative(r,sigma)-relative(y,sigma))
        assert price+entropy(y)-entropy(r)>-1e-12
        assert np.isclose(price+np.trace(y@cost(b)).real,np.trace((r-z)@K).real)
    # A wrong coefficient can always be exposed by a small signed perturbation.
    for factor in (.97,1.03):
        vals=[]
        for sign in (-1,1):
            r=sigma+sign*1.e-4*Z
            y,_=process(r,.93)
            vals.append(factor*np.trace(r@cost(.93)).real+entropy(y)-entropy(r))
        assert min(vals)<0<max(vals)
    print("Compensation operator, lost relative entropy, composition and signed perturbations verified.")


def overlap():
    def check(r):
        # A,B,C order, dimension two each.
        a=r.reshape([2]*6)
        ab=np.trace(a,axis1=2,axis2=5).reshape(4,4)
        bc=np.trace(a,axis1=0,axis2=3).reshape(4,4)
        b=np.trace(ab.reshape([2]*4),axis1=0,axis2=2)
        Ks=[-hermitian_log(t) for t in (r,ab,bc,b)]
        diff=Ks[0]-np.kron(Ks[1],I)-np.kron(I,Ks[2])+np.kron(I,np.kron(Ks[3],I))
        cmi=entropy(ab)+entropy(bc)-entropy(r)-entropy(b)
        assert cmi>=-1e-12 and np.isclose(np.trace(r@diff),-cmi)
        return cmi,np.linalg.norm(diff)
    markov=sum(np.kron(np.kron(state(2),np.outer(I[b],I[b])),state(2))/2 for b in (0,1))
    assert check(markov)[1]<1e-12
    parity=np.array([.9 if a^b^c==0 else .1 for a,b,c in product((0,1),repeat=3)])/4
    cmi,_=check(np.diag(parity))
    assert np.isclose(cmi,log(2)+.9*log(.9)+.1*log(.1))
    for _ in range(12):
        check(state(8))
    print(f"Buffered Markov state gives zero. Noisy parity has conditional information {cmi:.8f} nats.")
    # Separated shape coefficient, normalized by sum of the positive weights.
    for r in (.6,.8,1.):
        for w in (.25,.5,.9):
            ans=1-(w+(1-w)*r*r)
            assert ans>=-1e-15 and np.isclose(ans,(1-w)*(1-r*r))
    # An explicit positive nonlocal shape kernel in D=3 with smooth separated bumps.
    z=np.linspace(-.5,.5,201)
    b=np.maximum(0.,1-4*z*z)**3
    integral=np.sum(np.outer(b,b)/(2+z[:,None]-z[None,:])**4)*(z[1]-z[0])**2
    assert integral>0
    # A local functional cannot discriminate disjoint deformations that
    # are far enough apart to have disjoint neighborhoods on the lattice.
    h=rng.normal(size=60)
    f=np.zeros_like(h)
    g=f.copy()
    f[5:14]=rng.normal(size=9)
    g[23:33]=rng.normal(size=10)
    def local(x):
        return np.sum((1+x*x)*np.sqrt(1+np.gradient(x)**2)+np.gradient(np.gradient(x))**2)
    assert abs(local(h+f)+local(h+g)-local(h)-local(h+f+g))<1e-10
    print(f"D=3 separated kernel quadrature {integral:.8f}, gap at v=(1,.8) with equal weights = .18.")


def focusing():
    # hbar=c=1, fixed transverse patch, linearized response; integrate an
    # independently specified quadratic pulse by antiderivatives.
    # T=30*l^2*(1-l)^2 on [0,1], normalized to unit energy.
    from numpy.polynomial import Polynomial
    T=Polynomial([0,0,30,-60,30])
    x=Polynomial([0,1])
    def tail(p):
        F=p.integ()
        return F(1)-F
    K=2*pi*(tail(T*x)-x*tail(T))
    assert np.isclose(K(0),pi) and np.isclose(K(1),0)
    assert np.allclose(K.deriv(2).coef,2*pi*T.coef)
    assert np.allclose(K.coef,(pi*(1-x)**4*(1+2*x+2*x*x)).coef)
    # Derivative response that is invisible to an endpoint-only experiment.
    rival=T+.8*T.deriv(2)/60
    L=2*pi*(tail(rival*x)-x*tail(rival))
    assert np.isclose(L(0),K(0)) and np.isclose(L(1),K(1))
    assert np.isclose(L(.5)-K(.5),pi/20)
    G=.0002
    # Linearized Raychaudhuri with vanishing final expansion.
    rise=tail(tail((8*pi*G)*T))
    assert np.allclose((rise/(4*G)).coef,K.coef)
    # Reconstruct null components of a symmetric 4x4 tensor modulo its metric.
    n=rng.normal(size=(32,3))
    n=n/np.linalg.norm(n,axis=1)[:,None]
    k=np.column_stack((np.ones(len(n)),n))
    A=np.array([[v[i]*v[j]*(1 if i==j else 2)
                 for i in range(4) for j in range(i,4)] for v in k])
    assert np.linalg.matrix_rank(A)==9
    assert np.allclose(A@np.array([-1,0,0,0,1,0,0,1,0,1]),0)
    print("Null pulse K(0)=pi, area/(4G)=K, second derivative=2 pi T. Null tomography rank 9/10.")


if __name__=='__main__':
    if not __debug__: raise RuntimeError('Run with assertions enabled')
    construction()
    descendants()
    battery()
    local_processor()
    fields()
    compensation()
    overlap()
    focusing()
    lattice()
