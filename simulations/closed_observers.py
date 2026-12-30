"""Two finite observers and a quantum field. Chapter 15, 30 Dec 2026.

Python 3.10+, numpy, scipy. Run python closed_observers.py.
Optional --json path exports the figures' numerical data. No networking.
The two control settings (local detectors, programmed battery) are distinct
autonomous runs. No time-dependent drives. hbar, lattice spacing and v_F = 1.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
import argparse, json, math
from itertools import combinations
from functools import reduce
import numpy as np
from numpy import pi
from scipy import sparse as sp
from scipy.sparse.linalg import expm_multiply
from scipy.linalg import eigh_tridiagonal, eigh

def close(x,y,tol=1e-9):
    np.testing.assert_allclose(x,y,atol=tol,rtol=tol)

def mean(v,op):
    return np.vdot(v,op@v).real

def antisym(x,y):
    return 1j*(x@y-y@x)

def block(N):
    """Half-ring covariance and local weighted hopping at a cut at 0."""
    assert N%4==2
    m=N//2
    x=np.arange(m)
    d=x[:,None]-x
    C=.5*np.sinc(d/2)/np.sinc(d/N)
    k=2*pi/N
    w=np.sin(k*np.arange(1,m))/k
    D=np.diag(-w/2,1)+np.diag(-w/2,-1)
    close(C@D,D@C)
    return C,D

def stationary(N):
    C,D=block(N)
    m=len(C)
    cols=[]
    for i in range(m-1):
        X=np.zeros_like(C)
        X[i,i+1]=X[i+1,i]=-.5
        cols.append((X@C-C@X).ravel())
    _,s,V=np.linalg.svd(np.array(cols).T,full_matrices=False)
    assert s[-1]<1e-12<s[-2]
    v=V[-1]/V[-1,0]
    w=np.diag(D,1)/D[0,1]
    close(v,w)
    k=2*pi/N;idx=np.arange(N)
    # Uniqueness test in a second route. B_a = translates of w.
    def cross(weight):
        v=np.array([np.roll(weight,a) for a in range(N)]).T
        first=np.outer(v[0],v[1])-np.outer(v[1],v[0])
        other=np.outer(v[1],v[2])-np.outer(v[2],v[1])
        return np.linalg.norm(other-first)/np.linalg.norm(first)
    good=cross(np.sin(k*idx));bad=cross(np.sin(k*idx)+.2*np.sin(3*k*idx))
    assert good<1.e-10 and bad>.1
    return dict(N=N,good=good,bad=bad,nullity=int(np.sum(s<1.e-12)),error=max(abs(v-w)),next=s[-2])

def fock(N):
    """Fixed half-filling sector. Bond n joins sites n-1 and n."""
    basis=[sum(1<<i for i in b) for b in combinations(range(N),N//2)]
    index={b:i for i,b in enumerate(basis)}
    dim=len(basis)
    def lift(h):
        r,c,data=[],[],[]
        for i,j in zip(*np.where(abs(h)>1e-14)):
            for col,b in enumerate(basis):
                if not (b>>j)&1: continue
                tmp=b^(1<<j)
                if (tmp>>i)&1:continue
                sign=(-1)**((b&((1<<j)-1)).bit_count()+(tmp&((1<<i)-1)).bit_count())
                c.append(col);r.append(index[tmp|(1<<i)]);data.append(sign*h[i,j])
        return sp.csr_matrix((data,(r,c)),shape=(dim,dim))
    bonds=[]
    for n in range(N):
        mat=np.zeros((N,N));mat[n-1,n]=mat[n,n-1]=-.5
        bonds.append(lift(mat))
    num=[sp.diags([b>>i&1 for b in basis],format='csr',dtype=float) for i in range(N)]
    return bonds,num,lift,basis

def detector(N=10,cycles=3,tau=1.0):
    """Exact sector with two finite clocks and two memories."""
    k=2*pi/N; m=N//2
    js=[2,8]
    om=2*pi*cycles/tau; g=2*pi/tau
    bonds,num,lift,basis=fock(N)
    nf=len(basis); dim=16*nf
    h=sum(bonds); E,O=eigh(h.toarray(),subset_by_index=[0,1])
    E0=E[0]; vac=O[:,0]
    assert E[1]>E[0]+1.e-6
    G=sp.eye(nf,format='csr')
    I=sp.eye(dim,format='csr')
    def kron(a,b):return sp.kron(a,b,format='csr')
    def field(x):return kron(sp.eye(16),x)
    def aux(j,x):
        return kron(reduce(kron,[x if i==j else sp.eye(2) for i in range(4)]),G)
    Minus=np.array([[1.,-1.],[-1.,1.]])/2
    One=np.diag([0.,1.])
    C=[om*aux(2*i,Minus) for i in range(2)]
    gates=[aux(2*i,One) for i in range(2)]
    M=[aux(2*i+1,One) for i in range(2)]
    V=[g*gates[i]@field(num[j])@aux(2*i+1,Minus) for i,j in enumerate(js)]
    F=field(h-E0*G)
    H=F+sum(C)+sum(V)
    init=np.kron(np.eye(16)[0],vac)
    close(mean(init,H),om)
    # Independently build the total current by local energy continuity.
    L=list(map(field,bonds)); J=sum(antisym(L[n-1],L[n]) for n in range(N))
    Jfree=J.copy()
    for i,j in enumerate(js):
        J+=.5*(antisym(L[j],V[i])+antisym(V[i],L[(j+1)%N]))
    def weights(a):
        w=np.sin(k*(np.arange(N)-a))/k
        w[np.abs(w)<1e-12]=0
        return w
    def amp(w):return np.array([.5*(w[j]+w[(j+1)%N]) for j in js])
    def signed(a,clk=1.,interaction=1.):
        w=weights(a); u=amp(w)
        return sum(x*l for x,l in zip(w,L))+sum(
            u[i]*(clk*C[i]+interaction*V[i]) for i in range(2))
    def residual(cl,inter):
        a,b=0,2
        scale=np.sin(k)*np.sin(k*(b-a))/k**2
        return sp.linalg.norm(antisym(signed(a,cl,inter),signed(b,cl,inter))-scale*J)/(scale*sp.linalg.norm(J))
    err=[residual(cl,inter) for cl,inter in [(1,1),(0,0),(2,1),(1,.5)]]
    assert err[0]<1e-12 and err[1]>.1 and err[2]<1e-12 and err[3]>.05
    def coloc(cl):
        # Internal clock-to-interaction exchange at zero spatial separation.
        return sp.linalg.norm(sum((1-cl)*amp(weights(0))[i]*antisym(C[i],V[i]) for i in range(2)))
    close(coloc(1),0)
    assert coloc(2)>1
    # Verify a signed difference of positive operators on this same sector.
    w=weights(0); u=amp(w)
    Cref,D=block(N)
    mu=float(np.minimum(np.linalg.eigvalsh(D),0).sum())
    def side(sign):
        return (sum(max(sign*wi,0)*li for wi,li in zip(w,L))+
                sum(max(sign*u[i],0)*(C[i]+V[i]) for i in range(2))-mu*I)
    close(sp.linalg.norm(side(1)-side(-1)-signed(0)),0)
    R0=side(1); L0=side(-1)
    # Boundary indistinguishability. The field alternatives are related by
    # translations and by an even unitary strictly off the cut sites.
    # The X=+1 memory sector is invariant and makes both V_i vanish.
    zero=np.array([1.,0]); plus=np.ones(2)/np.sqrt(2)
    dark=reduce(np.kron,[zero,plus,zero,plus])
    def surface(test):
        # Trace out all field sites except 9,0,4,5. Site parity operations
        # commute with any boundary observable, also in the fermionic algebra.
        keep=[9,0,4,5]; drop=[j for j in range(N) if j not in keep]
        a=np.zeros((16,2**len(drop)),complex)
        for x,b in zip(test,basis):
            idx=lambda pos: sum(((b>>j)&1)<<i for i,j in enumerate(pos))
            a[idx(keep),idx(drop)]=x
        return a@a.conj().T
    alternatives=[(G-2*num[j])@vac for j in (1,2)]
    fv=[np.kron(dark,x) for x in alternatives]
    energies,vecs=eigh(h.toarray())
    bins=np.round(energies,9)
    def energy_law(x):
        return np.array([sum(abs(vecs[:,bins==v].T@x)**2) for v in np.unique(bins)])
    close(energy_law(alternatives[0]),energy_law(alternatives[1]))
    for x,y in zip(alternatives,fv):
        close(surface(x),surface(vac))
        close(np.linalg.norm(sum(V)@y),0.)
    coherent=[np.kron(np.eye(16)[0],x) for x in alternatives]
    close(mean(coherent[0],H),mean(coherent[1],H))
    delta=[mean(y,R0)-mean(np.kron(dark,vac),R0) for y in fv]
    close(delta,[-2*E0/N*(w[j]+w[j+1]) for j in (1,2)])
    gap=abs(delta[0]-delta[1])
    close(abs(mean(coherent[0],R0)-mean(coherent[1],R0)),gap)
    surface_test=dict(delta=delta,gap=gap,lower=gap/2,energy=mean(fv[0],H),
                      fieldEnergy=mean(fv[0],F))
    # Independent field modular operator on this small ring.
    lam,W=np.linalg.eigh(Cref)
    mod=(W*np.log((1-lam)/lam))@W.T/(2*pi)
    d=lift(np.kron(np.diag([1.,-1.]),mod))
    b0=sum(wi*l for wi,l in zip(w,bonds))
    close(np.linalg.norm(d@vac),0,1e-8);close(np.linalg.norm(b0@vac),0)
    local=[]
    for i,j in enumerate(js):
        exc=num[j]@vac
        cost=mean(exc,h-E0*G)
        close(mean(exc,b0)/cost,u[i])
        local.append([j,cost,u[i],mean(exc,d)/cost])
    t=np.linspace(0,tau,301)
    states=expm_multiply(-1j*H,init,start=0,stop=tau,num=len(t))
    def distortion(site,ket):
        probe=field(num[site])
        return float(np.linalg.norm(antisym(J-Jfree,probe)@ket)/np.linalg.norm(antisym(Jfree,probe)@ket))
    kicks=[[distortion(site,states[t]) for site in range(N)] for t in [0,150,300]]
    nonconserve=float(sp.linalg.norm(antisym(H,J))/sp.linalg.norm(J))
    close(kicks[0],0)
    close(sp.linalg.norm(antisym(F,Jfree)),0)
    assert nonconserve>0 and kicks[1][2]>.1
    def curve(A):return np.einsum('ij,ij->i',states.conj(),(A@states.T).T).real
    ef=curve(F); ec=curve(sum(C)); ev=curve(sum(V))
    close(ef+ec+ev,om,1.e-10)
    pointer=[curve(x) for x in M]
    cond=[]
    for i,j in enumerate(js):
        nj=field(num[j])
        cond.append(1-curve(M[i]+nj-2*(M[i]@nj)))
    free=np.sin(om*t/2)**2
    on=[curve(x) for x in gates]
    costs=[]; av=lambda v: float((.5*(v[0]+v[-1])+sum(v[1:-1]))/(len(v)-1))
    for i in range(2):
        theta=np.arcsin(np.sqrt(pointer[i][-1]))
        lower=(g-np.sqrt(g*g-4*(theta/tau)**2))/2
        assert lower<av(curve(V[i]))
        costs.append([lower,av(curve(V[i]))])
    cal=np.cos(pi*(np.sqrt(cycles**2+1)-cycles)/2)**2
    # Test known input alternatives with hopping active. Same H for both.
    # Conditioning changes initial field energy, so not counted as a free read.
    read=[]
    for i,j in enumerate(js):
        inp=field(num[j])@init
        alternatives=np.array([init-inp,inp]).T*np.sqrt(2)
        out=expm_multiply(-1j*tau*H,alternatives)
        read.append([mean(y,M[i]) for y in out.T])
    # Backreacted field data. The ground C is no longer a modular calibration.
    def cov(v):
        A=v.reshape(16,nf)
        X=np.zeros((m,m),complex)
        for i in range(m):
            for j in range(m):
                ob=np.zeros((N,N));ob[j,i]=1.
                X[i,j]=np.vdot(A,(lift(ob)@A.T).T)
        return X
    close(cov(init),Cref)
    def defect(X):
        cols=[]
        for n in range(m-1):
            T=np.zeros_like(X);T[n,n+1]=T[n+1,n]=-.5
            cols.append((T@X-X@T).ravel())
        B=np.array(cols).T
        return float(np.linalg.svd(np.vstack([B.real,B.imag]),compute_uv=False)[-1])
    defects=[defect(cov(states[z])) for z in [0,75,150,225,300]]
    assert defects[0]<1.e-12 and defects[-1]>1.e-5
    # Offsetting the positive side charges is a convention, not an entropy law.
    pack=lambda v:[round(float(x),9) for x in v[::3]]
    return dict(N=N,dim=dim,surface=surface_test,kicks=kicks,nonconserve=nonconserve,budget=om,g=g,ground=E0,mu=mu,err=err,coloc2=coloc(2),
                local=local,cal=cal,read=read,costs=costs,defects=defects,
                balance=float(np.max(abs(ef+ec+ev-om))),avg=[av(ef),av(ec),av(ev)],
                curves=dict(t=pack(t),field=pack(ef),clocks=pack(ec),interaction=pack(ev),
                    mA=pack(pointer[0]),mB=pack(pointer[1]),free=pack(free),cA=pack(on[0]),
                    cB=pack(on[1]),sameA=pack(cond[0]),sameB=pack(cond[1]),
                    right=pack(curve(R0)),left=pack(curve(L0)),fieldBoost=pack(curve(field(b0)))))


def matter_run(N,eta=.45,b=8):
    """Independent modular vs local boost test in the vacuum sector."""
    m=N//2; n=np.arange(N); x=n+.5; k=2*pi/N
    occ=abs(np.fft.fftfreq(N))<.25
    eps=-np.cos(2*pi*np.fft.fftfreq(N))[~occ]
    vals,U=eigh_tridiagonal(np.zeros(m),-np.sin(k*np.arange(1,m))/(2*k))
    # Evaluate lambda and 1-lambda by separate Fourier projections.
    four=np.fft.fft(U,n=N,axis=0,norm='ortho')
    lam=(abs(four[occ])**2).sum(0)
    opp=(abs(four[~occ])**2).sum(0)
    close(lam+opp,1)
    raw=np.log(opp/lam)
    # An offset-independent comparison to the entire reference density matrix.
    p=lam/(lam+opp); q=opp/(lam+opp)
    ent=-np.sum(p*np.log(p)+q*np.log(q))
    sinf=-np.sum(np.log(np.maximum(p,q)))
    qvac=2*pi*np.sum(np.abs(vals)*np.where(vals<0,q,p))
    logz=np.logaddexp(0,-2*pi*np.abs(vals)).sum()
    rel=qvac+logz-ent
    assert abs(rel)<1e-3

    
    def run(f,t,a,modular):
        inp=np.roll(f,-a,axis=0).reshape(2,m,-1)
        coord=U.T@inp
        if modular:
            mask=abs(raw)>50
            gen=np.where(mask,0.,raw/(2*pi))
            error=2*np.linalg.norm(coord[:,mask,:])
        else:
            gen=vals
            error=0.
        phase=np.exp(1j*t*np.array([1,-1])[:,None]*gen[None,:])
        out=U@(phase[:,:,None]*coord)
        return np.roll(out.reshape(f.shape),a,axis=0),error
    def fpacket(z):
        y=np.maximum(z,1e-10)
        f=np.exp(-1j*n*pi/2-(np.log(y/30)/.35)**2/4)/np.sqrt(y)
        return f/np.linalg.norm(f)
    def extra(f):
        a=np.fft.fft(f,norm='ortho')[~occ]
        return a/np.linalg.norm(a)
    shift=b*math.expm1(eta)
    f=fpacket(x); target=fpacket(x-shift)
    energy=lambda v: float(eps@abs(v)**2)
    def metric(v,t):return float(abs(np.vdot(v,t))**2)
    record=dict(N=N,entropy=ent,sinf=sinf,qvac=qvac,logz=logz,rel=rel,shift=shift,base=metric(extra(f),extra(target)),slow=float(min(raw[raw>.01])/(2*pi*min(vals[vals>.01]))))
    for method in ['local','modular']:
        flag=method=='modular'
        first,e1=run(f,-eta,b,flag)
        last,e2=run(first,eta,0,flag)
        single,e3=run(f,eta,0,flag)
        dx=float((x-N*(x>m))@(abs(last)**2-abs(f)**2))
        record[method]=dict(dx=dx,oneParticle=metric(extra(last),extra(target)),
            envelope=metric(last,target),error=float(e1+e2),energy=energy(extra(single))/energy(extra(f)),
            oneStepError=float(e3))
        if not flag:
            record['plot']=[np.round(abs(z[:90])**2,8).tolist() for z in (f,target,last)]
    if N==258:
        # Physical implementation on the unoccupied-mode basis above the sea.
        basis=np.fft.ifft(np.eye(N)[:,~occ],axis=0,norm='ortho')
        def on_extra(t,a):
            mat=run(basis,t,a,False)[0]
            mat=np.fft.fft(mat,axis=0,norm='ortho')
            close(np.linalg.norm(mat[occ]),0)
            mat=mat[~occ]
            close(mat.conj().T@mat,np.eye(m))
            return mat
        unitary=on_extra(eta,0)@on_extra(-eta,b)
        record['bank']=bank_test(unitary,extra(f),eps,extra(target))
    return record

def overlap(A,target,K):
    """Exact battery trace via zero-, one- and two-register orthogonal sectors."""
    a=1-1/K; D=1-a*a; R=max(0,1-2/K)-a*a
    B=target.conj()[:,None]*A
    diag=np.trace(B); np.fill_diagonal(B,0)
    c,r=B.sum(0),B.sum(1)
    norm=lambda x: np.vdot(x,x).real
    return float(abs(diag+a*a*B.sum())**2+
        a*a*(D*(norm(c)+norm(r))+2*R*np.vdot(r,c).real)+
        D*D*norm(B)+R*R*np.vdot(B,B.T).real)

def check_battery():
    # Explicitly trace all number-register states for 3 modes and 3 widths.
    from itertools import product
    rng=np.random.default_rng(35)
    z=rng.normal(size=(3,3))+1j*rng.normal(size=(3,3));U=np.linalg.qr(z)[0]
    v=U[:,1]; target=U@v;A=U*v
    E=np.array([.17,.5,.83])
    for K in [1,2,3]:
        full=np.zeros((3,)+(K+2,)*3,complex)
        for ns in product(range(1,K+1),repeat=3):
            for i,j in product(range(3),repeat=2):
                dst=list(ns);dst[i]+=1;dst[j]-=1
                close(E[i]+E@ns,E[j]+E@dst)
                full[(j,*dst)]+=A[j,i]/K**1.5
        final=full.reshape(3,-1); rho=final@final.conj().T
        close(np.trace(rho),1)
        close(np.vdot(target,rho@target),overlap(A,target,K))
        a=1-1/K
        close(np.diag(rho),a*a*abs(target)**2+(1-a*a)*np.sum(abs(A)**2,axis=1))
    # With unit coupling the three-step-position path has perfect transfer at pi/sqrt(2).
    from scipy.linalg import expm
    J=np.diag(np.ones(2),1)+np.diag(np.ones(2),-1)
    close(expm(-1j*J*pi/np.sqrt(2))[:,0],[0,0,-1])

def bank_test(U,v,E,target):
    A=U*v; ideal=U@v
    check_battery()
    curve=[]
    for K in [1,2,4,8,16,32,64,128,256,512,1024]:
        a=1-1/K
        out=a*a*abs(ideal)**2+(1-a*a)*np.sum(abs(A)**2,axis=1)
        close(out.sum(),1)
        curve.append(dict(K=K,energy=(K+1)*sum(E)/2,
                 ideal=overlap(A,ideal,K),translated=overlap(A,target,K),
                 delta=E@(out-abs(v)**2)))
    assert curve[-1]['ideal']>.99
    return curve

def invisible_history():
    # Same local histories, different longer-range modular spectra.
    N=14
    S=np.roll(np.eye(N),1,axis=0); h=2*np.eye(N)-.5*(S+S.T)
    E,W=eigh(h); C=.5*np.eye(N); C[0,0]+=.1
    D=C+.15*(np.linalg.matrix_power(S,3)+np.linalg.matrix_power(S.T,3))
    for state in [C,D]:
        assert min(np.linalg.eigvalsh(state))>0 and max(np.linalg.eigvalsh(state))<1
    maxerr=0; activity=[]
    for t in np.linspace(0,6,101):
        V=(W*np.exp(-1j*t*E))@W.T
        diff=V@(D-C)@V.conj().T
        for r in [-2,-1,0,1,2]:
            maxerr=max(maxerr,float(np.max(abs(np.diag(np.roll(diff,r,axis=1))))))
        activity.append((V@C@V.conj().T)[0,0].real)
    p=np.linalg.eigvalsh(D[1:5,1:5])
    close(p,[.35,.5,.5,.65]);close(maxerr,0)
    assert np.ptp(activity)>.09
    return dict(maxerr=maxerr,activity=np.ptp(activity),slope=max(np.log((1-p)/p)))

def compute():
    st=[stationary(N) for N in [10,14,18,26,34,50,66]]
    r=detector()
    print('Local observers, exact dimension',r['dim'],'max energy residual',r['balance'])
    print('Final data',{k:v[-1] for k,v in r['curves'].items()})
    print('Boundary witness',r['surface'])
    print('Normalized current residuals',r['err'])
    print('Smallest stationarity singular values',r['defects'])
    print('Stationarity',st[-1])
    tests=[matter_run(N) for N in [258,514,1026,2050]]
    for t in tests:
        print('N',t['N'],'local shift',t['local']['dx'],'modular shift',t['modular']['dx'],
              'energy ratio',t['local']['energy'],'discard bound',t['modular']['error'])
    print('Vacuum entropy, single-copy entropy, shifted weighted energy, relative entropy')
    for t in tests:
        print(t['N'],t['entropy'],t['sinf'],t['qvac'],t['rel'])
    print('Battery',tests[0]['bank'][::3])
    assert abs(tests[-1]['local']['dx']-tests[-1]['shift'])<.05
    assert abs(tests[-1]['modular']['dx']-tests[-1]['shift'])<.05
    cf=invisible_history()
    print('Nonidentifiability test',cf)
    return dict(static=st,sensor=r,tests=tests,counter=cf)

if __name__=='__main__':
    cli=argparse.ArgumentParser(description=__doc__)
    cli.add_argument('--json',metavar='PATH')
    args=cli.parse_args()
    data=compute()
    if args.json:
        with open(args.json,'w',encoding='utf8') as f:
            json.dump(data,f,allow_nan=False,default=float)
    print('All numerical checks passed.')

