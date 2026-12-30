"""Mobile reference frames, boundary tests and two conditional GR calculations.

Chapter 16. Python 3.10+, NumPy, SciPy. Run python mobile_observers.py
Add --json filename to export data for the offline chapter. Units: hbar=c=1.
Works independently of all previous notebooks. Checks finite identities and
controlled examples, not a microscopic derivation of gravity.
"""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'
from itertools import combinations
import argparse, json, math
import numpy as np
from numpy import pi
from scipy import sparse as sp
from scipy.linalg import eigh
from scipy.sparse.linalg import expm_multiply
from scipy.integrate import quad

def close(x,y,tol=1.e-9):
    np.testing.assert_allclose(x,y,rtol=tol,atol=tol)
def norm(a):
    return float(sp.linalg.norm(a)) if sp.issparse(a) else float(np.linalg.norm(a))
def kron(x,y):
    return sp.kron(x,y,format='csr')
def eye(n):
    return sp.eye(n,format='csr')
def av(f,A):
    return float(np.vdot(f,A@f).real)
def comm(x,y):
    return x@y-y@x
def cyc(N):
    return sp.csr_matrix(np.roll(np.eye(N),1,axis=0))
def diag(x):
    return sp.diags(np.array(x,dtype=float),format='csr')
def fermions(N):
    # Fixed odd particle number; include the actual permutation signs.
    basis=list(combinations(range(N),N//2))
    ids={b:i for i,b in enumerate(basis)}
    d=len(ids)
    def perm(mapping):
        out=[]; signs=[]
        for b in basis:
            t=list(map(mapping,b))
            inv=sum(x>y for i,x in enumerate(t) for y in t[i+1:])
            out.append(ids[tuple(sorted(t))]); signs.append((-1.)**inv)
        return sp.csr_matrix((signs,(out,range(d))),shape=(d,d))
    bonds=[]
    for n in range(N):
        i=(n-1)%N
        permuter=perm(lambda j: n if j==i else i if j==n else j)
        proj=diag([(i in b)!=(n in b) for b in basis])
        bonds.append(-.5*permuter@proj)
    num=[diag([j in b for b in basis]) for j in range(N)]
    return basis,perm,bonds,num

def mobile():
    N=10; d0=5; k=2*pi/N; omega=6*pi; g=2*pi; t=.8
    basis,perm,bonds,num=fermions(N); nf=len(basis)
    S=perm(lambda j:(j+1)%N)
    h=sum(bonds)
    en,F=eigh(h.toarray(),subset_by_index=[0,1])
    assert en[1]-en[0]>.01
    E0=en[0]; vacuum=F[:,0]
    close(S@vacuum,vacuum)
    # Gauge-invariant sector. Coordinate order is y, field, Ac,Am,Bc,Bm.
    space=N*nf; dim=space*16
    bare=eye(space); I=eye(dim)
    def lift(O):return kron(O,eye(16))
    def site(O):return kron(eye(N),O)
    def field(O):return lift(site(O))
    def aux(W):return kron(bare,W)
    def qubit(i,W):return kron(kron(eye(2**i),W),eye(2**(3-i)))
    def obs(i):return sp.block_diag([num[(j+i)%N] for j in range(N)],format='csr')
    X=np.array([[0.,1.],[1.,0.]])
    minus=(np.eye(2)-X)/2; one=np.diag([0.,1.])
    A=lift(kron(cyc(N).T,S.T)); B=lift(kron(cyc(N),eye(nf))); T=field(S)
    close(norm(A@B@T-I),0.)
    KA=t*(I-(A+A.T)/2); KB=t*(I-(B+B.T)/2)
    F0=field(h-E0*eye(nf))
    C=[]; M=[]; V=[]; nd=[site(num[0]),obs(0)]
    for i in range(2):
        C.append(aux(omega*qubit(i*2,minus)))
        M.append(aux(qubit(i*2+1,one)))
        V.append(kron(nd[i],g*qubit(i*2,one)@qubit(i*2+1,minus)))
    Hfree=F0+KA+KB+sum(C)
    H=Hfree+sum(V)
    # Verify equal action under reflection and exchange, including field signs.
    swap16=sp.csr_matrix(np.eye(16)[:,[4*(i%4)+i//4 for i in range(16)]])
    refl=sp.block_diag([perm(lambda j:(y-j)%N) for y in range(N)],format='csr')
    U=kron(refl,swap16)
    close(norm(U@U-I),0.)
    symmetry=norm(comm(U,H))/norm(H)
    close(symmetry,0.)
    # Verify the physical isometry in one nontrivial momentum fiber as well.
    # Overall translation eigenvalue e^(-i K), A acquires e^(-i K).
    phase=np.exp(-1j*k)
    H1=H-KA+t*(I-(phase*A+phase.conjugate()*A.T)/2)
    close(norm(H1-H1.getH()),0.)
    close(norm(comm(H1,phase*A@B@T)),0.)
    # An independent lift to the unreduced q_A,q_B,field,apparatus space.
    def frame_check():
        rng=np.random.default_rng(55)
        v=rng.normal(size=dim)+1j*rng.normal(size=dim); v/=norm(v)
        c=v.reshape(N,nf,16); cubes=[]
        for x in range(N):
            cubes.append(np.exp(1j*x*k)*np.roll(c,x,axis=0)/np.sqrt(N))
            c=(S@c.transpose(1,0,2).reshape(nf,-1)).reshape(nf,N,16).transpose(1,0,2)
        W=np.stack(cubes)
        close(norm(W),1.)
        # Expected translation of A and B and interaction at A or B.
        for r,op in enumerate((phase*A,B)):
            z=op@v
            c=z.reshape(N,nf,16)
            for x in range(N):
                close(np.exp(1j*x*k)*np.roll(c,x,axis=0)/np.sqrt(N),np.roll(W,1,axis=r)[x])
                c=(S@c.transpose(1,0,2).reshape(nf,-1)).reshape(nf,N,16).transpose(1,0,2)
        for i in range(2):
            actual=0.
            for x in range(N):
                for y in range(N):
                    u=W[x,y]
                    actual+=float(np.vdot(u,num[(x,y)[i]]@u).real)
            close(actual,av(v,lift(nd[i])))
    frame_check()
    # Active input. A packet in separation, no absolute site is selected.
    y=np.arange(N)
    packet=np.exp(-.25*((y-d0)/.85)**2);packet/=norm(packet)
    ready=np.eye(16)[0]
    def init(yvec,omega0=vacuum):return np.kron(np.kron(yvec,omega0),ready)
    v=init(packet)
    energy=av(v,H)
    times=np.linspace(0,1.,41)
    states=expm_multiply(-1j*H,v,start=0,stop=1,num=len(times))
    def values(O):return np.einsum('ij,ij->i',states.conj(),(O@states.T).T).real
    ef=values(F0);cl=values(sum(C)); vi=values(sum(V)); ea=values(KA);eb=values(KB)
    balance=max(abs(ef+cl+vi+ea+eb-energy)); close(balance,0.)
    pair=[1-values(M[i]+lift(nd[i])-2*M[i]@lift(nd[i])) for i in range(2)]
    # Recoil measured via nonzero-field-quasimomentum probability and
    # delta of the mobile observers' kinetic energies. No net directional kick needed.
    proj=sum((S**j for j in range(N)),start=sp.csr_matrix((nf,nf)))/N
    lost=1-values(field(proj))
    close(lost[0],0.)
    assert lost[-1]>.01
    # Counterfactual free evolution leaves each recoil statistic constant.
    for O in (KA,KB,field(proj)):
        close(norm(comm(Hfree,O)),0.)
    sep=(abs(states.reshape(len(times),N,-1))**2).sum(2)
    close(sep.sum(1),1.)
    # Translation generator on the finite field, with p in (-pi,pi].
    P=sp.csr_matrix((nf,nf),dtype=complex)
    for j in range(N):
        p=k*(j if j<=N//2 else j-N)
        P+=p*sum((np.exp(1j*p*l)*(S**l) for l in range(N)),start=sp.csr_matrix((nf,nf)))/N
    close(norm(P-P.getH()),0.)
    # A cut at bond a. We split the position of the B hopping energy at its bond.
    # The kinetic energy of A is placed at the origin of A's frame, site 0.
    def W(a):
        w=np.sin(k*(y-a))/k; w[abs(w)<1e-13]=0
        return w
    def amps(w):return (w+np.roll(w,-1))/2
    grad=cyc(N)-eye(N)
    def moment(w):
        u=amps(w)
        field_part=field(sum(x*o for x,o in zip(w,bonds)))
        motionB=lift(kron(.5*t*grad@diag(np.roll(w,-1))@grad.T,eye(nf)))
        atB=lift(kron(diag(u),eye(nf)))
        return field_part+u[0]*(KA+C[0]+V[0])+motionB+atB@(C[1]+V[1])
    close(norm(moment(np.ones(N))-(H+E0*I)),0.)
    w=W(1)
    wr=np.maximum(w,0);wl=wr-w
    def offset(weight):
        return float(eigh(sum(x*o for x,o in zip(weight,bonds)).toarray(),
                          subset_by_index=[0,0],eigvals_only=True)[0])
    mu=offset(wr);close(mu,offset(wl))
    right=moment(wr)-mu*I; left=moment(wl)-mu*I
    boost=moment(w)
    close(norm(boost-(right-left)),0.)
    factor=np.sin(k)*np.sin(2*k)/k**2
    J=1j*comm(boost,moment(W(3)))/factor
    close(norm(J-J.getH()),0.)
    notcons=norm(comm(H,J))/norm(J)
    assert notcons>1.e-3
    PF=field(P)
    fit=(PF.conj().multiply(J)).sum().real/norm(PF)**2
    residual=norm(J-fit*PF)/norm(J)
    # Active symmetry witness for both interior positions.
    p0=np.eye(N)[d0]; center=init(p0)
    u=[(eye(nf)-2*num[j])@vacuum for j in (2,3)]
    z=[init(p0,a) for a in u]
    close(abs(np.vdot(z[1],U@z[0])),1.)
    close(norm(T@z[0]-z[1]),0.)
    close(av(z[0],H),av(z[1],H))
    assert abs(av(z[0],H)-av(center,H))>.1
    # Joint state on y, internal registers, and strip. Since y and apparatus
    # factor in these inputs, it suffices to trace the complementary field.
    def reduced(fieldvector,keep):
        drop=sorted(set(range(N))-set(keep))
        entries=np.zeros((2**len(keep),2**len(drop)),complex)
        for amp,b in zip(fieldvector,basis):
            idx=lambda reg:sum((j in b)<<i for i,j in enumerate(reg))
            entries[idx(keep),idx(drop)]=amp
        return entries@entries.conj().T
    def dist(keep):
        return .5*np.sum(abs(np.linalg.eigvalsh(reduced(u[0],keep)-reduced(u[1],keep))))
    strip=dist([0,1,5,6]);close(strip,0.)
    wide=dist([0,1,2,5,6]);assert wide>0
    # A translation of the reference relocates a probe on bond 1 onto bond 2.
    scan=field(bonds[1])
    close(norm(A.T@scan@A-field(bonds[2])),0.)
    scan_gap=abs(av(z[0],A.T@scan@A)-av(z[1],A.T@scan@A))
    assert scan_gap>.1
    delta=[av(q,right)-av(center,right) for q in z]
    close(delta,[-2*E0/N*(wr[j]+wr[j+1]) for j in (2,3)])
    gap=abs(delta[1]-delta[0]);close(gap,.37419571351546,1.e-8)
    # Later distinguishability of a specific stationary strip observable.
    hist=expm_multiply(-1j*H,z[0],start=0,stop=1,num=len(times))
    st=lambda M:np.einsum('ij,ij->i',hist.conj(),(M@hist.T).T).real
    diff=abs(st(scan)-st(U.T@scan@U))
    close(diff[0],0.)
    assert max(diff)>1.e-3
    r=dict(dim=dim,raw=N*dim,energy=energy,balance=balance,fieldE0=E0,
        noncons=notcons,fit=fit,residual=residual,mu=mu,
        symmetry=symmetry,delta=delta,gap=gap,extraEnergy=av(z[0],H)-av(center,H),
        witnessEnergy=av(z[0],H),strip=strip,wide=wide,scan=scan_gap,
        history=dict(t=times,field=ef,clock=cl,interaction=vi,kinA=ea,kinB=eb,
                     fieldkick=lost,agreeA=pair[0],agreeB=pair[1],
                     flipA=values(M[0]),flipB=values(M[1]),separation=sep,bond=diff))
    return r


def mass_shell():
    """Scalar branches, the commutator defect and the clock redshift."""
    m0=2.;m1=2.4
    out=[]
    for p in np.linspace(0,6,121):
        e0=np.hypot(p,m0);e1=np.hypot(p,m1)
        ratio=(e1-e0)/(m1-m0)
        close(ratio,(m1+m0)/(e0+e1))
        for m in (m0,m1):
            e=np.hypot(p,m)
            close(e*(p/e),p)
        out.append([p,ratio,m0/e0,1+p*p/(2*m0*m0)])
    # Matrix case: a momentum-dependent two-state basis. The internal
    # commutator restores the off-diagonal part of the boost relation.
    G=np.array([[0.,-1.],[1.,0.]])
    for p in np.linspace(-3,3,41):
        c=np.cos(p);s=np.sin(p)
        U=np.array([[c,-s],[s,c]])
        H=U@np.diag(np.hypot(p,[m0,m1]))@U.T
        def square(x):
            R=np.array([[np.cos(x),-np.sin(x)],[np.sin(x),np.cos(x)]])
            return R@np.diag(x*x+np.array([m0,m1])**2)@R.T
        dp=1e-5
        deriv=(square(p+dp)-square(p-dp))/(4*dp)
        Y=-.5j*(G@H+H@G)
        close(deriv-1j*comm(Y,H),p*np.eye(2),1e-8)
    return out

def boundary():
    # Example with an exact additional constraint. Number registers at sites
    # j=1,...,L-1. All q-values are nonnegative integers on a finite code.
    L=10
    x=np.arange(L+1)
    rho=np.zeros((2**(L-1),L+1),dtype=int)
    for j in range(1,L):rho[:,j]=(np.arange(len(rho))>>(j-1))&1
    q=L*(L-1)//2-rho@np.maximum(x[None,:]-x[:,None],0).T
    assert q.min()>=0
    close(2*q[:,1:-1]-q[:,:-2]-q[:,2:],rho[:,1:-1],0)
    count=0
    for a,b in combinations(x,2):
        bulk=rho[:,a+1:b]@np.arange(1,b-a)
        surface=q[:,b]-q[:,a]-(b-a)*(q[:,b]-q[:,b-1])
        close(bulk,surface,0)
        count+=len(rho)
    # Moving one unit spoils locality in the encoded q registers.
    def row(sites):return q[sum(1<<(j-1) for j in sites)]
    assert np.array_equal(np.flatnonzero(row([5])-row([4])),np.arange(5))
    assert np.array_equal(np.flatnonzero(row([3,6])-row([4,5])),[4,5])
    # Quantum obstruction on an open chain. Endpoints are disjoint, intervals overlap.
    def cut(a,b):
        d=np.zeros((13,13))
        for n in range(a+1,b):d[n-1,n]=d[n,n-1]=-.5*(n-a)
        return d
    commut=comm(cut(0,8),cut(4,12))
    close(commut[4,6],1)
    opnorm=np.linalg.norm(commut,ord=2)
    # Tight two-level example: commuting readouts reproduce only the compression.
    ident=np.eye(2); X=np.array([[0.,1.],[1.,0.]])
    Z=np.diag([1.,-1.])
    signs=[(-1,-1),(-1,1),(1,-1),(1,1)]
    rows=[]
    for u,v in signs:
        eigen,vec=np.linalg.eigh((ident+(u*X+v*Z)/np.sqrt(2))/4)
        close(eigen,[0,.5])
        rows.append(vec[:,1]*np.sqrt(.5))
    W=np.array(rows)
    AA,BB=[np.sqrt(2)*np.diag(np.array(signs)[:,j]) for j in range(2)]
    close(W.T@W,ident); close(W.T@AA@W,X); close(W.T@BB@W,Z)
    proj=W@W.T
    for readout in (AA,BB):
        close(np.linalg.norm((np.eye(4)-proj)@readout@W,ord=2),1.)
    close(norm(comm(AA,BB)),0.)
    close(np.linalg.norm(comm(X,Z),ord=2),2.)
    # Cross-check the translationally covariant discrete second-difference law.
    rng=np.random.default_rng(16)
    density=rng.normal(size=20)
    for angle in (0.,.31):
        weights=np.arange(20) if not angle else np.sin(angle*np.arange(20))/np.sin(angle)
        moments=[sum(weights[j-a]*density[j] for j in range(a+1,20)) for a in range(20)]
        for a in range(1,19):
            close(moments[a-1]-2*np.cos(angle)*moments[a]+moments[a+1],density[a])
    return dict(N=L,configurations=len(rho),count=count,
                commutator=opnorm,entry=commut[4,6],leak=math.sqrt(opnorm/2))

def ball():
    """Independent constant-curvature checks. No field equation used."""
    out=[]
    for K in [-1.,1.]:
        fn=math.sinh if K<0 else math.sin
        for r in [.6,.4,.25,.15,.1,.06,.04,.025,.015,.01]:
            area=4*pi*fn(r)**2
            volume=4*pi*quad(lambda s:fn(s)**2,0,r,epsabs=1e-20)[0]
            vflat=4*pi*r**3/3
            rho=(volume*3/(4*pi))**(1/3)
            sameR=4*pi*r*r-area
            sameV=4*pi*rho**2-area
            # K is sectional curvature. R^(3)=6K and G_uu=3K on the rest slice.
            radius_ratio=sameR/(r*vflat*3*K)
            volume_ratio=sameV/(r*vflat*3*K)
            moment=4*pi*quad(lambda s:fn(s)**2*(r*r-s*s)/(2*r),0,r,epsabs=1e-20)[0]
            out.append([K,r,radius_ratio,volume_ratio,moment/(r*vflat)])
        close(radius_ratio,1/3,6e-6);close(volume_ratio,1/5,1e-5)
        close(moment/(r*vflat),1/5,1e-5)
    # Ten independent timelike directions suffice to polarize a symmetric tensor.
    v=[np.zeros(3)]+[s*.34*np.eye(3)[j] for j in range(3) for s in (-1,1)]
    v+=[.28*(np.eye(3)[i]+np.eye(3)[j]) for i,j in combinations(range(3),2)]
    U=[np.r_[1.,w]/math.sqrt(1.-w@w) for w in v]
    polar=np.array([[u[i]*u[j]*(1+(i!=j)) for i in range(4) for j in range(i,4)] for u in U])
    assert np.linalg.matrix_rank(polar)==10
    close(np.linalg.solve(polar,polar@np.arange(10)),np.arange(10))
    return out

def outer_flux():
    """A weak, time-symmetric metric perturbation with transverse area one.
    Use units of the perturbation amplitude. phi(0)=1, phi(1)=phi'(1)=0.
    The constraint reads kappa*delta rho = phi'' and the inner face has
    delta area -1 in the same units. This is a check of integration by parts.
    """
    results=[]
    for k in (0.,.1,.5,1.,2.,math.pi):
        def weight(x):return math.sin(k*x)/k if k else x
        moment=quad(lambda x:weight(x)*12*(1-x)**2,0,1)[0]
        correction=k*k*quad(lambda x:weight(x)*(1-x)**4,0,1)[0]
        close(moment,1-correction,1e-12)
        results.append([k,moment,correction])
    close(results[-1][1],12/(pi*pi)-48/(pi**4),1.e-12)
    return results

def run():
    sim=mobile()
    print('A and B', {k:v for k,v in sim.items() if k!='history'})
    print('Final values', {k:v[-1] for k,v in sim['history'].items()})
    print('Momentum-sector isometry, recoil, total energy and symmetry checks passed.')
    control=mass_shell()
    print('Conditional clock comparison at p=2',control[40])
    b=boundary()
    print('Surface-code checks and noncommuting cuts',b)
    geo=ball()
    print('C geometry: K, r, fixed-radius, fixed-volume, weighted-volume ratios')
    print(geo[9],geo[-1])
    flux=outer_flux()
    print('Surface control: wavenumber, weighted matter, bulk correction',flux)
    print('All checks passed.')
    return dict(sim=sim,control=control,boundary=b,geo=geo,flux=flux)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--json',metavar='FILE')
    args=p.parse_args()
    result=run()
    if args.json:
        with open(args.json,'w',encoding='utf8') as f:
            json.dump(result,f,default=lambda v:v.tolist(),allow_nan=False)

