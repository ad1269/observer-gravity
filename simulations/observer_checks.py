"""Numerical checks for 'How can part of a universe learn its own laws?'
Python 3.10+, NumPy and SciPy. Run: OPENBLAS_NUM_THREADS=1 python observer_checks.py
All dynamics use hbar = 1. Ring units J = 1. No downloaded data or plotting.
"""
import os
os.environ.setdefault("OPENBLAS_NUM_THREADS","1")
from itertools import combinations, product
from math import pi, sqrt, comb
import numpy as np

def check(a,b,tol=1e-10):
    np.testing.assert_allclose(a,b,atol=tol,rtol=tol)

I = np.eye(2)
X = np.array([[0,1],[1,0]])
Y = np.array([[0,-1j],[1j,0]])
Z = np.diag([1,-1])
P = (X,Y,Z)
kron = np.kron

def evolve(H,t):
    e,u=np.linalg.eigh(H)
    return (u*np.exp(-1j*e*t)) @ u.conj().T

def test_cut():
    H = kron(Z,Y)
    for t in np.linspace(0,pi/2,101):
        U = evolve(H,t)
        v0,v1=U[:2,0],U[2:,2]
        d=np.linalg.norm(np.outer(v0,v0.conj())-np.outer(v1,v1.conj()),ord='nuc')/2
        check(d,abs(np.sin(2*t)))
    print("Cut speed bound: 101 checks passed.")

def bloch(H,t):
    U=evolve(H,t)
    return np.array([[np.trace(kron(a,I)@U@kron(b,I)@U.conj().T).real/4
                      for b in P] for a in P])

def test_geometry():
    rng=np.random.default_rng(117)
    for planar in [True,False]:
        for _ in range(10):
            v=rng.normal(size=(3,3)); b=rng.normal(size=3)
            if planar:
                Q=np.linalg.qr(rng.normal(size=(3,3)))[0][:,:2]
                v=v@Q@Q.T; b=b@Q@Q.T
            sigma=lambda v: sum(a*p for a,p in zip(v,P))
            h=sum(kron(a,sigma(w)) for a,w in zip(P,v))
            hs=[h+s*kron(I,sigma(b)) for s in [1,-1]]
            if planar:
                for t in [.2,1.4,4.2]:
                    check(bloch(hs[0],t),bloch(hs[1],t))
            for i,j in product(range(3),repeat=2):
                # Direct derivative, not a subtraction of near-identical channels.
                def cubic(H):
                    op=kron(P[j],I)
                    for _ in range(3):
                        op=1j*(H@op-op@H)
                    return np.trace(kron(P[i],I)@op).real/24
                check((cubic(hs[0])-cubic(hs[1]))/2,-4*b@np.cross(v[i],v[j])/3)
    for s in [1,-1]:
        H=sqrt(3)/2*(kron(X,X)+kron(Y,Y))+s*kron(I,Z)
        for t in np.linspace(0,pi,101):
            check(bloch(H,t)[1,0],-s*np.sin(t)**3)
        check(evolve(H,pi/2),np.diag([-1j*s,-1,-1,1j*s]))
    print("Geometry: planar cases, cubic coefficients and exact example passed.")

def experiment(n,v,w,seps=(4,8,3,5),a=0.,b=6.,order=96):
    """Each gap gets its own uniform mixture of rotations and sampling times.
    Translation averaging of one fixed measurement equals averaging over bonds.
    Return [Pr(00),Pr(11),Pr(+),Pr(-),Pr(1 at i and i+2)] per gap.
    Last observation uses separate copies. Rows in snapshots contain final
    probabilities for a marked initial pair; no measurement during evolution.
    """
    pairs=list(combinations(range(n),2))
    index={z:i for i,z in enumerate(pairs)}
    ix=lambda x,y:index[tuple(sorted((x%n,y%n)))]
    d=len(pairs); H=np.zeros((d,d)); c1=[]; c2=[]
    for r,(x,y) in enumerate(pairs):
        gap=min(y-x,n-(y-x))
        if gap==1: c1.append(r)
        if gap==2: c2.append(r)
        H[r,r]=v*(gap==1)+w*(gap==2)
        for j,k in ((x,y),(y,x)):
            for step in [-1,1]:
                z=(j+step)%n
                if z!=k: H[r,ix(z,k)]=-1
    check(H,H.T)
    e,u=np.linalg.eigh(H)
    nodes,weights=np.polynomial.legendre.leggauss(order)
    times=(a+b)/2+nodes*(b-a)/2
    ph=np.exp(-1j*np.outer(e,times))
    # Each pair of amplitudes differing only by one hop, once per undirected edge.
    left,right=np.where(np.triu(H,1)==-1)
    rows=[]; snapshots=[]
    for sep in seps:
        assert 0<sep<=n//2
        psi=u@(u[ix(0,sep),:,None]*ph)
        prob=abs(psi)**2
        snapshots.append(prob.T)
        check(prob.sum(axis=0),1)
        r=prob[c1].sum(axis=0)/n
        q=prob[c2].sum(axis=0)/n
        plus=(abs(psi[left]+psi[right])**2).sum(axis=0)/(2*n)
        minus=(abs(psi[left]-psi[right])**2).sum(axis=0)/(2*n)
        zero=1-r-plus-minus
        # Independent Born-probability check at every time, before averaging.
        check(plus-minus,v*(r-int(sep==1)/n)+w*(q-int(sep==2)/n))
        check(r+(plus+minus)/2,2/n)
        check(zero,1-4/n+r)
        rows.append(np.array([zero,r,plus,minus,q])@(weights/2))
    return np.array(rows),np.array(snapshots)

def odds(row):
    return (row[2]-row[3])/row[1]

def test_ring():
    for n in (24,25):
        for w in (0.,1.):
            rows,ps=experiment(n,3.,w)
            hi,_=experiment(n,3.,w,order=144)
            check(rows,hi)
            print(f"N={n} V=3 W={w:.0f}; columns gap, c1, c2, p+, p-, inferred v if W omitted")
            for gap,row in zip([4,8,3,5],rows):
                print(gap,*[f"{x:.9f}" for x in row[[1,4,2,3]]],f"{odds(row):.6f}")
            # Fit on gaps 4 and 8, reserve gaps 3 and 5.
            mat=rows[:,[1,4]]
            target=rows[:,2]-rows[:,3]
            fitted=np.linalg.solve(mat[:2],target[:2])
            check(fitted,[3,w],1e-8)
            check(mat[2:]@fitted,target[2:])
            print('fit',fitted,'condition number',np.linalg.cond(mat[:2]))
            if w==0:
                alt,pn=experiment(n,-3.,0.)
                if n%2==0:
                    check(ps,pn)
                    check(rows[:,[0,1,2,3]],alt[:,[0,1,3,2]])
                print('Max absolute marked population change on sign reversal',np.max(abs(ps-pn)))
                if n==25:
                    row=rows[0]
                    print('Gap 4 detector probabilities',row[:4])
                    print('Single shot accuracy for fixed sign rule, equal priors',
                          .5+.25*((row[2]-row[3])-(alt[0,2]-alt[0,3])))
                    print('Ratio standard error coefficient',sqrt(row[2]+row[3]+9*row[1])/row[1])
                    rng=np.random.default_rng(20261228)
                    for trials in (1000,10000,100000,1000000):
                        counts=rng.multinomial(trials,row[:4],size=20000)
                        ok=counts[:,1]>0
                        ratios=(counts[ok,2]-counts[ok,3])/counts[ok,1]
                        print('Shots',trials,'undefined',sum(~ok),'of 20000, central 90% conditional on defined',
                              np.quantile(ratios,[.05,.95]))
            else:
                print('Gap 3 signed residual using gap 4 single-parameter fit',target[2]-mat[2,0]*odds(rows[0]))

def test_clock():
    # 20 transitions, k=6 or higher means prediction and test completed.
    N=20
    a=np.sqrt(np.arange(1,N+1)*np.arange(N,0,-1))
    H=np.diag(a,1)+np.diag(a,-1)
    p=sum(comb(N,k)*.75**k*.25**(N-k) for k in range(6,N+1))
    for t in np.linspace(0,pi,111):
        check(abs(evolve(H,t)[:,0])**2,[comb(N,k)*np.sin(t)**(2*k)*np.cos(t)**(2*N-2*k) for k in range(N+1)])
    print("Clock, lower completion probability on [pi/3,2pi/3]:",p)
    inputs=np.array([[1,1,0],[1,0,1],[1,1,1]])
    views=set(); right=wrong=0
    for law in product([0,1],repeat=3):
        theta=np.array(law)
        memory=np.eye(3,dtype=int)@theta%2
        answers=inputs@theta%2
        views.add(tuple(answers))
        for query,answer in zip(inputs,answers):
            assert memory@query%2==answer
            for noise in product([0,1],repeat=3):
                if query@np.array(noise)%2==answer: right+=1
                else: wrong+=1
    assert len(views)==8 and right==wrong
    print("All 24 unseen forecasts correct. Uniform replacement accuracy",right/(right+wrong))
    # Balanced adaptive choice toy. Two classical single-bit queries.
    worlds=list(product([0,1],repeat=3))
    target=lambda w:w[1+w[0]]
    best=0
    for i,j in combinations(range(3),2):
        wins=0
        for pair in product([0,1],repeat=2):
            ys=[target(w) for w in worlds if (w[i],w[j])==pair]
            wins+=max(ys.count(0),ys.count(1))
        best=max(best,wins)
    assert best==6
    print("Fixed pair of reads",best/8,"adaptive",1.)

def test_retention():
    # One explicit finite-time certificate by a grid plus a derivative bound.
    m=64
    rng=np.random.default_rng(12)
    f=rng.uniform(-2*pi,2*pi,m)
    times=np.linspace(1,1001,100001)
    amp=max(np.max(abs(np.exp(-1j*np.outer(t,f)).mean(axis=1))) for t in np.array_split(times,100))
    err=(amp+pi*.01)**2/2
    assert err<.10
    print('64 frequencies, 1000 write-time window; maximum sampled amplitude',amp,'numerical error upper bound',err)

def paired_design():
    rng=np.random.default_rng(281226)
    for w in [0.,1.]:
        rows,_=experiment(25,3.,w,(1,2,3,4,8))
        print("Design comparison N=25 v=3 w=",w)
        A=rows[:,[1,4]].copy()
        A[:2]-=np.eye(2)/25
        z=rows[:,2]-rows[:,3]
        for sel in [[3,4],[0,1]]:
            s=sel[0]
            print('gaps',np.array([1,2,3,4,8])[sel], 'population condition number',np.linalg.cond(A[sel]))
            check(np.linalg.solve(A[sel],z[sel]),[3,w],1e-8)
            if w==0:
                # Delta method for E[K]/(E[nn]-initial). K and nn mutually exclusive.
                print("std coefficient",sqrt(rows[s,2]+rows[s,3]+9*rows[s,1]-(3*int(s==0)/25)**2)/abs(A[s,0]))
            if w!=1: continue
            shots=100000; reps=20000
            # Each design gets 2 gaps x 2 settings x 100k independently prepared rings.
            # First setting measures coherent bond basis, second occupation at distance 2.
            mat=np.zeros((reps,2,2)); vec=np.zeros((reps,2))
            for j,idx in enumerate(sel):
                raw=rng.multinomial(shots,rows[idx,:4],size=reps)
                mat[:,j,0]=raw[:,1]-int(idx==0)*(shots//25)
                mat[:,j,1]=rng.binomial(shots,rows[idx,4],size=reps)-int(idx==1)*(shots//25)
                vec[:,j]=raw[:,2]-raw[:,3]
            det=mat[:,0,0]*mat[:,1,1]-mat[:,1,0]*mat[:,0,1]
            mask=(det!=0)
            fit=np.linalg.solve(mat[mask],vec[mask,:,None])[:,:,0]
            # No clipping, discarding bad fits or making a guess on singular samples.
            good=(abs(fit-[3,1])<=.5).all(axis=1)
            # Predict a held-out linear relation given exact held-out correlators,
            # not a full forecast of the unseen time series.
            resid=abs(fit@A[2]-z[2])
            print("singular",sum(~mask),"successful fits",sum(good),"/",reps)
            print("medians |parameter errors|",np.median(abs(fit-[3,1]),axis=0))
            print("90% range of each parameter",np.quantile(fit,[.05,.95],axis=0))
            print("median abs held-out gap 3 residual",np.median(resid))
            print("held out gap 3 exchange",z[2])

def test_extra_probe():
    time=pi/(2*sqrt(2))
    for s in [-1,1]:
        H=kron(X,X)+kron(Z,Z)/sqrt(2)+s*kron(I,Z)
        U=evolve(H,time)
        state=U@kron((I+Y)/2,I/2)@U.conj().T
        B=np.trace(state.reshape(2,2,2,2),axis1=0,axis2=2)
        check(B,(I-s*X)/2)
        U=evolve(H,time/2)
        out=U@kron((I+Z)/2,B)@U.conj().T
        check(np.trace(kron(Y,I)@out),s/2-sqrt(2)/4)
    print('Fresh probe test passed.')

def odd_ring_derivatives():
    # Integer powers. No fit to tiny differences of floating-point evolutions.
    n=25; basis=list(combinations(range(n),2))
    idx={pair:i for i,pair in enumerate(basis)}
    adj=[j for j,(a,b) in enumerate(basis) if b-a in (1,n-1)]
    hops=[[] for _ in basis]
    for j,(a,b) in enumerate(basis):
        for x,y in ((a,b),(b,a)):
            for s in [-1,1]:
                z=(x+s)%n
                if z!=y: hops[j].append(idx[tuple(sorted([z,y]))])
    def deriv(gap,v):
        vec=[int(pair==(0,gap)) for pair in basis]
        seq=[]
        for _ in range(n+2):
            seq.append([vec[i] for i in adj])
            new=[-sum(vec[i] for i in nbr) for nbr in hops]
            for j in adj: new[j]+=v*vec[j]
            vec=new
        return [(-1)**(m//2)*sum((-1)**k*comb(m,k)*sum(x*y for x,y in zip(seq[k],seq[m-k])) for k in range(m+1)) for m in range(0,n+2,2)]
    for gap in [4,8]:
        diff=[a-b for a,b in zip(deriv(gap,1),deriv(gap,-1))]
        assert not any(diff[:-1])
        print('Odd ring gap',gap,'first nonzero even derivative, order 26:',diff[-1])

def dense_test():
    train, test, ctrl = None, None, None
    """One ring per reading. Measurements on disjoint bonds in one state.
    No independence assumption. Exact summation of outcomes, sparse propagation.
    """
    from scipy.sparse import coo_matrix
    from scipy.sparse.linalg import expm_multiply
    for n,period in [(k,2) for k in [6,8,10,12,14,16,18]]+[(12,4)]:
        basis=np.array([sum(1<<i for i in occupied) for occupied in combinations(range(n),n//2)])
        lookup=np.zeros(1<<n,dtype=np.int64)
        lookup[basis]=np.arange(len(basis))
        rows=[]; cols=[]; diag=np.zeros(len(basis))
        swaps=[]; score=np.zeros(len(basis),int); both=score.copy()
        for j in range(n):
            k=(j+1)%n
            a=(basis>>j)&1; b=(basis>>k)&1
            diag+=a*b
            ii=np.where(a!=b)[0]; jj=lookup[basis[ii]^(1<<j)^(1<<k)]
            rows.append(ii); cols.append(jj)
            if j%2==0:
                score+=a-b
                both+=a*b
                mask=a[ii]==1
                swaps.append((ii[mask],jj[mask]))
        m=len(basis)
        rows=np.concatenate(rows+[np.arange(m)])
        cols=np.concatenate(cols+[np.arange(m)])
        H=coo_matrix((np.r_[-np.ones(len(rows)-m),diag],(rows,cols)),shape=(m,m)).tocsr()
        init=np.zeros((m,period))
        for j in range(period):
            init[lookup[sum(1<<k for k in range(n) if (k-j)%period<period//2)],j]=1
        # All 3 times within a finite window. Unannounced, equally probable.
        psi=expm_multiply(-1j*H,init,start=.5,stop=1.5,num=3)
        if n<=12:
            alt=expm_multiply(-1j*(H-2*coo_matrix((diag,(np.arange(m),np.arange(m))),shape=(m,m)).tocsr()),init,start=.5,stop=1.5,num=3)
            check(abs(psi)**2,abs(alt)**2)
        def read(state):
            x=state.copy()
            for i,j in swaps:
                u,v=x[:,i,:],x[:,j,:]
                x[:,i,:],x[:,j,:]=(u+v)/sqrt(2),(u-v)/sqrt(2)
            prob=(abs(x)**2).mean(axis=2)
            check(prob.sum(axis=1),1)
            return prob
        prob=read(psi)
        check(prob@score,prob@both-(n/8 if period==4 else 0))
        # Staggered unitary plus complex conjugation interchanges signs.
        success=prob@((score>0)+.5*(score==0))
        if n<=12:
            check(success,read(alt)@((score<0)+.5*(score==0)))
        print("dense N",n,"period",period,"raw majority at .5,1,1.5",success,"average",success.mean(),"raw one bond",.5+(prob@score).mean()/n)
        if period==2 and n==18: train=success.mean()
        if period==4: test=success.mean()
        if period==2 and n==12: ctrl=success.mean()
    # Fair sign s; test majority has the opposite tendency for the 1100 launch.
    # Independent training/test rings and times. Invert the phase for prediction +.
    same=train*(1-test)+(1-train)*test
    print("Train correct",train,"test raw agrees with s",test,"forecast and routing success",same)
    print("Flipped memory",1-same,"replacement or independent replay",.5)
    plain=train*ctrl+(1-train)*(1-ctrl)
    print("Alternating test",plain,"random equal mix with launch revealed",.5*(same+plain))
    # Independent fair signs give chance. Verify phase-sham, flip, and restore.
    for alt,b in [(False,test),(True,ctrl)]:
        raw=plain if alt else same
        paths={k:0 for k in ["intact","flip","restore","shuffle","phase"]}
        for s,m,y in product([-1,1],repeat=3):
            prob=.5*(train if m==s else 1-train)*(b if y==s else 1-b)
            for label,read in zip(["intact","flip","restore","phase"],[m,-m,-(-m),m]):
                paths[label]+=prob*((read if alt else -read)==y)
            paths["shuffle"]+=.5*prob
        check(list(paths.values()),[raw,1-raw,raw,.5,raw])

if __name__=='__main__':
    test_cut()
    test_geometry()
    test_ring()
    test_clock()
    test_retention()
    test_extra_probe()
    paired_design()
    odd_ring_derivatives()
    dense_test()
