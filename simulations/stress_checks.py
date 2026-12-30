"""Companion to stress-records.html. Run with Python 3, NumPy and SymPy.
The rank certificate and cone identities are exact. The memory example is a
finite-dimensional energy model, not a discretization of a local stress tensor.
"""
from itertools import combinations, combinations_with_replacement, permutations
import numpy as np
import sympy as sp

def record():
    I, X = np.eye(2), np.array([[0, 1], [1, 0]])
    full = np.eye(64)
    def bit(q, op=X):
        a = np.array([[1.]])
        for j in range(6):
            a = np.kron(a, op if q==j else I)
        return a
    parity = bit(0, np.diag([1,-1])) @ bit(1,np.diag([1,-1]))
    P = [(full+sign*parity)/2 for sign in (1,-1)]
    # S,R, observer A's two rails, observer B's two rails. hbar=g=1.
    H = [sum(P[b]@(full-bit(j+b))/2 for b in (0,1)) for j in (2,4)]
    V = np.stack([full[:,0]+full[:,48], full[:,16]+full[:,32]],axis=1)/np.sqrt(2)
    A,B = H
    assert np.array_equal(A@B,B@A)
    # Two commuting projections generate span{1,A,B,AB}, including all moments.
    for a in H:
        assert np.array_equal(a@a,a)
    for a,c in zip((full,A,B,A@B),(1,.5,.5,.25)):
        assert np.allclose(V.T@a@V,c*np.eye(2))
    # exp(-i*pi*h) = 1-2h for a projection.
    U = (full-2*A)@(full-2*B)
    W = U@V
    assert np.allclose(U@W,V)
    for j in (2,4):
        for b in (0,1):
            n=bit(j+b,np.diag([0,1]))
            assert np.allclose(W.T@n@W, np.diag([1-b,b]))
    print('Two perfect readouts, identical energy moments, reversible write.')

G=sp.diag(-1,1,1,1)
pairs=list(combinations_with_replacement(range(4),2))
def basis(i,j):
    b=sp.zeros(4)
    b[i,j]=b[j,i]=1
    return b
E=[basis(*pair) for pair in pairs]
B=[b+(G*b).trace()*E[0] for b in E[1:]]
assert all((G*b).trace()==0 for b in B)
def coordinates(m):
    return [m[i,j] for i,j in pairs]

def null_pairs():
    # Covectors. Every pair used has a timelike sum.
    for n in ((1,1,0,0),(3,1,2,2),(5,0,3,4)):
        for r in sorted(set(permutations(n[1:]))):
            from itertools import product
            for s in product(*[(-1,1) if x else (1,) for x in r]):
                yield sp.Matrix([n[0],*(x*y for x,y in zip(r,s))])
def rank_check():
    # Use the rest-frame transverse test, in arbitrary coordinates.
    # Each probe pair k,p supplies q^a L(S)_ab parallel to q_b.
    # q_0 != 0, so three independent exterior-product components suffice.
    rays=list(null_pairs())
    assert all(k.dot(G*k)==0 for k in rays)
    projected = sp.Matrix([x for b in E for x in coordinates(4*b-G*(G*b).trace())[1:]])
    rows=[]
    # Deterministic order that samples more than the coordinate axes early.
    choices=[
        (18, 21), (0, 43), (15, 49), (28, 52), (22, 36), (16, 27),
        (10, 12), (23, 45), (18, 28), (14, 25), (9, 19), (39, 42),
        (33, 43), (24, 29), (8, 21), (26, 48), (18, 52), (21, 26),
        (4, 35), (3, 50), (43, 45), (4, 23), (2, 49), (24, 52),
        (3, 15), (0, 2), (22, 37), (4, 47), (48, 49), (6, 45),
    ]
    for i,j in choices:
        k,p=rays[i],rays[j]
        q=k+p
        S=k*p.T+p*k.T-G*k.dot(G*p)
        assert q.dot(G*q)<0 and S*G*q==sp.zeros(4,1)
        covs=[b*G*q for b in B]
        for a in range(1,4):
            test=[q[0]*c[a]-q[a]*c[0] for c in covs]
            rows.append([u*v for u in coordinates(S) for v in test])
    M=sp.Matrix(rows)
    assert M*projected==sp.zeros(M.rows,1) and projected!=sp.zeros(90,1)
    # Exact characteristic-zero pivots. Use the sparsity of the integer matrix.
    from sympy.polys.matrices import DomainMatrix
    def pivots(m):
        return DomainMatrix.from_Matrix(m).rref_den()[2]
    rs=pivots(M.T)
    assert len(rs)==89
    cs=pivots(M[list(rs),:])
    assert len(cs)==89
    minor=M[list(rs),list(cs)].det(method='domain-ge')
    assert minor!=0
    print('Crossing waves, matrix', M.shape, 'rank',len(rs),'kernel dimension',90-len(rs))
    print('Full rank first reached in this order after',1+max(rs)//3,'pairs')
    print('Nonzero minor',minor)

def cone_check():
    x,a=sp.symbols('X a',real=True)
    Z=1+4*a*x
    speed=sp.cancel(Z/(Z+2*x*sp.diff(Z,x)))
    assert sp.cancel(speed-(1+4*a*x)/(1+12*a*x))==0
    print('One scalar, squared characteristic speed:',speed)
    z,d,s=sp.symbols('Z Z_X s')
    v=sp.Matrix([1,2,-3,5])
    assert sp.expand((z*s*sp.eye(4)-d*v*v.T).det()-(z*s)**3*(z*s-d*v.dot(v)))==0
    # At a critical point of a massless scalar, T=-|grad phi|^2 and F=1-2aT.
    t,Q,u,w=sp.symbols('lambda Q k_x k_y',real=True)
    S=sp.diag(0,Q,-Q,0)
    assert (G*S).trace()==0
    r=S*sp.Matrix([1,u,w,sp.Symbol('k_z')])*t
    F=1+2*a*r.dot(G*r)
    corr=sp.diff(F,t,2)/F-sp.Rational(3,2)*(sp.diff(F,t)/F)**2
    assert sp.simplify(corr.subs(t,0)-4*a*Q**2*(u**2+w**2))==0
    print('Rank-one principal symbol and critical-point focusing identities verified.')
if __name__=='__main__':
    record()
    rank_check()
    cone_check()
