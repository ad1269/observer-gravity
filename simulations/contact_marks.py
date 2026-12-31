"""T75-76. Integer and GF(2) charge tests, full path check on a tiny box."""
from itertools import product
from sympy import Matrix
import numpy as np
from scipy.linalg import expm


def reactions():
    rows = Matrix([[1,-1,-1,-1],[-1,1,-1,-1],[-1,-1,1,-1]])
    assert [4-rows[:i,:].rank() for i in (1,2,3)] == [3,2,1]
    assert rows.nullspace() == [Matrix([-1,-1,-1,1])]
    # Same initial level, unchanged. Alternatively split from excited to ground.
    for d in (0,1):
        m = rows.col_join(Matrix([[1,-1,-1,d]]))
        assert abs(m.det())==4*(1+d)
        passed = [x for x in product((0,1),repeat=4) if all(y%2==0 for y in m*Matrix(x))]
        assert ((1,1,1,1) in passed)==bool(d)
        print("extra coefficient",d,"det",m.det(),"allowed mod 2",passed)


def finite():
    # Two sites with single A and pair BC. Literal tensor product with
    # a blank link bit. Compare the lifted and unlifted propagators.
    states = list(product(range(2),repeat=2))+list(product(range(2),repeat=3))
    n = len(states)
    pot = np.array([s[1] if len(s)==2 else s[0]^s[1]^s[2] for s in states])
    W = np.eye(2*n)[:,2*np.arange(n)+pot]
    H = np.zeros((n,n))
    full = np.zeros((2*n,2*n))
    bad = full.copy()
    X = np.array([[0,1],[1,0]])
    for i,s in enumerate(states):
        for j,t in enumerate(states):
            mark = wrong = 0
            if s==t:
                weight = 4 if len(s)==2 else 8
            elif len(s)==len(t) and sum(x!=y for x,y in zip(s,t))==1:
                axis = next(a for a in range(len(s)) if s[a]!=t[a])
                weight = -([.25,.75] if len(s)==2 else [.25,1.,1.25])[axis]
                mark = int(axis>0 or len(s)==3)
                wrong = int(axis>0)
            elif len(s)!=len(t) and len(set(s+t))==1:
                weight = 1.65
            else:
                continue
            H[i,j] = weight
            block = np.s_[2*i:2*i+2,2*j:2*j+2]
            full[block] = weight*(X if mark else np.eye(2))
            bad[block] = weight*(X if wrong else np.eye(2))
    assert np.array_equal(W.T@W,np.eye(n)) and np.array_equal(full@W,W@H)
    assert np.linalg.norm(bad@W-W@H)>.5
    assert np.linalg.norm(expm(-1j*full)@W-W@expm(-1j*H))<1e-12
    # Equal arms interfere perfectly. One nontrivial cycle record
    # leaves distinguishable marks, even on the nominal dark output.
    zero = np.array([1.,0.])
    for op,target in [(np.eye(2),0),(X,.5)]:
        assert abs(np.linalg.norm((zero-op@zero)/2)**2-target)<1e-12
    print("moving-head dilation and cycle controls passed")


if __name__ == '__main__':
    reactions()
    finite()
