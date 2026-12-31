"""T80. Two memory ports, one optional controlled sign and blind reaction tests."""
import numpy as np
from sympy import Matrix, diag, sqrt, eye, Rational
from releasing import contact, hops, RELEASE


def path():
    # H=2 Jx on spin 3/2. The two versions differ by an inaccessible swap.
    h = Matrix([[0, sqrt(3), 0, 0], [sqrt(3), 0, 2, 0],
                [0, 2, 0, sqrt(3)], [0, 0, sqrt(3), 0]])
    w = eye(4)[:, [0, 2, 1, 3]]
    ports = eye(4)[:, [0, 3]]
    assert w*ports == ports and w*w == eye(4)
    sign = diag(1, 1, -1, -1)
    q = Rational(1, 4)
    pops = [(1-q)**3, 3*q*(1-q)**2, 3*q*q*(1-q), q**3]
    tests = []
    for perm, expected in [(eye(4), Rational(5, 32)), (w, Rational(7, 16))]:
        H = perm*h*perm.T
        B = ports.row_join(H*ports)
        gram = B.T*B
        assert gram == diag(1, 1, 3, 3)
        step = B.T*H*B
        tag = B.T*sign*B
        inv = diag(1, 1, 1/sqrt(3), 1/sqrt(3))
        A, S = inv*step*inv, inv*tag*inv
        assert A**2 == inv*(B.T*H**2*B)*inv and S**2 == eye(4)
        plus, minus = (eye(4)+S)/2, (eye(4)-S)/2
        cross = minus*A*plus
        power = (cross.T*cross).trace()
        count = 0
        state = eye(4)[:, 0]
        for k in range(1, 4):
            state = A*state
            # The unique shortest path in the chain runs through these sites.
            a, b = perm[:, k-1], perm[:, k]
            count += int((a.T*sign*a)[0] != (b.T*sign*b)[0])
        assert state[1] == 6
        p = ((eye(4)-sign)/2 * perm * Matrix(pops))
        assert sum(p) == expected
        tests.append((step, tag, count, cross.rank(), power))
        print("switches, crossing rank and strength, right probability",
              count, cross.rank(), power, sum(p))
    assert tests[0][0] == tests[1][0] and tests[0][1] != tests[1][1]
    assert tests[0][2:] == (1, 1, 4) and tests[1][2:] == (3, 2, 10)


def incidence(L):
    # Each occupation line has a private address. Conceal species, cell,
    # adjacency, transition identity and hopping magnitudes from the decoder.
    blind = np.random.default_rng(817+L).permutation(3*L).tolist()

    def changed(s, t):
        return frozenset(blind[i*L+x] for i in range(3) for x in range(L)
                         if ((s[i]^t[i]) >> x) & 1)

    pairs, triples = set(), set()
    for bit in range(3*L):
        s = tuple((1 << (bit % L)) if bit//L == i else 0 for i in range(3))
        for x in range(L):
            for c in (0, 1):
                for (t, _, _), _ in (*hops(s, x, c, L), *contact(s, x, c, RELEASE)):
                    diff = changed(s, t)
                    if diff:
                        assert len(diff) in (2, 3)
                        (pairs if len(diff)==2 else triples).add(diff)

    def recover(vertices, links):
        # No access to blind, L or the bit decomposition.
        ownership = {x:block for block in vertices for x in block}
        assert len(ownership)==3*len(vertices)
        assert all(len({ownership[x] for x in pair})==2 for pair in links)
        adjacent = {frozenset(ownership[x] for x in pair) for pair in links}
        return adjacent

    graph = recover(triples, pairs)
    true = [frozenset(blind[i*L+x] for i in range(3)) for x in range(L)]
    assert triples == set(true)
    assert graph == {frozenset((true[i-1],true[i])) for i in range(L)}
    # A competing partition into L blocks of three is unique modulo names
    # if every observed triple must stay inside a block.
    assert len(pairs)==3*L
    print("addresses, pairs, triples, inferred neighbors",
          3*L,len(pairs),len(triples),len(graph))


if __name__ == '__main__':
    path()
    for L in (3, 4, 5, 8):
        incidence(L)
