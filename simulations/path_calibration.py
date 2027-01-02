"""Exact relative calibration and a missing-link control on finite paths."""
from collections import Counter
from itertools import permutations, product


def mul(p, q):
    """Compose permutations, applying q first."""
    return tuple(p[i] for i in q)


def inv(p):
    return tuple(p.index(i) for i in range(len(p)))


def readings(x):
    return tuple(mul(inv(a), b) for a, b in zip(x, x[1:]))


def decode(one, edges):
    """Prefix transports are x[0]^{-1} x[i]. Undo their majority on the left."""
    prefix = [one]
    for edge in edges:
        prefix.append(mul(prefix[-1], edge))
    mode, count = Counter(prefix).most_common(1)[0]
    if 2*count <= len(prefix):
        return None
    shift = inv(mode)
    return tuple(mul(shift, p) for p in prefix)


def check_path(group, n):
    one = group[0]
    records = []
    recovered = 0
    for x in product(group, repeat=n):
        changes = n - x.count(one)
        edges = readings(x)
        records.append((changes, edges))
        if 2*changes < n:
            assert decode(one, edges) == x
            for write in group:
                received = tuple(mul(write, drift) for drift in x)
                assert readings(received) == edges
                assert Counter(received).most_common(1)[0][0] == write
            recovered += 1

    for t in range(n+1):
        allowed = [edges for k, edges in records if k <= t]
        assert (len(set(allowed)) == len(allowed)) == (2*t < n)
        if 2*t >= n:
            # Complementary blocks are related by one common left shift.
            for h in group[1:]:
                x = (h,)*t + (one,)*(n-t)
                y = (one,)*t + (inv(h),)*(n-t)
                assert max(n-x.count(one), n-y.count(one)) <= t
                assert x != y and readings(x) == readings(y)
                # A common write of h on the second pattern mimics no write on x.
                assert x == tuple(mul(h, z) for z in y)

        # Drop edge i-1, splitting the line into i and n-i sites. An
        # adversary can spend the entire budget in the smaller component.
        for i in range(1, n):
            seen = {e[:i-1] + e[i:] for e in allowed}
            assert (len(seen) == len(allowed)) == (2*t < min(i, n-i))
    return len(records), recovered


def tests():
    for degree, limit in ((2, 9), (3, 5)):
        group = tuple(permutations(range(degree)))
        assert any(mul(a, b) != mul(b, a) for a, b in product(group, repeat=2)) == (degree == 3)
        counts = [check_path(group, n) for n in range(1, limit+1)]
        total, exact = map(sum, zip(*counts))
        print(f'S{degree}, n=1..{limit}: {total} patterns, {exact} majority recoveries, '
              'all budgets and single-edge deletions checked')


if __name__ == '__main__':
    tests()
