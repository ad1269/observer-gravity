"""T47. Fixed rule and degree, variable growth. Run python check.py record_dimension."""
from itertools import product
from math import comb, log2
import numpy as np


def line_ball(m, r):
    if r < 0:
        return 0
    return sum(2**j * comb(m, j) * comb(r, j) for j in range(m+1))


def ball(m, p, r):
    # Convolve the compact shells, then count the remaining integer coordinates.
    shell = [1]
    for _ in range(4-m):
        out = [0]*(len(shell)+p//2)
        for i, v in enumerate(shell):
            for x in range(p):
                out[i+min(x, p-x)] += v
        shell = out
    return sum(v*line_ball(m, r-i) for i, v in enumerate(shell))


def test(m, p):
    # Cycles longer than 2p agree with a line on the radius-p ball.
    shape = (2*p+1,)*m+(p,)*(4-m)
    radius = sum(np.minimum(x, s-x) for x, s in zip(np.ogrid[tuple(slice(s) for s in shape)], shape))
    root = (0,)*4
    old = np.zeros(shape, np.int64)
    wave = old.copy()
    wave[root] = 1
    trace = []
    for r in range(p+1):
        assert np.count_nonzero(radius <= r) == ball(m, p, r)
        assert np.all(wave[radius > r] == 0)
        trace.append(int(wave[root]))
        # |entry| <= 9^r. Largest p tested is 9.
        old, wave = wave, sum(np.roll(wave, delta, axis)
                              for axis in range(4) for delta in (-1, 1))-old
    return trace


def ambient(p):
    # Number of distinct fair input bits sampled by the two lanes at depth t.
    assert p % 2 == 0
    def same(s, t):
        keys = sorted({t % s, (-t) % s})
        outcomes = [dict(zip(keys, assignment)) for assignment in product((0, 1), repeat=len(keys))]
        return sum(b[t % s] == b[(-t) % s] for b in outcomes)/len(outcomes)
    for t in range(p//2):
        assert same(p, t) == same(2*p+1, t)
    assert same(p, p//2) == 1 and same(2*p+1, p//2) == .5


if __name__ == "__main__":
    for p in (5, 7, 9):
        ref = test(4, p)
        assert ref[-1] == 0
        for m in range(5):
            actual = test(m, p)
            assert actual[:-1] == ref[:-1] and actual[-1] == 2*(4-m)
            assert ball(m, p, p//2) == line_ball(4, p//2)
            if p == 9:
                sizes = [ball(m, p, r) for r in (4, 9, 1000, 2000)]
                print(f"m={m} return={actual[-1]} volumes={sizes}, doubling exponent "
                      f"{log2(sizes[-1]/sizes[-2]):.6f}")
    ambient(8)
    print("15 degree-eight controls passed. Ambient independent bits distinguish C8 at 4.")
