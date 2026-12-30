"""P01. Exact reachable record spaces, followed by dense pulse checks.

Run python check.py patch_energy. Sites A,D,B,C. No optimization package,
random seed or tolerance in the all-history search. Integer matrices use
eighths of the energy unit. The pulse cross-check uses complex128.
"""
from collections import deque
from fractions import Fraction
from functools import lru_cache, reduce
from itertools import combinations, product

import numpy as np
import sympy as sp
from scipy.linalg import expm

I = sp.eye(2)
X = sp.Matrix([[0, 1], [1, 0]])
Z = sp.diag(1, -1)
N = (I - Z) / 2
sites = "ADBC"
ports = ("AB", "AC", "DB", "DC")


def op(**letters):
    return reduce(sp.kronecker_product, (letters.get(s, I) for s in sites))


P = op(D=Z, B=Z, C=Z)
Q = op(A=Z, B=X, C=X)
bare = 8 * op(A=N) + 16 * op(D=N)
H = bare + 2 * P + Q
identity = sp.eye(16)


@lru_cache(None)
def local_basis(port):
    units = [I[:, i] * I[j, :] for i, j in product(range(2), repeat=2)]
    basis = [op(**dict(zip(port, pair))) for pair in product(units, repeat=2)]
    def columns(matrices):
        return sp.Matrix.hstack(*(m.reshape(256, 1) for m in matrices))
    return basis, columns(basis), columns(H * m - m * H for m in basis)


@lru_cache(None)
def letters(port, jump):
    """Solve for every local matrix M with [H,M] = -jump M."""
    basis, vectors, commutators = local_basis(port)
    constraint = commutators + jump * vectors
    return [sum((t * m for t, m in zip(v, basis) if t), sp.zeros(16))
            for v in constraint.nullspace()]


def insert(rows, matrix):
    """Exact sparse echelon test. Queue original words, not reduced rows."""
    col = matrix.todok()
    while col:
        pivot = min(col)
        c = col[pivot]
        if pivot not in rows:
            rows[pivot] = {k: v / c for k, v in col.items()}
            return True
        for k, v in rows[pivot].items():
            new = col.get(k, 0) - c * v
            if new:
                col[k] = new
            else:
                col.pop(k, None)
    return False


@lru_cache(None)
def corner(levels, ready, patches=ports):
    """Propagate all columns of the generated algebra from the ready level."""
    rows = {i: {} for i in levels}
    queue = deque([(ready, identity)])
    result = []
    edges = {i: [(j, m) for j in levels for port in patches
                 for m in letters(port, j - i)] for i in levels}
    while queue:
        i, word = queue.popleft()
        if not insert(rows[i], word):
            continue
        if i == ready:
            result.append(word)
        for j, m in edges[i]:
            queue.append((j, m * word))
    return result


# Nondegenerate H. Every returning word is diagonal in the same energy basis.
# Characters separated by this algebra are its minimal central blocks.
eigen = H.eigenvects()
assert len(eigen) == 16
basis = sp.Matrix.hstack(*(vs[0] for _, _, vs in eigen))
inverse = basis.inv()


def gap(records):
    cols = []
    for m in records:
        diagonal = inverse * m * basis
        assert diagonal.is_diagonal()
        cols.append(list(diagonal.diagonal()))
    blocks = {}
    for sig, (energy, _, _) in zip(zip(*cols), eigen):
        blocks.setdefault(sig, []).append(int(energy))
    assert len(blocks) == len(records)
    return Fraction(max(max(b) - min(b) for b in blocks.values()), 8)


def exit_bound(levels, ready):
    """T08 for this ideally recoverable H, independent of the patch solver."""
    energies = {int(e) for e, _, _ in eigen}
    shifts = {x - y for x in energies for y in energies}
    missing = {s for s in shifts if ready - s not in levels}
    starts = [energies.intersection({e - s for e in energies}) for s in missing]
    return Fraction(max((max(t) - min(t) for t in starts), default=0), 8)


def exact_search():
    for port in ports:
        step = 8 if port[0] == "A" else 16
        assert [len(letters(port, jump)) for jump in (0, step, -step)] == [2, 1, 1]
    for top in range(6):
        levels = tuple(8 * i for i in range(top + 1))
        gaps = []
        for j, ready in enumerate(levels):
            records = corner(levels, ready)
            m = min(j, top - j)
            expected = Fraction(m < 1, 2) + Fraction(m < 2, 4)
            assert gap(records) == expected
            # Independent primal certificate. A word-span representative
            # attains sup-norm residual equal to half the dual gap.
            approx = bare + (2 * P if m >= 1 else sp.zeros(16))
            if m >= 2:
                approx += Q
            rows = {}
            for word in records:
                assert insert(rows, word)
            assert not insert(rows, approx)
            assert max(map(abs, (H - approx).eigenvals())) == 4 * expected
            gaps.append(str(expected))
        print("top", top, "ambiguities from bottom to top", *gaps)

    levels = (0, 8, 16, 24, 32)
    for omit in ports:
        rest = tuple(p for p in ports if p != omit)
        assert gap(corner(levels, 16, rest)) == Fraction(1, 2 if omit[0] == "A" else 4)
    # A detuned ladder of the same dimension, no differences 8 or 16.
    assert gap(corner((0, 9, 18, 27, 36), 18)) == Fraction(3, 4)
    # All nonempty subladders of the five levels, optimizing the fixed
    # preparation for each. The proof covers arbitrary spectra.
    for size in range(1, 6):
        values = []
        for spectrum in combinations(levels, size):
            for b in spectrum:
                value = gap(corner(spectrum, b))
                assert value <= exit_bound(spectrum, b)
                values.append(value)
        optimum = min(values)
        assert optimum == [3, 3, 1, 1, 0][size - 1] * Fraction(1, 4)
    print("Exact port deletions, detuning and 80 subladder/ready pairs passed.")


def dense(m):
    return np.array(m, dtype=complex)


def near(x, y):
    np.testing.assert_allclose(x, y, atol=2e-12, rtol=0)


def pulse_checks():
    """Explicit signed rotations. No record-space or nullspace code used."""
    ladder = np.arange(5)
    unit = np.eye(80)
    embed = np.kron(np.eye(16), np.eye(5)[:, [2]])
    total = np.kron(dense(H) / 8, np.eye(5)) + np.kron(np.eye(16), np.diag(ladder))
    decoded = np.zeros_like(total)
    for site, step, tag, other, target, weight in [
        ("A", 1, Z, "D", P, 1/4), ("D", 2, X, "A", Q, 1/8)
    ]:
        flip = sp.Matrix([[0, 0], [1, 0]])
        generators = []
        for side in "BC":
            up = dense(op(**{site: flip, side: tag}))
            half = np.kron(up, np.eye(5, k=step))
            gen = half + half.T.conj()
            near(gen @ total, total @ gen)
            near(gen @ gen @ embed, embed)
            generators.append(gen)
        sign = np.kron(dense(op(**{other: Z})), np.eye(5))
        for angle in (0, 0.01, 0.31, np.pi/4, np.pi/2):
            u = expm(1j * angle * generators[1]) @ expm(-1j * angle * generators[0])
            if angle == np.pi/2:
                u = sign @ u
            near(u.conj().T @ u, unit)
            near(u @ total, total @ u)
            if angle == np.pi/2:
                near(u @ embed, embed @ dense(target))
                decoded += weight * (u + u.conj().T) / 2
            else:
                # Hadamard readout before applying the sign. The opposite
                # bit is read separately and used in the classical decoder.
                parity = dense(target * op(**{other: Z}))
                minus = (unit - u) @ embed / 2
                near(minus.conj().T @ minus, np.sin(angle)**2 * (np.eye(16) - parity) / 2)
    decoded += np.kron(dense(bare) / 8, np.eye(5))
    near(decoded @ embed, embed @ (dense(H) / 8))
    print("Two exchange loops, partial-pulse POVMs and full-pulse intertwiner passed.")


if __name__ == "__main__":
    exact_search()
    pulse_checks()
