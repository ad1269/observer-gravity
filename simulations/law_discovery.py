"""T110–T113. Deterministic, exact bit experiments. No third-party packages."""
from itertools import product

PAIRS = tuple(product(range(2), repeat=2))


def wired(g, x, y):
    """A fixed circuit. No gate identifier enters the wiring."""
    def inv(a):
        return g(a, a)

    def both(a, b):
        return inv(g(a, b))

    def either(a, b):
        return g(inv(a), inv(b))

    return either(both(1, g(x, y)), both(0, inv(either(x, y))))


def correction(g, old, reading):
    def diff(x, y):
        t = wired(g, x, y)
        return wired(g, wired(g, x, t), wired(g, y, t))

    error = diff(old, reading)
    return error, diff(old, error)


class Bench:
    """A line with separate patch, storage and processor tracks.

    A single head shuttles between address zero and each selected memory
    cell, one link at a time. A prepared input patch is measured at zero.
    Timing, address generation, blank padding, routing and latches are given.
    """
    def __init__(self, law):
        self.law = law
        self.bits = []
        self.hops = self.calls = self.probes = 0

    def gate(self, x, y):
        self.calls += 1
        return self.law(x + 2*y)

    def visit(self, address, write=None):
        for _ in range(address):
            self.hops += 1
        if write is not None:
            assert address == len(self.bits)
            self.bits.append(write)
        bit = self.bits[address]
        for _ in range(address):
            self.hops += 1
        return bit

    def extend(self):
        """Predict every new patch using the old table before measuring it."""
        size = len(self.bits)
        mistakes = 0
        for x in range(size, max(1, 2 * size)):
            old = self.visit(x - size) if size else 0
            reading = self.law(x)
            self.probes += 1
            error, updated = correction(self.gate, old, reading)
            self.visit(x, updated)
            mistakes += error
            assert error == (old != reading) and updated == reading
        return mistakes

    def forecast_gate(self):
        """Load four learned entries once. Address selection uses physical gates."""
        a, b, c, d = (self.visit(i) for i in range(4))

        def mux(x, low, high):
            def n(p, q):
                return wired(self.gate, p, q)
            return n(n(n(x, x), low), n(x, high))

        return lambda x, y: mux(y, mux(x, a, b), mux(x, c, d))


def traced(gate, old, reading):
    trace = []

    def record(x, y):
        z = gate(x, y)
        trace.append((x, y, z))
        return z

    result = correction(record, old, reading)
    return result, trace


def self_test(bench):
    """Commit to the entire raw trace for each forced input before replay."""
    gate = bench.forecast_gate()
    baseline = bench.calls
    for old, reading in PAIRS:
        predicted = traced(gate, old, reading)
        actual = traced(bench.gate, old, reading)
        assert predicted == actual and len(actual[1]) == 96
    assert bench.calls - baseline == 4 * 96 * (144 + 1)


def width(table):
    """External scoring of the smallest repeating power-of-two block."""
    k = 0
    while any(y != table[x % (1 << k)] for x, y in enumerate(table)):
        k += 1
    return k


def table_law(code, size):
    return lambda x: (code >> (x % size)) & 1


def offsets(n):
    return [0] + [(-1 if i % 2 else 1) * ((i+1)//2) for i in range(1, n)]


def step(state, law, k):
    out = []
    for i in range(len(state)):
        patch = sum(state[(i + d) % len(state)] << j for j, d in enumerate(offsets(k)))
        out.append(law(patch))
    return tuple(out)


def ring_test(law, table):
    # Fresh configurations with periodic boundaries. Simulator supplies the
    # microscopic width to the world only. The model uses its own table.
    k = width(table)
    for state in product(range(2), repeat=9):
        actual = predicted = state
        for _ in range(4):
            actual = step(actual, law, 7)
            predicted = step(predicted, table.__getitem__, k)
            assert predicted == actual


def hidden_port():
    """External diagnosis with a hidden address, even when wiring still works."""
    # One world stores all 16 possible gates, plus a duplicate NAND block.
    blocks = [Bench(table_law(code, 4)).gate for code in [*range(16), 7]]

    def signature(g):
        return tuple(wired(g, x, y) for x, y in PAIRS)

    def plan(options):
        if len(options) == 1:
            return 0, None
        choices = []
        for i in range(4):
            groups = partition(options, i)
            if all(groups):
                choices.append((1 + max(plan(group)[0] for group in groups), i))
        return min(choices)

    def partition(options, i):
        return tuple([k for k in options if (k >> i) & 1 == b] for b in (0, 1))

    # Score raw truth tables, retaining duplicate physical addresses.
    groups = {}
    for code in range(16):
        groups.setdefault(signature(blocks[code]), []).append(code)
    costs = {}
    for output, options in groups.items():
        costs[options[0]] = plan(options)[0]
        if output == tuple(1 - x*y for x, y in PAIRS):
            assert options == [1, 7] and plan(options) == (1, 1)
    assert costs == {0: 3, 1: 1, 3: 0, 5: 3, 12: 0}
    for address, hidden in enumerate(blocks):
        options = groups[signature(hidden)]
        while len(options) > 1:
            _, i = plan(options)
            bit = hidden(i % 2, i // 2)
            options = partition(options, i)[bit]
        identified = blocks[options[0]]
        aliases = [k for k, g in enumerate(blocks)
                   if all(g(x, y) == identified(x, y) for x, y in PAIRS)]
        assert aliases == ([7, 16] if address in (7, 16) else [address])
        for x, y in PAIRS:
            assert traced(identified, x, y) == traced(hidden, x, y)
    print("hidden gate groups and optimal worst-case raw taps",
          [(options, costs[options[0]]) for options in groups.values()])


def run():
    hidden_port()
    working = []
    for code in range(16):
        g = Bench(table_law(code, 4)).gate
        if all(wired(g, x, y) == 1 - x*y for x, y in PAIRS):
            working.append(code)
    assert working == [1, 7]  # NOR, NAND in least-significant-entry-first coding
    assert correction(Bench(lambda _: 0).gate, 0, 1) == (0, 0)
    assert traced(Bench(table_law(1, 4)).gate, 0, 1) != traced(Bench(table_law(7, 4)).gate, 0, 1)

    # All three-bit rules for the abstract estimator. Only compatible worlds
    # get the shared-primitive implementation.
    ready = 0
    for code in range(256):
        f = table_law(code, 8)
        table = [f(i) for i in range(8)]
        k = width(table)
        assert all(table[x % (1 << k)] == f(x) for x in range(64))
        if code % 16 in working:
            bench = Bench(f)
            for _ in range(4):
                bench.extend()
            assert bench.bits == table
            self_test(bench)
            ready += 1
    assert ready == 32
    print("256 three-bit laws, 32 with shared logic, usable two-bit codes", working)

    for base in working:
        simple = table_law(base, 4)
        surprise = lambda x: simple(x) ^ int(x % 128 == 64)
        bench = Bench(surprise)
        cuts, errors = [], []
        for k in range(9):
            errors.append(bench.extend())
            cuts.append(width(bench.bits))
            if k == 6:
                assert all(y == simple(x) for x, y in enumerate(bench.bits))
                assert bench.bits[64 % 64] != surprise(64)
        assert cuts == [0, 1 if base == 1 else 0, 2, 2, 2, 2, 2, 7, 7]
        assert errors[3:] == [0, 0, 0, 0, 1, 0]
        assert (bench.probes, bench.hops, bench.calls) == (256, 86870, 24576)
        print("gate", base, "inferred widths", cuts, "errors per stage", errors)
        ring_test(surprise, bench.bits)
        self_test(bench)
        assert (bench.hops, bench.calls) == (86882, 80256)

        # Nonlocal parity outside the two raw pins. Every fixed input can
        # be memorized. A fresh distant bit defeats every finite width.
        parity = lambda x: simple(x) ^ ((x >> 2).bit_count() % 2)
        for k in range(2, 13):
            assert parity(0) != parity(1 << k)
    print("2 x 512 ring rollouts, 4 ticks each. Self-tests matched 34 x 384 raw gate events.")
    print("Hidden-width runs each used 256 probes, 86882 memory hops, 80256 primitive gates.")


if __name__ == "__main__":
    run()
