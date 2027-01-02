"""T108. Exact three-site learning over trits. No samples or external packages."""
from collections import Counter
from itertools import product

T = range(3)
MASKS = tuple(product(T, repeat=2))
MODELS = tuple(product(T, repeat=4))  # bias, world(0), world(1), world(2)
QUESTIONS = tuple(product(T, (1, -1)))
TRAIN = ((0, 1), (0, -1), (1, 1), (2, -1))


def prepare(a, d):
    """Local background tapes. The control circuit cannot inspect these."""
    return a, (a+d) % 3, (a+2*d) % 3


def right_end(world, u, background):
    return (background + world[u]) % 3


def middle_port(bias, sign, background):
    return (background + sign*bias) % 3


def shoot(rig, question, mask):
    """One outward setting and one inward collection on L--M--R."""
    bias, *world = rig
    u, sign = question
    left, middle, right = prepare(*mask)
    return left, middle_port(bias, sign, middle), right_end(world, u, right)


def predict(code, question):
    u, sign = question
    return (code[1+u] + sign*code[0]) % 3


def update(code, phase, received):
    """Four trits plus a program counter. No raw parameter access."""
    b, x, y, z = code
    if phase == 0:  # provisional unbiased instrument and constant world
        return 0, received, received, received
    error = (received - predict(code, TRAIN[phase])) % 3
    if phase == 1:  # reversal discrepancy measures the bias
        w = (x-error) % 3
        return error, w, w, w
    if phase == 2:  # fit a straight line from settings 0 and 1
        return b, x, (y+error) % 3, (z+2*error) % 3
    assert phase == 3
    return b, x, y, (z+error) % 3  # allow a departure at setting 2


def train(rig):
    codes = {(0, 0, 0, 0)}
    errors = []
    for phase, question in enumerate(TRAIN):
        # Merge equal states only after exploring every local background.
        next_codes, discrepancies = set(), set()
        for code, mask in product(codes, MASKS):
            received = sum(shoot(rig, question, mask)) % 3
            discrepancies.add((received - predict(code, question)) % 3)
            next_codes.add(update(code, phase, received))
        assert len(next_codes) == len(discrepancies) == 1
        codes = next_codes
        errors.append(discrepancies.pop())
    return codes.pop(), errors


def check_masks():
    for rig, question in product(MODELS, QUESTIONS):
        rows = [shoot(rig, question, mask) for mask in MASKS]
        assert {sum(row) % 3 for row in rows} == {predict(rig, question)}
        for drop in T:
            counts = Counter(row[:drop]+row[drop+1:] for row in rows)
            assert counts == Counter(MASKS)
        # One polarity alone cannot separate the body and the world.
        b, *world = rig
        if question[1] == 1:
            twin = ((b+1) % 3, *((x-1) % 3 for x in world))
            for (a, d), row in zip(MASKS, rows):
                assert shoot(twin, question, (a, (d-1) % 3)) == row

    # Control: reuse one background for all four shots. Middle+right
    # differences now reveal b and all W(u)-W(0), though not the origin.
    maps = {}
    for rig, mask in product(MODELS, MASKS):
        pair = tuple(shoot(rig, q, mask)[1:] for q in TRAIN)
        b, x, y, z = rig
        rel = (b, (y-x) % 3, (z-x) % 3)
        assert maps.setdefault(pair, rel) == rel
    assert len(set(maps.values())) == 27


def check_learning():
    self_errors = world_errors = both = trials = 0
    answers, codes = {}, {}
    for rig in MODELS:
        code, errors = train(rig)
        b, x, y, z = rig
        assert code == rig
        assert errors[1:] == [b, (y-x) % 3, (z-2*y+x) % 3]
        self_errors += errors[1] != 0
        world_errors += errors[3] != 0
        both += errors[1] != 0 and errors[3] != 0
        codes[rig] = code
        answers[rig] = tuple(predict(code, q) for q in QUESTIONS)
        for question, target, mask in product(QUESTIONS, T, MASKS):
            # Commit before receiving anything from this fresh shot.
            correction = (target - predict(code, question)) % 3
            row = shoot(rig, question, mask)
            assert (sum(row)+correction) % 3 == target
            trials += 1
    assert (self_errors, world_errors, both) == (54, 54, 36)
    assert len(set(answers.values())) == 81
    # Announcing the question before compressing the archive needs just one trit.
    for column in zip(*answers.values()):
        assert len(set(column)) == 3
    print(f'81 rigs: {self_errors} bias errors, {world_errors} failed line forecasts, '
          f'{both} both; {trials} exact transfers including unused polarities')
    return answers, codes


def check_shared_and_replay(answers, codes):
    # Two isolated instruments compare results after all training. A second
    # copy of the same response table is indistinguishable from one source.
    agreement = 0
    for a, b in product(MODELS, repeat=2):
        def corrected(m):
            return tuple((answers[m][2*u]-codes[m][0]) % 3 for u in T)
        same = corrected(a) == corrected(b)
        assert same == (a[1:] == b[1:])
        agreement += same
    assert agreement == 243
    # A adds a trit to the common source between training and B's read.
    # An isolated equal copy has the same baseline but receives no write.
    hits = isolation = trials = 0
    for rig, question, mask, x in product(MODELS, QUESTIONS, MASKS, T):
        b, *world = rig
        shifted = (b, *((w+x) % 3 for w in world))
        baseline = predict(codes[rig], question)
        for_write = (sum(shoot(shifted, question, mask))-baseline) % 3
        for_copy = (sum(shoot(rig, question, mask))-baseline) % 3
        hits += for_write == x
        isolation += for_copy == x
        trials += 1
    assert hits == trials == 3*isolation
    print(f'Cross-write recovery {hits}/{trials}; isolated copy {isolation}/{trials}')
    # Commit a source output before the last independent choice of setting.
    # A fixed tape can replay the entire training schedule. At test the
    # instrument's actual bias still enters, so the challenge tests the source.
    sizes = Counter()
    for rig in MODELS:
        code, _ = train(rig)
        tape = [rig[1+u] for u, _ in TRAIN]
        replay = (0, 0, 0, 0)
        for i, (_, sign) in enumerate(TRAIN):
            replay = update(replay, i, (tape[i]+sign*rig[0]) % 3)
        assert replay == code
        best = max(sum((fixed+rig[0]) % 3 == predict(code, (u, 1)) for u in T)
                   for fixed in T)
        assert best == max(Counter(rig[1:]).values())
        sizes[best] += 1
    assert sizes == {1: 18, 2: 54, 3: 9}
    print('6561 two-instrument pairs; 243 agreements. Best fixed response passes '
          '1/3, 2/3, 3/3 of challenges for 18, 54, 9 rigs.')


def check_broken_switch():
    # A switch stuck at + exposes W+s. The nominal learner predicts all
    # sums exactly even when its account of the world and body is wrong.
    wrong = 0
    for rig in MODELS:
        b, *world = rig
        code = (0, 0, 0, 0)
        for phase, (u, _) in enumerate(TRAIN):
            read = sum(shoot(rig, (u, 1), (1, 2))) % 3
            code = update(code, phase, read)
        assert code == (0, *((w+b) % 3 for w in world))
        assert all(predict(code, q) == predict(rig, (q[0], 1)) for q in QUESTIONS)
        wrong += code != rig
    assert wrong == 54

    count = 0
    for b, w, x, first, second in product(T, T, T, MASKS, MASKS):
        def fixed(body, source, mask):
            return shoot((body, source), (0, 1), mask)
        before = fixed(b, w, first)
        after = fixed(b, (w+x) % 3, second)
        assert (sum(after)-sum(before)) % 3 == x
        a, d = second
        assert after == fixed((b+x) % 3, w, (a, (d-x) % 3))
        count += 1
    print(f'Stuck switch: {wrong}/81 misattributions with perfect predictions; '
          f'{count} fixed-setting write recoveries and matched drift twins')


if __name__ == '__main__':
    check_masks()
    check_broken_switch()
    check_shared_and_replay(*check_learning())
