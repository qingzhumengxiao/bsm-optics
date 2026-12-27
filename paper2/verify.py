"""Exact checks for 'Mode and circuit costs of optimal linear-optical Bell measurements'.

Run with Python >= 3.8, standard library only: python verify.py
Input/output indices are zero-based here. Add one to recover physical ports.
The proof of the lower bounds is analytic; this file checks the upper witnesses.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations_with_replacement
from math import comb, factorial, prod


def labels(t):
    """Occupied labels B_t in a single rail group."""
    return {j for b in range(t.bit_length()) if (t >> b) & 1
            for j in range(2 << b, 4 << b)}


def translation(t):
    assert t > 0
    return 2 * (t & -t)


def check_blocks(limit=512):
    # Each identity depends only on one component t. Checking it for 1..limit
    # includes all local translations at each budget r <= limit.
    old = set()
    for t in range(1, limit + 1):
        new = labels(t)
        assert len(new) == 2 * t
        assert max(new) < 1 << (2 * t + 1).bit_length()
        assert not (new & {0, 1})
        assert new == {j ^ 1 for j in new}
        assert new == {j ^ translation(t) for j in old | {0, 1}}
        old = new
    print("Block and translation identities checked through k =", 2 * limit)


def network():
    # Use unnormalized Hadamard rows throughout. Each row ultimately acquires
    # three factors of 1/sqrt(2), including any rotations moved to the source.
    active = {0, 1, 2, 3}
    at_source, after_source, original = [], [], []
    counts = []
    for bit in range(3):
        layer = [(2 * j + p, 2 * (j ^ (1 << bit)) + p)
                 for p in (0, 1) for j in range(8) if not ((j >> bit) & 1)]
        assert len({x for pair in layer for x in pair}) == 16
        n = 0
        for pair in layer:
            if active.intersection(pair):
                after_source.append(pair)
                active.update(pair)
                n += 1
            else:
                at_source.append(pair)
        original.extend(layer)
        counts.append(n)
    assert counts == [2, 4, 8]
    assert len(at_source) == 10 and len(after_source) == 14
    assert all(min(pair) >= 4 for pair in at_source)

    def matrix(gates):
        rows = [[int(i == j) for j in range(16)] for i in range(16)]
        depth = [0] * 16
        for a, b in gates:
            assert depth[a] == depth[b]  # common scaling before the operation
            x, y = rows[a], rows[b]
            rows[a] = [s + t for s, t in zip(x, y)]
            rows[b] = [s - t for s, t in zip(x, y)]
            depth[a] += 1
            depth[b] += 1
        assert depth == [3] * 16
        return rows

    rows = matrix(original)
    assert matrix(at_source + after_source) == rows
    for i, row in enumerate(rows):
        for j, a in enumerate(row):
            sign = (-1) ** bin((i // 2) & (j // 2)).count("1")
            assert a == (sign if i % 2 == j % 2 else 0)
            assert sum(x*y for x, y in zip(row, rows[j])) == 8 * (i == j)
    print("Fixed source: 24 gates. Rotated source: 10 source gates + 14 analyzer gates.")
    return rows


def propagate(ports, columns):
    """Ordinary polynomial coefficients. Keys are sorted output multisets."""
    poly = {(): 1}
    for j in ports:
        nxt = Counter()
        for record, a in poly.items():
            if a:
                for i, w in columns[j]:
                    nxt[tuple(sorted(record + (i,)))] += a * w
        poly = nxt
    return poly


def decode(record):
    m = sum(i % 2 == 0 for i in record)
    if m in (0, 6):
        return None
    if m % 2:
        z = (1, 1)
    else:
        z = (translation(m // 2), translation((6 - m) // 2))
    neg = sum(bool((i // 2) & z[i % 2]) for i in record) % 2
    return (2 if m % 2 else 0) + neg


def check_bell(rows):
    columns = [[(i, w) for i, w in enumerate(col) if w] for col in zip(*rows)]
    aux = [tuple(sorted([2 * j for j in labels(t)] +
                        [2 * j + 1 for j in labels(2 - t)])) for t in range(3)]
    assert sorted(j for term in aux for j in term) == list(range(4, 16))
    # Distinct collision-free quartets with disjoint supports give gamma = I/3.
    assert all(len(set(t)) == 4 for t in aux)
    print("Physical auxiliary quartets:", [tuple(i+1 for i in t) for t in aux])
    polynomials = []
    for first, second in [((0, 2), (1, 3)), ((0, 3), (1, 2))]:
        plus, minus = Counter(), Counter()
        for term in aux:
            a = propagate(first + term, columns)
            b = propagate(second + term, columns)
            plus.update(a)
            plus.update(b)
            minus.update(a)
            minus.subtract(b)
        polynomials.extend([plus, minus])

    # Two Bell branches, three resource terms, six normalized Walsh columns.
    den = 6 * 8**6
    total, success, unique = [0]*4, [0]*4, [0]*4
    seen = rejected = 0
    for record in combinations_with_replacement(range(16), 6):
        seen += 1
        coeff = [p[record] for p in polynomials]
        possible = [a for a, c in enumerate(coeff) if c]
        if not possible:
            continue
        norm = prod(factorial(x) for x in Counter(record).values())
        for a in possible:
            total[a] += coeff[a]**2 * norm
        prediction = decode(record)
        if prediction is None:
            rejected += 1
            assert possible == [0, 1]
        else:
            assert possible == [prediction]
            unique[prediction] += 1
            success[prediction] += coeff[prediction]**2 * norm
    assert seen == comb(21, 6) == 54264
    assert total == [den]*4
    assert unique == [1840, 1760, 11744, 11744] and rejected == 1736
    rates = [Fraction(x, den) for x in success]
    assert rates == [Fraction(2, 3)] * 2 + [1, 1]
    assert sum(rates)/4 == Fraction(5, 6)
    print("Order: Phi+, Phi-, Psi+, Psi-")
    print("Records tested:", seen, "unique:", unique, "ambiguous:", rejected)
    print("Success probabilities:", ", ".join(map(str, rates)), "mean:", sum(rates)/4)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions must be enabled. Run without -O.")
    check_blocks()
    check_bell(network())
