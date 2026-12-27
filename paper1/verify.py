"""Exact checks for "Optimal dual-rail Bell measurements with even numbers
of ancillary photons". Run with python verify.py (Python 3.9+, no packages).
This checks small instances and structural identities. The proof is analytic.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from itertools import combinations_with_replacement
from math import factorial, prod

if not __debug__:
    raise RuntimeError("Run without -O so that assertions are enabled.")


def addresses(h):
    """Union of occupied binary blocks for h photons in one rail group."""
    return {q for j in range(1, h.bit_length()) if h & (1 << j)
            for q in range(1 << j, 2 << j)}


def low(h):
    return h & -h


def test_addresses():
    for h in range(2, 1025, 2):
        q = addresses(h)
        assert len(q) == h and q.isdisjoint({0, 1})
        assert q == {x ^ 1 for x in q}
        assert q == {x ^ low(h) for x in addresses(h-2) | {0, 1}}
    print("Binary-block and translation identities through h = 1024 passed.")


def add(*terms):
    out = Counter()
    for poly, scale in terms:
        for key, c in poly.items():
            out[key] += scale*c
    return {key: c for key, c in out.items() if c}


def multiply(*polys):
    result = {(): 1}
    for poly in polys:
        out = Counter()
        for x, a in result.items():
            for y, b in poly.items():
                out[tuple(sorted(x+y))] += a*b
        result = {key: c for key, c in out.items() if c}
    return result


def weight(record):
    return prod(factorial(n) for n in Counter(record).values())


def squared_norm(poly):
    return sum(c*c*weight(key) for key, c in poly.items())


def rank2(ancilla):
    """Dimension of the span of all second partial derivatives over Q."""
    modes = sorted(set().union(*ancilla))
    pivots = {}
    for i, j in combinations_with_replacement(modes, 2):
        row = {}
        for key, a in ancilla.items():
            d = key.count(i)*(key.count(j) - (i == j))
            if d:
                reduced = list(key)
                reduced.remove(i)
                reduced.remove(j)
                row[tuple(reduced)] = Fraction(a*d)
        while row:
            pivot = min(row)
            scale = row[pivot]
            if pivot not in pivots:
                pivots[pivot] = {q: a/scale for q, a in row.items()}
                break
            for q, a in pivots[pivot].items():
                row[q] = row.get(q, 0) - scale*a
                if not row[q]:
                    del row[q]
    return len(pivots)


def check(k, reflected):
    # H = 0, V = 1. Internal addresses q,p are zero based.
    # Full records are sorted tuples of one-based ports with multiplicity.
    n = k+2
    width = 1 << (n-1).bit_length()
    top = width//2
    assert k >= 4 or not reflected
    scale = top**top//2 if reflected else 1
    den = scale**len(reflected)

    @lru_cache(None)
    def branch(group, h):
        if h < 0 or h > k:
            return {}
        q = addresses(h)
        plain = {tuple(sorted(q)): 1}
        if group not in reflected:
            return plain
        if h < top:
            return add((plain, scale))
        block = set(range(top, 2*top))
        assert block <= q
        uniform = {(i,): 1 for i in block}
        correction = multiply({tuple(sorted(q-block)): 1}, *([uniform]*top))
        return add((plain, scale), (correction, -1))

    @lru_cache(None)
    def scatter(modes):
        # Propagate a single monomial through every physical layer.
        factors = []
        for q in modes:
            current = {q: 1}
            for j in range(width.bit_length()-1):
                stride = 1 << j
                out = Counter()
                for x, c in current.items():
                    out[x & ~stride] += c
                    out[x | stride] += -c if x & stride else c
                current = out
            factors.append({(x,): c for x, c in current.items()})
        return multiply(*factors)

    @lru_cache(None)
    def part(group, photons, signal):
        source = branch(group, photons-len(signal))
        return add(*[(scatter(tuple(sorted(a+signal))), c)
                     for a, c in source.items()])

    def physical(g, poly):
        return {tuple(2*q+1+g for q in key): c for key, c in poly.items()}

    def parity(g, photons, record):
        sign = sum(bool(p & low(photons)) for p in record)
        if g in reflected and photons == top and set(record) <= {0, top}:
            sign += 1
        return sign % 2

    ancilla = add(*[(multiply(physical(0, branch(0, h)),
                              physical(1, branch(1, k-h))), 1)
                    for h in range(0, k+1, 2)])
    assert squared_norm(ancilla) == den**2*(1+k//2)
    rank = rank2(ancilla)
    records = {}
    total, success = Counter(), Counter()
    for m in range(n+1):
        # Origin A is HH (or HV), origin B is VV (or VH).
        groups = []
        for g, s in enumerate((m, n-m)):
            a, b = ((g,), (1-g,)) if m % 2 else (((0, 1), ()) if g == 0
                                                    else ((), (0, 1)))
            left, right = part(g, s, a), part(g, s, b)
            if 0 < m < n:
                assert left.keys() == right.keys() and left
                for pat, c in left.items():
                    assert right[pat] == c*(-1)**parity(g, s, pat)
            groups.append((physical(g, left), physical(g, right)))
        if k > 4:
            continue  # k=6 checks sector identities, no joint expansion.
        A, B = [multiply(groups[0][i], groups[1][i]) for i in (0, 1)]
        for sign in (1, -1):
            label = ("Psi" if m % 2 else "Phi") + ("+" if sign == 1 else "-")
            for key, c in add((A, 1), (B, sign)).items():
                records.setdefault(key, {})[label] = c*c*weight(key)
                total[label] += c*c*weight(key)
    if k > 4:
        print(f"k={k}, reflected={reflected}, rank={rank}, group checks passed")
        return rank, {}
    denom = n*den**2*width**n
    labels = {}
    for key, values in records.items():
        groups = [tuple((i-1)//2 for i in key if (i-1) % 2 == g)
                  for g in (0, 1)]
        m = len(groups[0])
        if m in (0, n):
            assert set(values) == {"Phi+", "Phi-"}
            labels[key] = "?"
        else:
            sign = sum(parity(g, len(pat), pat) for g, pat in enumerate(groups))
            predicted = ("Psi" if m % 2 else "Phi") + ("-" if sign % 2 else "+")
            assert set(values) == {predicted}
            labels[key] = predicted
            success[predicted] += values[predicted]
    assert len(total) == 4 and set(total.values()) == {denom}
    for label in total:
        want = Fraction(k, n) if label.startswith("Phi") else 1
        assert Fraction(success[label], denom) == want
    if k == 4:
        assert len(records) == 28824
        assert Counter(labels.values())["?"] == 1736
        assert rank == 18 + len(reflected)
        assert list(records[(1,1,1,1,2,2)].values()) == [denom//8192]
    print(f"k={k}, reflected={reflected}, rank={rank}, "
          f"records={len(labels)}, success={Fraction(sum(success.values()), 4*denom)}")
    return rank, labels


if __name__ == "__main__":
    test_addresses()
    for k in (0, 2, 4, 6):
        rank, base = check(k, ())
        if k >= 4:
            for variant in ((0,), (1,), (0, 1)):
                r, changed = check(k, variant)
                assert r == rank + len(variant)
                if k == 4:
                    assert base.keys() == changed.keys()
                    assert sum(base[x] != changed[x] for x in base) == 100*len(variant)
    print("All exact checks passed.")
