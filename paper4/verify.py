"""Exact checks for the matched-analyzer Bell measurement bound.

Run python verify.py (Python 3.8 or newer, no packages).
Part 1 certifies all residual scalar inequalities by rational interval
subdivision. Part 2 verifies a saturating optical circuit by Fock expansion.
The analytical reductions in main.pdf are outside the scope of these checks.
"""

from collections import defaultdict
from fractions import Fraction as Q
from math import factorial, prod

HALF = Q(1, 2)
C = Q(43, 100)
T = Q(237, 1000)


def bounds(box):
    """Return 'proven', 'excluded', or 'subdivide' for a closed box.

    Suffix 0 denotes a lower endpoint. Unsuffixed values of s, l, q, S, d,
    R, t, w, j, J, z, e and U are upper bounds. q denotes eta and l lambda.
    The quantities b, g, W, L1, L2 are lower bounds.
    """
    (s0, s), (l0, l), (q0, q) = box
    S0, S = s0*s0, s*s
    d0 = min(u*(2*q0-1) for u in (l0, l))
    d = max(u*(2*q-1) for u in (l0, l))
    R0 = (1-S)/(1-S*d0)
    R = (1-S0)/(1-S0*d)
    if S0 >= R or R0*S0 > T:
        return 'excluded'
    t = min(T, R*S)
    w = (1-d0)/(2-S*(1+d0))
    z, e = l*q, l*(1-q0)
    if not (0 <= w <= 1 and 2/(1-s0) > w):
        raise ArithmeticError('invalid bound for w')
    j = R/(2/(1-s0)-w)
    J = min(j*z, (1-s0)/2)

    # b and D0 must be checked before assuming U >= C.
    slope = HALF - max(t*(1-a) + j*a for a in (q0, q))
    b = HALF + min(l0*slope, l*slope)
    D0 = t*e + R*s*z/(2-s*w)
    if b <= C or b*(b-C) < 2*(1-b)*D0:
        return 'subdivide'

    B = 2-s*w
    g = (2*B + s0*B*B - R*s*z/C)/(1+t*z/C)
    if g <= 0:
        return 'subdivide'
    W = 1-4*R*s/((1+C)*g)
    if W < 0:
        return 'subdivide'

    U = min(Q(1), R+t*e, 1-S0+t*z)
    if U < C:
        return 'excluded'
    # Lower bound for the last scalar inequality, divided by lambda.
    L1 = W*(1-C-J)
    L2 = 1+C+J - (C+J+2*t)*U/C
    if min(a*L1+(1-a)*L2 for a in (q0, q)) < 0:
        return 'subdivide'
    return 'proven'


def certify():
    stack = [(((Q(0), Q(7, 10)), (Q(0), Q(1)), (Q(0), Q(1))), 0)]
    proven = excluded = deepest = 0
    while stack:
        box, depth = stack.pop()
        deepest = max(depth, deepest)
        flag = bounds(box)
        if flag == 'proven':
            proven += 1
        elif flag == 'excluded':
            excluded += 1
        elif flag == 'subdivide' and depth < 75:
            axis = depth % 3
            lo, hi = box[axis]
            mid = (lo+hi)/2
            for segment in ((lo, mid), (mid, hi)):
                child = box[:axis] + (segment,) + box[axis+1:]
                stack.append((child, depth+1))
        else:
            raise ArithmeticError(('unresolved', box))
    print('Scalar certificate passed. Proven, excluded, maximum depth:',
          proven, excluded, deepest)


def fock(state, sign):
    """Active modes H_0,...,H_3,V_0,...,V_3. The second pair bypasses.

    Expand each input monomial using entries of 2*W4. The state and four
    optical columns together contribute denominator 2 * 2**4 = 32. Multiply
    the squared polynomial coefficient by the output factorials.
    """
    out = defaultdict(int)
    signals = ((0, 1), (4, 5)) if state == 'Phi' else ((0, 5), (4, 1))
    for signal, relative in zip(signals, (1, sign)):
        for pair in ((2, 3), (6, 7)):
            terms = {(0,)*8: relative}
            for col in signal+pair:
                step = defaultdict(int)
                for record, coeff in terms.items():
                    for j in range(4):
                        idx = 4*(col//4) + j
                        nxt = list(record)
                        nxt[idx] += 1
                        step[tuple(nxt)] += coeff*(-1)**bin(j & col).count('1')
                terms = step
            for record, coeff in terms.items():
                out[record] += coeff
    probs = {n: Q(c*c*prod(factorial(m) for m in n), 32**2)
             for n, c in out.items() if c}
    if sum(probs.values()) != 1:
        raise ArithmeticError('Fock normalization failed')
    return probs


def witness():
    outputs = [fock(label, sign) for label in ('Phi', 'Psi') for sign in (1, -1)]
    # Check both integer parity rules on every reachable record.
    for label, out in enumerate(outputs):
        for n in out:
            m = sum(n[:4])
            if (m % 2) != (label // 2):
                raise ArithmeticError(('wrong group parity', label, n))
            if m in (0, 4):
                if sum(n in d for d in outputs) != 2:
                    raise ArithmeticError(('unexpected endpoint', n))
                continue
            rows = (1, 3, 5, 7) if m % 2 else (2, 3, 6, 7)
            if (sum(n[i] for i in rows) % 2) != label % 2:
                raise ArithmeticError(('wrong sign parity', label, n))
    successes = [sum(p for n, p in out.items() if sum(n in d for d in outputs) == 1)
                 for out in outputs]
    if successes != [HALF, HALF, 1, 1] or sum(successes)/4 != Q(3, 4):
        raise ArithmeticError(successes)
    print('Fock check passed. Phi+, Phi-, Psi+, Psi-:',
          ', '.join(map(str, successes)), 'mean:', sum(successes)/4)


if __name__ == '__main__':
    certify()
    witness()
