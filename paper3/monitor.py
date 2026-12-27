"""Paper 3 working note. Enumerate transmitted, missed, and detected outcomes."""
from itertools import product
from math import isclose, prod, comb

if not __debug__:
    raise RuntimeError("Run with assertions on.")

def probability(transmissions, efficiency):
    # For each photon, list transmission, missed reflection, detected reflection.
    options = [(t, (1-t)*(1-efficiency), (1-t)*efficiency) for t in transmissions]
    total = silent = true = 0.0
    for flags in product(range(3), repeat=len(options)):
        p = prod(row[flag] for row,flag in zip(options, flags))
        total += p
        if 2 not in flags:
            silent += p
        if not any(flags):
            true += p
    assert isclose(total,1)
    return silent,true

def compare(n,eta):
    sums = [0.0]*3
    for d in range(n+1):
        weight = comb(n,d)*3**(n-d)/4**n
        policies = [[3**(-d)] + [1]*(n-1),
                    [1/3]*d + [1]*(n-d),
                    [3**(-d/n)]*n]
        equalized = []
        for m in range(1,n+1):
            si,tr=probability([3**(-d/m)]*m+[1]*(n-m),eta)
            assert isclose(3**d*tr,1)
            assert isclose(3**d*si,(eta+(1-eta)*3**(d/m))**m)
            equalized.append(3**d*si)
        assert all(y<=x+1e-12 for x,y in zip(equalized,equalized[1:]))
        for i,policy in enumerate(policies):
            silent,true=probability(policy,eta)
            assert isclose(3**d*true,1)
            sums[i]+=weight*3**d*silent
    assert isclose(sums[0],eta+(1-eta)*(3/2)**n)
    assert isclose(sums[1],(1+(1-eta)/2)**n)
    return [3/(2+w) for w in sums]

if __name__=='__main__':
    print("monitor efficiency | one filter | local | distributed")
    for eta in (0.90,0.95,0.99,1.0):
        print(f"{eta:.0%}",*(f"{f:.4%}" for f in compare(4,eta)))
    print("PASS")
