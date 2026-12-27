"""Verify the conditional four-output source by exact arithmetic (Python 3.9+).

A number is a pair a,b for a + b*q where q^2 = -2.  Each row is stored
without its positive normalization, whose square is checked separately.
"""
from fractions import Fraction as F
from itertools import product
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

def c(a, b=0):
    return (F(a), F(b))

def add(x, y):
    return x[0]+y[0], x[1]+y[1]

def conj(x):
    return x[0], -x[1]

def mul(x, y):
    a,b=x
    d,e=y
    return a*d-2*b*e, a*e+b*d

def mag(x):
    return mul(x,conj(x))[0]

def inv(x):
    return mul(conj(x),c(1/mag(x)))

def dot(x, y):
    a=c(0)
    for u,v in zip(x,y):
        a=add(a,mul(u,v))
    return a

def orthogonal(matrix, denominators):
    assert len(matrix)==len(denominators)
    for i,row in enumerate(matrix):
        assert len(row)==len(matrix)
        for j,other in enumerate(matrix):
            assert dot(row,list(map(conj,other)))==c(denominators[i] if i==j else 0)

one=c(1)
neg=c(-1)
zeta=c(F(-1,3), F(2,3))
nz=mul(neg,zeta)
U=[[one,one,one,one],[one,zeta,neg,nz],[one,neg,one,neg],[one,nz,neg,zeta]]
# S1 has its first two rows multiplied by 2 (and their squared norms by 4).
S1=[[c(4),c(2,-1),c(0,1)],[c(0),c(2,1),c(4,-1)],
    [c(-1,-1),c(2,F(1,2)),c(-1,F(1,2))]]
S2=[[c(4,1),c(2,-1)],[c(0,-1),c(2,1)]]
rotations=[(S1,[24,24,9]),(S2,[24,8]),([[one]],[1])]
orthogonal(U,[4]*4)
for S,D in rotations:
    orthogonal(S,D)

# Coefficients on u^2, uv, v^2 for the detected Fock record.
# Conditional on two photons arriving in the first input, the probability
# of a double is |u_i|^4 and of a split is 2 |u_i u'_j|^2.
weights=[]
a=[row[0] for row in U]
b=[row[1] for row in U]
for i in range(4):
    t=b[i]
    assert mag(t)==1
    weights.append((F(1,16),t,mul(t,t)))
    if i==3:
        break
    S,D=rotations[i]
    for row,d in zip(S,D):
        x=dot(row,a[i+1:])
        y=dot(row,b[i+1:])
        if mag(x)==0:
            assert mag(y)==0
            continue
        assert mag(x)==mag(y)
        alpha=x
        beta=mul(c(F(1,2)),add(y,mul(t,x)))
        gamma=mul(t,y)
        B,C=mul(beta,inv(alpha)),mul(gamma,inv(alpha))
        assert mag(B)==F(1,3) and mag(C)==1
        assert mul(inv(t),mul(y,inv(x))) in (zeta,conj(zeta))
        weights.append((mag(x)/(8*d),B,C))
assert [16*p for p,b,d in weights]==[1,3,3,1,3,1,1,2,1]
assert sum(p for p,b,d in weights)==1

# Enumerate all ways to tap the four nonzero source monomials.
# A^3, B^3, C^3, ABC are obtained by the first Fourier transform.
def retained(n):
    candidates=[]
    for a,b,d in [(3,0,0),(0,3,0),(0,0,3),(1,1,1)]:
        for left in range(a+1):
            for right in range(d+1):
                candidates.append((left,right,(a-left,b,d-right)))
    def append(chain):
        if len(chain)==n:
            if chain[0][0]+chain[-1][1]==2:
                yield tuple(e[2] for e in chain)
            return
        for e in candidates:
            if not chain or e[0]+chain[-1][1]==2:
                yield from append(chain+[e])
    return list(append([]))

def check(n):
    assert sorted(retained(n))==sorted([(v,)*n for v in ((1,0,0),(0,1,0),(0,0,1))])
    for _,B,C in weights:
        # beta=-sqrt(3) B, so the actual filter is Bcor/sqrt(3).
        Bcor=mul(neg,inv(B))
        assert mag(Bcor)/3 in (F(1), F(1,3))
        assert mul(mul(neg,B),Bcor)==one
        assert mul(C,conj(C))==one
    mass=F()
    for trial in product(weights,repeat=n):
        mass+=prod(p for p,b,d in trial)
    assert mass==1
    P=3*F(8,81)**n*mass
    assert P==2**n*3*F(2,9)**(2*n)
    print(n,"sites,",9**n,"records, probability",P,float(P))
    return P

if __name__=='__main__':
    for n in (2,3,4):
        p=check(n)
    assert p==F(4096,14348907)
    print("joint for four qutrits and ideal Bell measurement",p*F(5,6))
    print("PASS")
