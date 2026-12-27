"""Exact 12-photon path expansion. Standard library only; no external files."""
from itertools import product
from collections import defaultdict, Counter
from fractions import Fraction as F
from math import factorial, prod, comb
from decimal import Decimal, getcontext

getcontext().prec = 38

# a+b*w, where w^2+w+1=0. Unnormalized amplitudes remain integral.
Z, I = (0, 0), (1, 0)
W = [I, (0, 1), (-1, -1)]

def add(x,y):
    return x[0]+y[0], x[1]+y[1]

def mul(x,y):
    a,b=x
    c,d=y
    return a*c-b*d, a*d+b*c-b*d

def scale(x,n):
    return x[0]*n, x[1]*n

def norm(x):
    return x[0]**2-x[0]*x[1]+x[1]**2

def consume_site():
    # Exact creation-operator transformation for each of three individual inputs.
    # Modes 0-2 stay a,b,c. Modes 3-5 are tapped at this site and 6-8 at the next.
    # Each input contributes a common 1/sqrt(3). Each tap contributes another
    # sqrt((1-r)/3), each survivor in a or c sqrt(r). These common factors
    # are restored only after obtaining a complete output Fock record.
    poly={(0,)*9:I}
    for p in range(3):
        exp=[0,p,2*p,0,0,0,2*p,2*p+1,2*p+2]
        out=defaultdict(lambda: Z)
        for state,x in poly.items():
            for j,q in enumerate(exp):
                target=state[:j]+(state[j]+1,)+state[j+1:]
                out[target]=add(out[target],mul(x,W[q%3]))
        poly={state:y for state,y in out.items() if y!=Z}
    return poly

def site_norm(poly,r):
    return sum(F(norm(x)*prod(factorial(n) for n in t),27)*r**(t[0]+t[2])
               *((1-r)/3)**sum(t[3:]) for t,x in poly.items())

def direct():
    poly=consume_site()
    for r in [F(0), F(1,4), F(1,3), F(5,16), F(1)]:
        assert site_norm(poly,r)==1
    # Dynamic programming. Registers: all 12 detector ports followed by the
    # surviving triples for sites already expanded. Keep every final Fock term
    # from every source, subject only to exactly two counts per detector station.
    frontier={(0,)*12:I}
    for i in range(4):
        out=defaultdict(lambda: Z)
        for state,x in frontier.items():
            for local,y in poly.items():
                h=list(state[:12])
                for j in range(6):
                    h[(3*i+j)%12]+=local[3+j]
                totals=[sum(h[3*j:3*j+3]) for j in range(4)]
                if max(totals)>2 or i>0 and totals[i]!=2 or i==3 and totals[0]!=2:
                    continue
                u=tuple(h)+state[12:]+local[:3]
                out[u]=add(out[u],mul(x,y))
        frontier={u:v for u,v in out.items() if v!=Z}
        print("packed nonzero coefficients after unit",i+1,len(frontier))
    by_count=defaultdict(dict)
    for s,c in frontier.items():
        by_count[s[:12]][s[12:]]=c
    assert len(by_count)==6**4
    a,b,c=(tuple(int(i%3==label) for i in range(12)) for label in range(3))
    num=Counter()
    prob=defaultdict(F)
    static=F()
    for h,terms in by_count.items():
        assert set(terms)=={a,b,c}
        k=sum(max(h[3*j:3*j+3])==1 for j in range(4))
        s=sum(i*v for i,v in enumerate(h))%3
        num[k,s]+=1
        A,B,C=terms[a],terms[b],terms[c]
        # B/A omits r^(-2) until the count-weighted probability computation.
        assert C==mul(A,W[s])
        assert scale(B,(-2)**k)==mul(A,W[-s%3])
        ff=prod(factorial(m) for m in h)
        weight=F(norm(A)*ff,3**20)  # A probability divided by r^4*(1-r)^8
        prob[k,s]+=weight
        if k==3 and s==0:
            assert C==A and scale(B,-8)==A
            static+=3*weight
    for k in range(5):
        for s in range(3):
            assert num[k,s]==comb(4,k)*27
            assert prob[k,s]==F(2,3)**4*F(comb(4,k)*2**k,243)
        print("k",k,"counts by S",tuple(num[k,s] for s in range(3)),
              "A conditional mass",sum(prob[k,s] for s in range(3))/F(2,3)**4)
    def aggregate(r):
        return 3*(1-r)**8*sum(z*min(r**4,F(1,4**k)) for (k,s),z in prob.items())
    return aggregate, static

def dec(r):
    return Decimal(r.numerator)/Decimal(r.denominator)

def benchmark():
    agg,stat=direct()
    chin=3*F(2,9)**8
    r=1/Decimal(8).sqrt()
    stationary=dec(stat)*r**4*(1-r)**8
    print("published Eq.(6)",chin,dec(chin))
    print("fixed no feed-forward",stationary,"factor",stationary/dec(chin))
    print("phase correction only",3*stationary,"factor",3*stationary/dec(chin))
    for t in [F(1,4),F(5,16),F(1,3)]:
        p=agg(t)
        assert p==3*(F(2,3)*t*(1-t)**2)**4*sum(
            F(comb(4,k)*2**k,81)*min(1,F(1,4**k)/t**4) for k in range(5))
        print("adaptive r",t,"P",p,dec(p),"factor",dec(p/chin),"joint times BSM",dec(p*F(5,6)))
    assert agg(F(1,4))==3*F(3,32)**4
    lo,hi=F(1,4),F(1,3)
    for _ in range(120):
        m=(lo+hi)/2
        if 520*m**3*(1-3*m)>1:
            lo=m
        else:
            hi=m
    assert lo>F(5,16) or hi<F(5,16)
    print("adaptive optimum r",dec(m),"P",dec(agg(m)),"factor",dec(agg(m)/chin))
    print("all 1296 herald patterns checked, all assertions passed")

if __name__=="__main__":
    benchmark()
