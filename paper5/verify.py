"""Independent integer verifier, Python >=3.7 and NumPy. Run with assertions."""
import gzip, json, sys
from fractions import Fraction as Fr
from itertools import permutations, product
from functools import lru_cache
from collections import Counter
from pathlib import Path
import numpy as np

if not __debug__: raise RuntimeError("enable assertions")
P=range(5)
H=((0,1,2,3,4),(1,0,3,2,4),(2,3,0,1,4),(3,2,1,0,4))
flip=(0,1,3,2,4)
G=H+tuple(tuple(flip[i] for i in p)for p in H)
@lru_cache(None)
def rperm(r,p):return tuple(tuple(sorted(p[i]for i in a)) for a in r)
@lru_cache(None)
def canon(t,small):
    return min(tuple(sorted(rperm(r,p)for r in w))
               for p in (H if small else G)
               for w in (t,tuple((b,a)for a,b in t)))
def check(M,d):
    assert len(M)==6 and tuple(map(len,M))==d
    assert all(type(i)is int and i in P for part in M for i in part)
    return tuple(tuple(sorted(part))for part in M)
def times(M,N):
    assert len(M)==len(N)
    return tuple(tuple(sorted(x+y))for x,y in zip(M,N))
def term(M,n=3):
    assert all(not M[i] and not M[i+3]for i in range(n,3))
    return tuple((M[i],M[i+3])for i in range(n))
def unit(j,i):
    k=[(),(),()];k[j]=(i,)
    return tuple(k+k)
def add(E,t,w,small=False):
    if w:
        assert all(len(a)==len(b)==2 for a,b in t)
        E[canon(tuple(sorted(t)),small)]+=w
def F(i,j):
    return [tuple((k,)for k in abc)for abc in permutations((i,j,4))]
A,C,D=F(0,2),F(0,3),F(1,2)
def error(E):
    count=0
    for t,c in E.items():
        if c:
            assert type(c)is int
            weight=12**(3-len(t))
            for a,b in t:
                weight*=12//len(set(a+b))
            count+=abs(c)*weight
    return Fr(count,12**3)
def verify(file):
    with gzip.open(file,'rt')as f:att=json.load(f)
    d=att['scale'];assert type(d)is int and d>0
    a,b=att['coeff'];assert type(a)is int and type(b)is int
    E0,E3,E2,E1=[Counter()for i in range(4)]
    for typ,raw,h in att['psd']:
        assert type(typ)is int and typ in (0,1,2,3,6)
        n=3 if typ==6 else (3,3,2,1)[typ]
        de=tuple(map(len,raw[0]))
        if typ==6:assert de in ((2,0,2,2,0,0),(2,0,1,2,0,1))
        else:assert all(de[i]+de[3+i]==(2 if i<n else 0)for i in range(3))
        raw=[check(m,de)for m in raw]
        if typ==0:
            assert len({tuple(sum(v.count(i) for v in m)%2 for i in P)for m in raw})==1
        assert h and all(len(r)==len(raw)and all(type(v)is int for v in r)for r in h)
        assert all(sum(x*x for x in col)<2**63 for col in zip(*h))
        hh=np.array(h,dtype=np.int64)
        mat=hh.T@hh
        conjugates=[m[3:]+m[:3]for m in raw]
        if typ==6:conjugates=[(b,a,c,e,d0,f) for a,b,c,d0,e,f in conjugates]
        for i,M in enumerate(raw):
            for j in range(i+1):
                w=int(mat[i,j])*(1 if i==j else 2)
                if not w:continue
                t=term(times(M,conjugates[j]),n)
                if typ==0:
                    add(E0,t,w,True)
                    add(E0,tuple(rperm(r,flip)for r in t),w,True)
                    add(E3,t,w)
                elif typ==6:add(E3,t,w)
                elif typ==1:add(E0,t,-2*w,True)
                else:add(E2 if typ==2 else E1,t,w)
    for f in (C,D):
        for u,v in product(f,repeat=2):
            for t in product(P,repeat=3):
                h=tuple((i,)for i in t)
                add(E0,term(times(u+v,h+h)),-2*d*d,True)
    for w,*body,k in att['mult']:
        assert type(w)is int and type(k)is int
        if k in (0,1):
            p,q=body
            M=check(p+q,(1,1,1,2,2,2))
            for r in (A if k==0 else C):add(E0,term(times(M,r+((),)*3)),-w,True)
            if k==1:
                for r in D:add(E0,term(times(M,r+((),)*3)),w,True)
        else:
            assert k in (3,4)
            n=k-1
            deg=(2,1,0)if k==3 else (2,2,1)
            r,=body
            M=check(r,deg+deg)
            for i in P:add(E2 if n==2 else E3,term(times(M,unit(n-1,i)),n),-w)
            if M[n-1]==M[n+2]:add(E1 if n==2 else E2,term(M,n)[:-1],w)
    for i,j in product(P,repeat=2):
        add(E1,term(times(unit(0,i),unit(0,j)),1),-(a if i<4 else b))
    e=[error(E)for E in (E0,E3,E2,E1)]
    print("scale",d,"coeff",a,b,"errors",*e)
    upper=(4*a+b+sum(e))/(24*d*d)
    print("P <=",upper,"~",float(upper),flush=True)
    return upper
if __name__=='__main__':
    v=verify(sys.argv[1]if len(sys.argv)>1 else Path(__file__).with_name('complex_cert.json.gz'))
    assert v<Fr(5872188476,10**10)
    print("PASS")
