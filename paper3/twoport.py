"""Exact combinatorial and numerical checks for the four-station source. No packages."""
from math import comb,prod,sqrt
from itertools import combinations,product
from fractions import Fraction as Q
from collections import Counter
def B(r):return Q(3,256)*(Q(2,3)*r*(1-r)**2)**4
def rate2(r):return 48*B(r)/(1+r*r)**4
def rate4(r):return 16*B(r)/(1+r)**4
for m in range(1,5):
    maximum=other=0;count=0
    ss=range(1,1<<m)
    for mask in range(1<<len(ss)):
        fam=[z for z in ss if mask&(1<<(z-1))]
        if any((a&b) in [a,b] for a,b in combinations(fam,2)):continue
        count+=1
        sz=[bin(z).count('1') for z in fam]
        score=sum(2**j*comb(m-j,(m-j)//2) for j in sz)*2**(4-m)
        maximum=max(maximum,score)
        if sz.count(2)<5:other=max(other,score)
    print('ordinary sites',m,'families',count,'max',maximum,'max excluding >=5 pairs',other)
    assert other<=32
raw=Q(1,3)
assert 32*B(raw)<rate2(Q(7,24))
print('max outside all-equal condition',32*B(raw),float(32*B(raw)))
l=Q(295597742522,10**12);u=l+Q(1,10**12)
def deriv(x):return 1-3*x-x*x-x*x*x
assert deriv(l)>0>deriv(u)
x=float((l+u)/2)
print('r',x,'power',(1+x/sqrt(1+x*x))/2,'ideal',float(rate2(x)),'joint',float(rate2(x)*5/6))
def direct(r,t,mode):
    p=1/(1+t*t);w=(1/t-t)/2;other=1-p
    hist=Counter();pr=0
    for records in product([0,1,2],repeat=4):
        v=prod((1/t**2,-1,t*t)[i] for i in records)
        b=prod((-1/t,-w,t)[i] for i in records)/r**2
        if abs(v)==abs(b)==1:
            hist[tuple(sorted(records)),v,b]+=1
            pr+=3*(Q(2,3)*r*(1-r)**2)**4*prod((other**2,2*p*other,p**2)[i] for i in records)
    print('mode',mode,'p',p,'ratios',hist,'prep',pr,float(pr))
    return pr,hist
a,h=direct(Q(7,24),Q(3,4),'double')
assert a==rate2(Q(7,24))==Q(16748793615841,455625000000000000)
assert h=={((0,1,1,2),1,-1):12}
assert rate4(Q(1,3))==Q(1,177147)
# For the split case w^2=r=1/3 and t=w, only k=4 can pass the product test.
print('split p=3/4',rate4(raw),'max',rate4((sqrt(17)-3)/4))
print('OK')
