"""Rational checks for odd k. K=k+1 is even. No Python -O."""
from fractions import Fraction as F
from decimal import Decimal, localcontext
from pathlib import Path
from functools import lru_cache
import csv
if not __debug__:raise RuntimeError("enable assertions")
D=10**14
def lo(x):
    assert x>=0
    with localcontext()as c:
        c.prec=55
        a=int((Decimal(x.numerator)*D*D/Decimal(x.denominator)).sqrt())
    assert a*a*x.denominator<=D*D*x.numerator<(a+1)**2*x.denominator
    return F(a,D)
def up(x):return lo(x)+F(1,D)
def pass_for(h,z,show=False,exactK=True):
    # h bounds 1/K. z is the proposed lower bound on K*delta.
    # First bound 2*K*(1-lambda) using R=1-B/K.
    B=(2+24/(1-h))*z+F(537,25)*h*z*z
    R=1-h*B
    if R<=0:return False
    L=z+B/(1+lo(R))
    if L>1:return False
    # Refined quadratic, after cancelling the diagonal in the other signal basis.
    A=1-h*z*(1+h)/(1-h)
    C=(4+20/(1-h))*z+(F(562,25)+12/(1-h))*h*z*z
    if A<=h or A*A<=h*C:return False
    L=C/(A+lo(A*A-h*C))
    if L>1:return False
    # upper for K L_Gamma, lower for K S when s takes the maximal value
    alpha=1-h*(1-2*z) if exactK else F(1)
    assert z<=F(1,2)
    gamma=alpha*(L*up(F(1,2))+z)**2
    loss=(max(0,lo(L+z)-up(z)))**2/(4*(1+h))
    if show:print("z, L, gamma, cost, slack",*[format(float(t),'.12g')for t in (z,L,gamma,loss,(1-z)/(1+h)-L-gamma+loss)])
    return L+gamma-loss < (1-z)/(1+h)
def record(K):
    h=F(1,K);a=0;b=10**10
    while b>a+1:
        m=(a+b)//2
        if pass_for(h,F(m,10**10)):a=m
        else:b=m
    z=F(a,10**10);assert pass_for(h,z)
    r=1-(1+z/K)/(K+1)
    return K-1,z,r,F(-(-r.numerator*10**10//r.denominator),10**8)
if __name__=='__main__':
    for K in (4,6,8,10,12,20,40,100,1000,10000):
        k,z,r,c=record(K);print(k,z,round(float(c),8))
        pass_for(F(1,K),z,True)
    assert pass_for(F(1,4),F(1,27),True)
    assert pass_for(F(1,6),F(1,27),True,False)
    with Path(__file__).with_name('order.csv').open('w',encoding='utf-8',newline='')as f:
        w=csv.writer(f);w.writerow(['k','K_delta_lower','P_upper','P_upper_percent_ceiling'])
        for K in range(4,104,2):
            k,z,r,c=record(K);w.writerow([k,z,r,'%.8f'%float(c)])
