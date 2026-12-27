"""Integer/rational enclosure for odd k, K=k+1 >=4096. Run with assertions.
Uses no solver and reads no data files. Decimal is only a square-root seed.
"""
from decimal import Decimal, localcontext
from fractions import Fraction as F
from collections import Counter
from functools import lru_cache
from pathlib import Path
import sys,csv
if not __debug__:raise RuntimeError("enable assertions")
q1,q2=F('1.501'),F('2.123')
threshold=4096
h=F(1,threshold)
zero=F(0)
@lru_cache(None)
def down(x):
    x=F(x)
    assert x>=0
    n=10**12
    with localcontext() as ctx:
        ctx.prec=55
        a=int((Decimal(x.numerator)/Decimal(x.denominator)).sqrt()*n)
    assert a*a*x.denominator<=n*n*x.numerator<(a+1)**2*x.denominator
    return F(a,n)
def root(x):return down(x)+F(1,10**12)
def basic(h):
    assert h==F(1,4096)
    assert (3+h)**2/(8*(1-h*h))<=F('1.126')
    assert q1*q1>=2*F('1.126') and q2*q2>=4*F('1.126')
    assert F(3,2)/(1-h*h)<=q1
    assert 6*(1+h)/2+2*q1<=11 and 6*(1+h)/(1-h*h)+18<=31
    assert 4+64*(1+h)**2<=81*(1-3*h)**2
    assert F('1.54')**2>F(64,27)
    assert 4*root(2)+root(8)<=F('8.5')
    assert 4*64*3996>592**2
def inputs(h,d,rho0=None,coarse=False):
    r=root
    sigma=min(d,1)
    c=r(1+h);rho=c
    y0=F(9,2)*r(h)
    y=y0+r(2*(1+h)*(2+d)/(1-3*h)+y0*y0)
    if coarse:y=min(y,max(3,(2+d)/down(d)))
    p=r(((y+r(d*sigma))*r(F(1,2))+r((1+h)*sigma))**2+sigma)
    ds=(q1*(1+h)/2+22*p*p*h)/(1-84*h)
    M=2*(1+h)*(2+d)
    ml=1+d+r(2*d)
    mh=(1+r(2*d)) if not coarse else 2+d
    assert coarse or d<=1
    mu0=2+d
    if rho0 is not None:
        c=1+h+r(2*h)
        rho=rho0+r(2*h)
        assert 1-2*(2+d)/80 > F('.92')
        mu=(c*r(1+d)+rho)**2
        mu0=min(mu0,(c*r((d+81*(1+d/2)*h)/F('.92'))+rho)**2)
        M=min(M,2*mu)
        mh=min(mh,(c*r(r(2*d))+rho)**2)
    G0=r(2)*y+r(2*d*sigma)+F(17,2)*r(sigma)
    G=r(2)*c*y+r(2*d*sigma)*c+F(17,2)*rho*r(sigma)
    a=c*r(1+16*h)+2*r(h)
    b=rho*r(1+16*h)+2*r(h)
    def lam(x):return (r((1+16*h)*x)+r((4+2*d)*h))**2
    ml=lam(ml);mh=lam(mh)
    rl=2*a*a*(1+d)+2*r(2*d)*b*(a+b)
    gain=1
    d0=d
    if d0<F(2,5):gain=min(1,r(4*(1+2*d0)**3/(27*(1-r(2*d0)))))
    rh=2*r(2*d)*a*(a+b)+F('1.54')*b*b+2*gain*a*b
    rl1=2*a*b*(1+d)
    if coarse:rh=a*a*(2+d+2*r(2*d)+F('1.54')+r(2*(4+d)))
    pc1=2*q1*ds*M
    pc2=2*q1*ds*(4+d)*(r(2*h)+2*h)
    pm1=2*q1*p*G
    pm2=q1*(r(2*sigma)*G+2*r(h)*G0*p)+2*G*6*h*(1+r(d))*p
    pm3=2*G*q1*(2*(2+d)*h*p+r(2*sigma)*(2+d))
    qoff=1-16*h
    k1=2*q2+8*6*h*p*p
    k2=2*4*6*ds*h*(1+r(d))
    def A(L):
        if L==0:return 0
        u=3*L//2
        return F((u+1)*(3*L-u),4*L)
    def cost(ll,lh,l2):
        assert lh>=2 and (coarse or ll>=2)
        if coarse:
            assert ll==0
            f=A(lh)
            nm=lh
        else:
            f=A(ll)+A(lh)
            nm=min(ll,lh)
        beta=1-2*mu0/l2
        l2m=qoff-mh/lh
        den=l2m*beta-rh/lh
        assert min(l2m,den,beta)>0
        if not coarse:
            l1m=qoff-ml/ll
            a=(2-d)*l1m-l2m-rl/ll+rh/lh
            assert min(l1m,a)>0
            den-=(rl1/ll)**2/(4*a)
        assert den>0
        ans=f*k1+min(pc1,pc2+f*k2)+min(pm1,pm2+pm3/nm)+l2m*(l2+1)
        return ans/den
    return cost
def ceil(x,n):
    return F((x.numerator*n+x.denominator-1)//x.denominator,n)


def dcap(C):
    assert 3*C*h<2
    return C*h/(1-F(3,2)*C*h)


Cmax=F(228)
Dmax=max(F('.035'),ceil(dcap(Cmax),10000))
Hconst=F('.04')
U0=F('.09')
def coarse():
    d=F('14.1')
    B=2+24/(1-h)+F('21.48')*h
    assert 1+B/(1+down(1-h*B))<d
    for d0,params,cap,nextd in [
        ('14.1',(0,153,202),1310,'1'),
        ('1',(51,41,59),600,'.2'),
        ('.2',(12,28,34),261,'.08'),
        ('.08',(9,22,30),228,'.0608')]:
        assert F(d0)==d
        C=inputs(h,d,coarse=d>1)(*params)
        assert C<=cap and dcap(F(cap))<=F(nextd)
        print('startup',d0,params,ceil(C,100),'<=',cap)
        d=F(nextd)
    assert d==Dmax and d<F('.12')
    assert (d+75*(1+d/2)*h+F('1.25')/74)/(1-F('1.25')/74)<d+Hconst
    assert 8*(1+d)*h+2*root(d*h)+4*(1+h)*(1+d/2)*root(h)<U0
    q=F(1,2)+(d+4)*h
    assert F(5,2)+(q+root(2*d))/(1-2*d*h)<F('3.01')+root(2*d)
    assert 1/(1-2*d*h)<F('1.001')

def gcap(d,x,y):
    H=d+Hconst
    def g(t):
        return min(F(1),root(1+d-t)+root(d),root(1+F(3,2)*d-t+root(2*d*H)))
    return min(g(y),g(x)+root(H),root(1+d-x+(root(H)+root(d/2))**2))

def ev(d,p,x,y,P,P1,x1,t):
    R=2+d-P
    E=h*p+(1+h)*(d/2+root(d*min(R,1+d-y)))
    F0=2*h*p*p+(1+h)*(P1*d/2+root(2*d*x1*x1*R))
    return E,F0

@lru_cache(None)
def ccap(d,rho):
    # A single parameter choice per box is enough.
    choices = ((300,5,8,7),(410,6,11,10),(510,6,13,13),
               (620,6,15,16),(710,7,17,19),(810,7,18,22),
               (900,8,20,25),(1000,8,22,30))
    for limit,a,b,c in choices:
        if 1000*rho<=limit:
            return ceil(inputs(h,d,rho)(a,b,c),100)
    raise AssertionError(rho)


def test(x,x1,y,y1):
    # Lower endpoints x,y. Closed upper endpoints x1,y1.
    if y>x1:
        return 'order'
    x=max(x,y)
    y1=min(x1,y1)
    P=x+y
    P1=x1+y1
    p=root((x1*x1+y1*y1)/2)

    C=Cmax
    d=Dmax
    for _ in range(8):
        if x>1+d or P>2+d:
            return 'outside'
        rho=ceil(gcap(d,x,y),500)
        newC=min(C,ccap(ceil(d,5000),rho))
        if newC==C:
            break
        C=newC
        d=ceil(dcap(C),100000)
    alpha=C*h/(1-C*h)
    t=1+d/2
    for _ in range(3):
        if x>1+d or P>2+d:
            return 'outside'
        rho=gcap(d,x,y)
        E,F0=ev(d,p,x,y,P,P1,x1,t)
        t=min(t,ceil(d+(p+E)**2,100000))
        d=min(d,ceil(alpha*t,100000))
    if x>1+d or P>2+d:
        return 'outside'
    rho=gcap(d,x,y)
    E,F0=ev(d,p,x,y,P,P1,x1,t)
    g=(2+d-P+U0)/2+t*h
    e=8*(1+d)*h+2*root(d*h)+4*(1+h)*root(g*t*h)
    g=(2+d-P+e)/2+t*h
    e=8*(1+d)*h+2*root(d*h)+4*(1+h)*root(g*t*h)
    zeta=(down(1-alpha)-(1+h)*(root(alpha*d)/2+min(root(alpha*(1+d-y)),root(alpha)*rho+root(alpha*d))))/(1+h)
    assert zeta>F('.4')
    p0=zeta*((1-4*h)*zeta-root(alpha*h)-2*(1+h)*root(g*h))/(1+h)
    if p<p0:
        return 'small-p'
    def convex(lo,hi):
        return max(lo*lo-lo,hi*hi-hi)
    B=convex(x,x1)+convex(y,y1)+min(2*F0,4*p*E)+2*E*E+2*d+2*t*h+e
    bmin=max(0,2*down((x*x+y*y)/2)-P1-2*e)
    if B<bmin:
        return 'budget'
    ymin=(y+down(max(0,y*y-2*(B-bmin))))/2
    if ymin<=0:return None
    xmin=(x+down(max(0,x*x-2*(B-bmin))))/2
    coeff=max(F(17,6),((F('3.01')+root(2*d))/ymin+F('1.001'))/2)
    q=F(1,2)+d*h+4*h
    ell=(1+d)*root(F(1,2))+E
    loss1=F(3,2)*e+2*root(8*g*t*h)+2*root(8)*t*h+d/2+root(2*d*h)
    loss2=(1+h)*root(8*t*h)+h*P1/2+2*root(d)*E+4*root(h)*d*(ell+root(d))
    loss2+=root(d*h)*(P1+root(2)*E+2*d*root(h))
    loss2+=(1+2*ell*root(q))*root(2*d*h)+4*h*ell*ell+4*d*ell*root(q)
    lhs=(1-q)*P
    rhs=coeff*(B-bmin)+F(17,6)*bmin+2*q/(coeff*(4-2*d))+loss1+loss2/(1-2*d*h)
    if lhs>rhs:return 'parity'
    for tau in [F(j,10) for j in range(9,-1,-1)]:
        c0=F(13,6)+F(2,3)*tau
        coeff=max(c0,((F('3.01')+root(2*d))*max(1/xmin,tau/ymin)+F('1.001'))/2)
        lhs=(1-q)*(x+tau*y)
        rhs=coeff*(B-bmin)+c0*bmin+(1+tau*tau)*q/(coeff*(4-2*d))+loss1+loss2/(1-2*d*h)
        if lhs>rhs:return 'weighted'
    return None


def cover(maxdepth=13):
    stack=[(zero,F('1.12'),zero,F('1.12'),0)]
    states=Counter()
    depth=Counter()
    area=F(0)
    rows=[]
    while stack:
        x,X,y,Y,n=stack.pop()
        result=test(x,X,y,Y)
        if result:
            states[result]+=1
            depth[n]+=1
            area+=(X-x)*(Y-y)
            rows.append((n,x,X,y,Y,result))
            continue
        if n>=maxdepth:
            raise AssertionError(('unresolved',x,X,y,Y))
        u,v=(x+X)/2,(y+Y)/2
        stack.extend([(x,u,y,v,n+1),(u,X,y,v,n+1),
                      (x,u,v,Y,n+1),(u,X,v,Y,n+1)])
    assert area==F('1.12')**2
    if '--csv' in sys.argv:
        with Path(__file__).with_name('boxes.csv').open('w',newline='',encoding='utf-8') as out:
            writer=csv.writer(out)
            writer.writerow(('depth','x_min','x_max','y_min','y_max','reason'))
            writer.writerows(rows)
    print('Leaf boxes:',dict(states))
    print('Counts by depth:',sorted(depth.items()))
    print('Area:',area)
    print('Parameter cache:',ccap.cache_info())


if __name__=='__main__':
    basic(h)
    coarse()
    cover()
    print('PASS',threshold)
