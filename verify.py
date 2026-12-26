"""Exact certificate for the research note. Python 3.10+, standard library.
Run python verify.py. All acceptance comparisons are rational.
This verifies scalar estimates only, not the geometric or analytic proof.
"""
from fractions import Fraction as F
from math import isqrt, comb
from itertools import product

def check(test, msg):
    if not test:
        raise ArithmeticError(msg)

class I:
    """Closed rational intervals, with no floating-point evaluation."""
    def __init__(self, l, r=None):
        self.l = F(l)
        self.r = self.l if r is None else F(r)
        check(self.l <= self.r, "empty interval")
    def __add__(self, x):
        x = box(x)
        return I(self.l+x.l, self.r+x.r)
    __radd__ = __add__
    def __neg__(self): return I(-self.r, -self.l)
    def __sub__(self, x): return self + (-box(x))
    def __rsub__(self, x): return box(x) - self
    def __mul__(self, x):
        x = box(x)
        p = [a*b for a,b in product((self.l,self.r),(x.l,x.r))]
        return I(min(p),max(p))
    __rmul__ = __mul__
    def __truediv__(self, x):
        x = box(x)
        check(x.l*x.r > 0, "interval contains zero")
        return self*I(1/x.r,1/x.l)
    def __rtruediv__(self, x): return box(x)/self
    def __pow__(self, k):
        check(isinstance(k,int) and k>=0, "power")
        a,b = self.l**k,self.r**k
        low = 0 if k and k%2==0 and self.l<=0<=self.r else min(a,b)
        return I(low,max(a,b))
    def __str__(self):
        n = 10**12
        def dec(i): return ('-' if i<0 else '')+str(abs(i)//n)+'.'+str(abs(i)%n).zfill(12)
        return '['+dec(self.l*n//1)+', '+dec(-((-self.r*n)//1))+']'

def box(x): return x if isinstance(x,I) else I(x)

def root(n):
    q=10**30
    z=isqrt(n*q*q)
    return I(F(z,q), F(z+1,q))

def atan_inv(n):
    term=lambda i: F((-1)**i,(2*i+1)*n**(2*i+1))
    s=sum(term(i) for i in range(28))
    return I(s,s+term(28))

pi=16*atan_inv(5)-4*atan_inv(239)
r2,r3=root(2),root(3)
kap=(1+r2)/2

def ellipse(b):
    # p = pi * sum binom(1/2,n) (-m)^n binom(2n,n)/4^n.
    m=1-b*b
    t=S=F(1)
    for n in range(1,121):
        t*=F(2*n-3,2*n)*m*F(2*n-1,2*n)
        S+=t
    check(t<0 and 0<m<1,"series sign")
    return pi*I(S+t*m/(1-m),S)

def audit_old():
    k=F(2,5); R=F(2,7); g=1-k; lam=F(11,25)
    f=F(2,5); b=F(1,8); c=F(7,2); A=lam/4
    B=f/(2*A); M=f*g*g; p0=F(7,1250)
    U=lambda q:(1-q)**2+k*k*q*q
    V=lambda q:q*q+(1-k*q)**2
    a=1-R
    check(a>k and g*R<2*k and 4*f*f*(1+k*k)**3<1,"caps")
    check(3045**2<4*2523*1225,"convexity UV")
    for q in [a,a+b]:
        check(U(q)<=F(8,49) and U(q)*V(q)<=F(400,2401),"UV")
    check(((1+k)**2/(4*F(400,2401)))**2*149>(10*c)**2,"steep")
    check((F(3,10)*(1+k))**2>4*F(8,49)*(c*b)**2,"shallow")
    check(((1-k*k)/(1+k*k))**2/4>(c*b*b*r2).r,"two tags")
    check(c*b*b>max(f*R*g*g,A*g*g) and B*R<1,"reduction")
    # Independently build H(s,t) by two-variable polynomial arithmetic.
    def add(*args):
        z={}
        for d in args:
            for ij,x in d.items():z[ij]=z.get(ij,0)+x
        return z
    def mul(*args):
        out={(0,0):F(1)}
        for d in args:
            if not isinstance(d,dict): d={(0,0):F(d)}
            out=add(*({(i+k,j+l):v*w} for (i,j),v in out.items()
                      for (k,l),w in d.items()))
        return out
    v={(0,0):R,(1,0):-1}; w={(0,0):R,(0,1):-1}; one={(0,0):F(1)}
    H=add(mul({(3,0):c/3,(0,3):c/3,(0,0):-p0},add(one,mul(-B*B,v,w))),
          mul(M,v,w,add(one,mul(-B/2,add(v,w)))))
    def coef(i,l,r):
        return sum(F(comb(r,d)*i**(r-d)*comb(l,d),40**r*comb(4,d))
                   for d in range(min(l,r)+1))
    tab={(i,l,r):coef(i,l,r) for i,l,r in product(range(5),repeat=3)}
    values=[(sum(x*tab[i,l,u]*tab[j,m,vv] for (u,vv),x in H.items()),i,j,l,m)
            for i,j,l,m in product(range(5),repeat=4)]
    check(min(values)==(F(274961,531238400000),2,2,3,3),"Bernstein")
    check((p0/(r2+lam)).l>F("0.0030201"),"old target")
    check((((3-2*r2)**2)/(2*r2)).r<F("0.01041"),"old ceiling")
    print('Old draft: 625 Bernstein coefficients. Minimum and indices:',min(values))
    print('Old draft: excess',p0/(r2+lam))

def certify(name,p,C,D,R_sq,c,goal):
    # Lower bound on L = p + delta. For delta <= goal-p, both
    # expressions below attain their minimum at the right endpoint.
    p,C,D,R_sq,c=map(box,(p,C,D,R_sq,c))
    d=box(goal)-p
    check(d.l>0 and c.l>0 and (2*D-c).l>0, name+' domain')
    slope=c/24-32*d/(45*pi)
    gap=c/24*(C-c*p-(c+(2*D-c)*kap)*d-2*d**2/pi)-2*R_sq*d-32*d**3/(45*pi)
    check(gap.l>0 and slope.l>0,name+' failed')
    print(name,'p',p,'target',goal,'margin',gap,'slope',slope)

def main():
    audit_old()
    # Constants in the dimensionless universal sufficient condition
    # after dividing by c^2 p/24, with delta <= c^2 p/(53 R^2).
    cost=I(48)/53+(1+3*kap)/53+I(2)/53**2+I(24*32)*pi/(45*53**3)
    check(cost.r<1 and 32*24<45*53,"universal constants")
    print('Universal cost upper enclosure', cost)
    certify('square',2,2,r2,F(1,2),F(1,2),F('2.01948'))
    certify('disk',pi,2*pi,2,1,1,F('3.2012'))
    certify('triangle',F(3,2),3*r3/4,1,I(1)/3,r3/4,F('1.51653'))
    for b,target in [(F(1,2),'2.44206'),(F(3,4),'2.80158'),(F(9,10),'3.03763')]:
        p=ellipse(b)
        certify('ellipse b='+str(b),p,2*pi*b,2,1,pi*b/p,F(target))
    T=F('2.3001')
    for r,m in [('0.05','2.24726'),('0.10','2.19443'),('0.15','2.14160'),('0.18','2.10990')]:
        L=T-(4*r2-2*T)*F(r)
        check(L.l>F(m),'collar')
        print('Conditional square collar',r,L)


# Additional square certificate for four disjoint near-side subfamilies.
def side_packets():
    for hs,ds in [('0.01','0.12'),('0.02','0.11'),('0.03','0.10')]:
        h,d=F(hs),F(ds)
        m=F(1,4)+(d+h)/2
        s=F(1,12)+(d+h)/4
        b=1+2*s+2*m*m
        # rational outward square root
        scale=10**18
        z=isqrt(b*scale**2//1)
        den=I(F(z,scale),F(z+1,scale))
        opp=((1-2*h)*(1-h*h)-h)**2/den
        adj=r2*(F(1,4)-m*m-(2*h+h*h))
        cap=8*d*(1+F(8,45)*(d+2*h)**2)
        gap=opp+adj-cap
        check(gap.l>0 and (1-2*h)*(1-h*h)>h,'side packets')
        print('Side packets: h',h,'target',2+d,'opposite',opp,'adjacent',adj,
              'upper',I(cap),'margin',gap)
if __name__=='__main__':
    main()
    side_packets()
    print('PASS: arithmetic only. No external certificate was run.')
