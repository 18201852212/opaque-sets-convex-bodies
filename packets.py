"""Rigorous spatial/directional packet check for one rational test family.
The envelope covers the full Cartesian product of every two subsegments.
No random sampling. Uses verify.py. Python 3.10+.
"""
from fractions import Fraction as F
from math import isqrt
from verify import I, check
def sqrtbox(x):
    q=10**14
    a=isqrt(x.l*q*q//1)
    b=isqrt(x.r*q*q//1)
    return I(F(a,q),F(b+1,q))
def mag(x):return I(max(0,x.l,-x.r),max(abs(x.l),abs(x.r)))
def cap(x):return I(min(1,x.l),min(1,x.r))
def det(x,y):return x[0]*y[1]-x[1]*y[0]
def norm2(z):return z[0]**2+z[1]**2
def pair(X,Y):
    # Integrand times the lengths of both subsegments. Displacement vectors
    # absorb each length; in this test they all have rational lengths.
    x,u,s,fx=X
    y,v,t,fy=Y
    d=(y[0]-x[0],y[1]-x[1])
    r=sqrtbox(norm2(d))
    a=mag(det(u,d))
    b=mag(det(v,d))
    if a.r*b.r==0:return I(0)
    k=I(0,s*t*r.r) if r.l==0 else a*b/r
    return I(k.l,min(k.r,s*t*r.r))*fx*fy
def packets(N):
    # Three corners joined by a boundary L. NE connects to the centre
    # by a two-step axis-parallel path. These four segments block Q.
    P=F(1,2)
    segs=[((-P,-P),(P,-P)),((-P,-P),(-P,P)),((P,P),(P,0)),((P,0),(0,0))]
    for (x,y),(a,b) in segs:
        u=((a-x)/N,(b-y)/N)
        s=abs(u[0])+abs(u[1])
        for i in range(N):
            z=(x+u[0]*I(i,i+1),y+u[1]*I(i,i+1))
            yield z,u,s,cap(1/(I(F(1,2))+norm2(z)))
def run(N):
    pts=list(packets(N))
    # Diagonal packet pairs lie on a single straight segment.
    terms=[pair(x,y) for j,x in enumerate(pts) for y in pts[:j]]
    # Round OUT to a common denominator to avoid huge fractions.
    q=10**12
    a=sum(t.l*q//1 for t in terms)
    b=-sum((-t.r*q)//1 for t in terms)
    # det B is 1/8 the ordered double integral, hence 1/4 unordered.
    return I(F(a,4*q),F(b,4*q))
if __name__=='__main__':
    out=[]
    for n in [4,8,16,32]:
        r=run(n)
        print(n,'parts/segment;',8*n*n-2*n,'unordered distinct boxes;',r)
        if out:check(out[-1].l<=r.l<=r.r<=out[-1].r,'non-nested output')
        check(0<r.l<=r.r<1,'integral bound')
        out.append(r)
