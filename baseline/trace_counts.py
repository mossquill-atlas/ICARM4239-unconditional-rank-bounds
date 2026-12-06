"""Exact trace-one/two counts in all 32-by-32 residue classes of the codifferent."""
from collections import Counter
from fractions import Fraction as F
from itertools import product
from math import lcm
from pathlib import Path
import json
import sys
import sympy as sp
from from_public import a,b,c,d,D

base=Path(__file__).resolve().parent/'field'
data=json.loads((base/'arithmetic.json').read_text())

def ceil(x):
    return -(-x.numerator//x.denominator)

def orientation(p,q,t):
    return (q[0]-p[0])*(t[1]-p[1])-(q[1]-p[1])*(t[0]-p[0])

def enclosure(m):
    boxes=[]; mid=[]; den=1<<320; rootscale=1<<900
    for lo,hi in data['roots']:
        lo*=rootscale;hi*=rootscale
        def sign(x):
            return ((a*x+b*rootscale)*x+c*rootscale**2)*x+d*rootscale**3
        positive=sign(lo)>0
        assert (sign(hi)>0)!=positive
        while hi-lo>1:
            h=(hi+lo)//2
            if (sign(h)>0)==positive:lo=h
            else:hi=h
        endpoints=[F(lo,rootscale),F(hi,rootscale)]
        xs=[m*a*r for r in endpoints]
        assert (2*a*endpoints[0]+b)*(2*a*endpoints[1]+b)>0
        ys=[m*r*(a*r+b) for r in endpoints]
        xmin,xmax=min(xs),max(xs);ymin,ymax=min(ys),max(ys)
        x0=int((xmin*den).__floor__());x1=ceil(xmax*den)
        y0=int((ymin*den).__floor__());y1=ceil(ymax*den)
        boxes.append(list(product((F(x0,den),F(x1,den)),(F(y0,den),F(y1,den)))))
        mid.append((F(x0+x1,2*den),F(y0+y1,2*den)))
    center=[sum(p[k] for p in mid)/3 for k in range(2)]
    def dilate(t):
        return [tuple(center[k]+(1+t)*(p[k]-center[k]) for k in range(2)) for p in mid]
    inner,outer=dilate(-F(1,1<<400)),dilate(F(1,1<<400))
    assert orientation(*mid)>0
    for i in range(3):
        j=(i+1)%3
        assert all(orientation(outer[i],outer[j],corner)>0 for box in boxes for corner in box)
        assert all(orientation(p,q,z)>0 for p in boxes[i] for q in boxes[j] for z in inner)
    return inner,outer

def floor_sum(n,m,a,b):
    answer=0
    while True:
        qa,a=divmod(a,m);qb,b=divmod(b,m)
        answer+=qa*n*(n-1)//2+qb*n
        high=a*n+b
        if high<m:return answer
        n,b=divmod(high,m)
        m,a=a,m

def edge(p,q):
    slope=(q[1]-p[1])/(q[0]-p[0])
    off=p[1]-slope*p[0]
    den=lcm(slope.denominator,off.denominator)
    return (int(slope*den),int(off*den),den)

def lattice_counts(tri):
    # The graph of gamma against beta is convex; edge 0--2 is the upper side.
    z0,z1,z2=tri
    assert z0[0]<z1[0]<z2[0] and orientation(z0,z1,z2)>0
    top=edge(z0,z2)
    counts={}
    for rx in range(32):
        i0=ceil((z0[0]-rx)/32);i1=ceil((z1[0]-rx)/32);i2=(z2[0]-rx)//32+1
        for ry in range(32):
            def side(E,sgn,lo,hi):
                A,B,M=E
                return floor_sum(hi-lo,32*M,sgn*32*A,sgn*(A*(32*lo+rx)+B-ry*M))
            count=i2-i0+side(top,1,i0,i2)+side(edge(z0,z1),-1,i0,i1)+side(edge(z1,z2),-1,i1,i2)
            counts[(rx,ry)]=count
    return counts

def norm_polynomial():
    x=sp.symbols('m x y')
    u,v,w=sp.Matrix(data['trace_dual_times_D'])*sp.Matrix(x)
    mat=sp.Matrix([[u,-a*d*w,-a*d*v-b*d*w],
                   [v,u-b*v-c*w,-c*v-d*w],[w,a*v,u-c*w]])
    form=sp.Poly(mat.det(),*x)
    assert all(int(z)%D**2==0 for z in form.coeffs())
    return [(power,(int(z)//D**2)%32) for power,z in form.terms()]

def main():
    # Direct check of the floor-sum convention for negative slopes and intercepts.
    for n,m,a,b in product(range(1,6),range(1,5),range(-5,6),range(-3,4)):
        assert floor_sum(n,m,a,b)==sum((a*k+b)//m for k in range(n))
    tri=[(F(-14,3),F(-8,3)),(F(1,2),F(-9,2)),(F(28,3),F(31,3))]
    test=lattice_counts(tri)
    brute=Counter((x%32,y%32) for x in range(-10,15) for y in range(-10,15)
                  if all(orientation(tri[i],tri[(i+1)%3],(x,y))>=0 for i in range(3)))
    assert all(test[key]==brute[key] for key in test)
    poly=norm_polynomial()
    summary={}
    for m in [1,2]:
        inner,outer=enclosure(m)
        counts=lattice_counts(inner)
        assert counts==lattice_counts(outer)
        n1=n3=0
        for (x,y),count in counts.items():
            norm=sum(z*m**p[0]*x**p[1]*y**p[2] for p,z in poly)%32
            n1+=count*norm;n3+=count*norm**3
        summary[m]=[sum(counts.values()),n1%32,n3%32]
    c1,u1,v1=summary[1];c2,u2,v2=summary[2]
    rational=(14*(c1+u1)+3*(c2+v2+512*c1+v1+24*(c1+v1)))%32
    print('trace counts and sums of norm and cubed norm modulo 32',summary)
    print('rational-divisor and complementary-divisor contribution modulo 32',rational)
    return summary,rational
if __name__=='__main__':main()
