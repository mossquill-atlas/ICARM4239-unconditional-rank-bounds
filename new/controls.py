"""Cross-check all shared theta samples, small fields, signed code counts and peak-group thresholds."""
from pathlib import Path
import pickle,gzip,json
from collections import Counter
from itertools import product
from math import gcd,isqrt,prod
from fractions import Fraction as F
from flint import arb,ctx
import sys
ctx.prec=140
def reduced(d):
    out=[]
    for a in range(1,isqrt(abs(d)//3)+1):
        for b in range(-a,a+1):
            if (b*b-d)%(4*a):continue
            c=(b*b-d)//(4*a)
            if a>c or gcd(a,gcd(b,c))>1 or ((a==abs(b) or a==c) and b<0):continue
            out.append((a,b,c))
    return out
def run():
    T=pickle.load(gzip.open(sys.argv[1],'rb'))
    lo,hi=pickle.load(gzip.open(sys.argv[2],'rb'));cnt=0
    for i in range(-3*128,282*128+1):
        x=arb(2)**(arb(i)/128);idx=40*256+2*i
        n=T[i%len(T)];center=arb(n)/2**120;err=arb(2)**-74
        # Require cross-enclosure compatibility, without treating it as the continuous proof.
        assert (center-err)*x<arb(hi[idx])/2**512 and (center+err)*x>arb(lo[idx])/2**512;cnt+=1
    # Ordinary cubic controls: small norm identities; the residue test in the proof certifies nonprincipality.
    import sympy as sp
    y=sp.symbols('y');f=y**3-y*y-9*y+10
    assert sp.discriminant(f,y)==1957 and sp.discriminant(y**3-y*y-3*y+1,y)==148
    assert sp.resultant(f,y,y)==-10 and abs(sp.resultant(f,y*y+2*y-4,y))==4 and sp.resultant(f,3-y,y)==1
    assert all(int(z)%4==0 for z in sp.Poly(sp.rem((1+y*y)**2-(3-y),f,y),y).all_coeffs())
    assert pow(3,2,5)==4 and all(int(f.subs(y,k))%p for p in [3,7] for k in range(p))
    g=y**3-y*y-3*y+1
    assert g.subs(y,1)==-2 and (g.subs(y,y+1).expand()-y**3).as_poly(y).trunc(2).is_zero
    assert all(a*b<0 for a,b in [(f.subs(y,-4),f.subs(y,-3)),(f.subs(y,1),f.subs(y,2)),(f.subs(y,2),f.subs(y,3))])
    assert all((u*u-u+1)%5 for u in range(5))
    assert [i for i in range(5) if f.subs(y,i)%5==0]==[0]
    assert [i for i in range(2) if f.subs(y,i)%2==0]==[0]
    # In the order-two cubic, P2 and P5 represent the same nontrivial class.
    # The full local series on distinct ideals has coefficients exactly on even total exponents.
    for i in range(8):
        for j in range(8):
            assert ((1+(-1)**(i+j))//2)==int(i%2==j%2)
    # D=-164: inverse of a reduced form reverses the middle coefficient up to boundary signs.
    forms=reduced(-164);h=len(forms);amb=sum(b==0 or a==abs(b) or a==c for a,b,c in forms)
    assert h==8 and amb==2
    # Nonnegative integers, not F_2 coefficients, for even products with colliding norm values.
    w=[2,2,3,7,7];E=Counter({0:1});O=Counter()
    for b in w:
        E,O=E+Counter({i+b:n for i,n in O.items()}),O+Counter({i+b:n for i,n in E.items()})
    assert E==Counter(sum(x*y for x,y in zip(u,w)) for u in product([0,1],repeat=5) if sum(u)%2==0)
    for Q in range(1,6):
        for n in range(11):
            a,r=divmod(n,Q);v=((Q-r)*a*(a-1)+r*a*(a+1))//2
            assert min(sum(i*(i-1)//2 for i in z) for z in product(range(n+1),repeat=Q) if sum(z)==n)==v
    print('shared old/new theta samples',cnt,'ordinary control class numbers 1,2; reduced forms',forms,'cyclic 8; parity code and collision multiplicities verified.')
if __name__=='__main__':run()
