"""Ideal character words by determinants of additive quotients, without factoring the input ideal norm."""
from itertools import product
from math import gcd
import sympy as S
from sympy.polys.matrices import DomainMatrix
from sympy.polys.matrices.normalforms import smith_normal_decomp
from ideal import O, contained

def coprime_part(n,c):
    while (g:=gcd(n,c))!=1:n//=g
    return n

def modq(t,n):
    return int(S.numer(t))*pow(int(S.denom(t)),-1,n)%n

def jacobi(a,n):
    assert n>0 and n%2
    s=1;a%=n
    while a:
        while a%2==0:
            a//=2
            if n%8 in (3,5):s=-s
        if a%4==n%4==3:s=-s
        a,n=n%a,a
    assert n==1
    return s

def local_generators():
    yield from ((1,t,t*t) for t in range(7))
    yield from (v for v in product(range(5),repeat=3) if any(v))

class Characters:
    def __init__(self,K,extensions,primes2):
        self.K=K
        self.characters=[]
        self.primes2=primes2
        for row in extensions:
            w=S.Matrix(row['w'])
            A=S.Matrix(row['I'])
            h=S.Matrix(row['h'])
            dy=(K.mult(h).inv()**2*w-O[:,0])/4
            assert all(S.denom(s)%2 for s in dy)
            bits=[]
            for P in primes2:
                assert P.det()==2
                u,v=int(-P[0,1])%2,int(-P[0,2])%2
                bits.append(modq(dy[0]+u*dy[1]+v*dy[2],2))
            self.characters.append((w,A,bits))
    def bits(self,J):
        K=self.K
        domain=DomainMatrix.from_Matrix(J).convert_to(S.ZZ)
        diag,left,right=smith_normal_decomp(domain)
        L=left.to_Matrix()
        Linv=L.inv();idx=diag.to_Matrix()
        assert L*J*right.to_Matrix()==idx
        ds=[abs(int(idx[i,i])) for i in range(3)]
        gaps=[coprime_part(x//y,2) for x,y in zip(ds,[1]+ds)]
        exp2=[]
        for P in self.primes2:
            t=P;v=0
            while contained(J,t):
                v+=1;t=K.times(t,P)
            exp2.append(v)
        word=0
        for j,(w,A,bits) in enumerate(self.characters):
            bit=sum(x*y for x,y in zip(bits,exp2))%2
            remaining=coprime_part(ds[-1],2)
            for vec in local_generators():
                if remaining==1:break
                h=A*S.Matrix(vec)
                M=K.mult(h)
                multiplier=abs(int(M.det()))//int(A.det())
                good=coprime_part(remaining,multiplier) if multiplier else 1
                if good==1:continue
                unit=M.inv()**2*w
                B=L*K.mult(unit)*Linv
                for i,g in enumerate(gaps):
                    n=g//coprime_part(g,good)
                    if n>1:
                        minor=B[i:,i:].det()
                        bit^=int(jacobi(modq(minor,n),n)==-1)
                remaining//=good
            assert remaining==1
            word|=bit<<j
        return word
