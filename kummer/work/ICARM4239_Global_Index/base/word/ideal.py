"""Exact arithmetic on column lattices in the binary cubic basis."""
from itertools import combinations, product
from functools import reduce
from math import gcd, isqrt, lcm
import sympy as S
from sympy.matrices.normalforms import hermite_normal_form

O = S.eye(3)

def lattice(*matrices):
    data = S.Matrix.hstack(*matrices)
    scale = lcm(*(int(S.denom(t)) for t in data))
    return hermite_normal_form((scale*data).applyfunc(int))/scale

def intersection(*matrices):
    return lattice(*(A.inv().T for A in matrices)).inv().T

def integral(A):
    return all(S.denom(t)==1 for t in A)

def contained(A,B):
    return integral(B.inv()*A)

def smith_entries(A):
    A=lattice(A)
    first=reduce(gcd,map(int,A),0)
    pairs=list(combinations(range(3),2))
    second=reduce(gcd,(int(A.extract(i,j).det()) for i in pairs for j in pairs),0)
    return first,second//first,int(abs(A.det()))//second

class Cubic:
    def __init__(self,a,b,c,d):
        self.co=tuple(map(int,(a,b,c,d)))
        self.beta=S.Matrix([[0,0,-a*d],[1,-b,-c],[0,a,0]])
        self.gamma=S.Matrix([[0,-a*d,-b*d],[0,-c,-d],[1,0,-c]])
        self.basis=(O,self.beta,self.gamma)
        self.T=S.Matrix(3,3,lambda i,j:(self.basis[i]*self.basis[j]).trace())
        self.D=int(self.T.det())
        self.different=lattice(intersection(*(self.mult(z).inv() for z in self.T.inv().columnspace())))
    def mult(self,z):
        return sum((t*B for t,B in zip(z,self.basis)),S.zeros(3))
    def times(self,A,B):
        return lattice(*(self.mult(A[:,j])*B for j in range(3)))
    def power(self,A,n):
        R=O
        while n:
            if n%2:R=self.times(R,A)
            n//=2
            if n:A=self.times(A,A)
        return R
    def inverse(self,A):
        return self.times(self.different,self.T.inv()*A.inv().T)
    def trace_lattice(self,A):
        return lattice(*(self.mult(A[:,j]).T for j in range(3)))
    def gram(self,m,k,l):
        a,b,c,d=self.co
        return S.Matrix([[m,k,l],[k,a*l-b*k,-a*d*m-c*k],[l,-a*d*m-c*k,-b*d*m-d*k-c*l]])
    def prime(self,p,u,v):
        return S.Matrix([[p,-u%p,-v%p],[0,1,0],[0,0,1]])
    def square_root(self,H,bad):
        """bad maps each ramified rational prime to ALL prime ideals above it."""
        assert integral(H)
        sw=list(smith_entries(H))
        B=O
        for p,primes in bad.items():
            if sw[-1]%p:continue
            for P in primes:
                test=P
                v=0
                while contained(H,test):
                    v+=1
                    test=self.times(test,P)
                if v%2:return None
                if v:B=self.times(B,self.power(P,v//2))
            for i in range(3):
                while sw[i]%p==0:sw[i]//=p
        half=list(map(isqrt,sw))
        if any(s*s!=n for s,n in zip(half,sw)):return None
        good=intersection(*(lattice(s*O,H/s) for s in set(half)))
        I=self.times(B,good)
        assert self.times(I,I)==lattice(H)
        return I
    def all_bad_small(self):
        a,b,c,d=self.co
        assert a==1
        t=S.Symbol('t')
        out={}
        for p in S.factorint(self.D):
            if p>4096:raise ValueError('small control fields only')
            factors=S.factor_list(S.Poly(t**3+b*t*t+c*t+d,t,modulus=p))[1]
            ideals=[]
            verify=O
            for g,e in factors:
                A=S.zeros(3)
                for h in g.all_coeffs():A=A*self.beta+int(h)*O
                P=lattice(p*O,A)
                ideals.append(P)
                verify=self.times(verify,self.power(P,e))
            assert verify==p*O
            out[int(p)]=ideals
        return out

def lower_basis(A):
    R=O[::-1,:]
    return R*lattice(R*A)*R

def local_bit(z,p,root,co):
    """Degree-one Hensel embedding. Handles zero residue and rational denominators."""
    a,b,c,d=co
    n=lcm(*(int(S.denom(x)) for x in z))
    u,v,w=map(int,n*z)
    while n%p==0:n//=p
    level=p
    r=root
    der=(3*a*r*r+2*b*r+c)%p
    assert der and (((a*r+b)*r+c)*r+d)%p==0
    while True:
        value=(u+v*a*r+w*(a*r+b)*r)%level
        if value:
            while value%p==0:value//=p
            unit=value*pow(n,-1,p)%p
            return int(pow(unit,(p-1)//2,p)!=1)
        fr=((a*r+b)*r+c)*r+d
        r+=level*(-(fr//level)*pow(der,-1,p)%p)
        level*=p
