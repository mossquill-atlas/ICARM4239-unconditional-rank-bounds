"""Exact arithmetic in the fixed binary cubic basis and integer interval bounds."""
from pathlib import Path
from math import gcd,isqrt,prod
from itertools import permutations
import json
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form
r=Path(__file__).resolve().parent
old=r/'work/ICARM4239_Global_Index'
def load(p):return json.loads(Path(p).read_text())
def dump(f,v):(r/'certs'/f).write_text(json.dumps(v,indent=2)+'\n')
data=load(old/'base/inputs.json')
a,b,c,d,D=[int(data[k]) for k in ('a','b','c','d','D')]
one=sp.eye(3);bm=sp.Matrix([[0,0,-a*d],[1,-b,-c],[0,a,0]]);gm=sp.Matrix([[0,-a*d,-b*d],[0,-c,-d],[1,0,-c]])
def mul(z):return z[0]*one+z[1]*bm+z[2]*gm
def prime(p,u,v):return sp.Matrix([[p,-u%p,-v%p],[0,1,0],[0,0,1]])
def residue(p,rt,n):
    u,v=(a*rt,(a*rt+b)*rt) if rt!=p else (-b,-c)
    return (n[0]+n[1]*u+n[2]*v)%p
def quotient(z,I):
    I=sp.Matrix(I);A=mul(z)
    assert I.det()>0 and I==hermite_normal_form(I)
    for m in [bm,gm]:assert all(v.q==1 for v in I.inv()*m*I)
    assert I.det()**2==A.det()
    out=[]
    for j in range(3):
        for k in range(j,3):
            v=A.inv()*mul(I[:,j])*I[:,k]
            assert all(x.q==1 for x in v)
            out.append(list(map(int,v)))
    return out
def bound():
    from sympy import integer_nthroot
    ar=load(old/'base/arithmetic.json');T=int(integer_nthroot(8*D,3)[0]);W=isqrt(8*D//27);BM=isqrt(4*D//81)
    assert T**3<=8*D<(T+1)**3 and 27*W**2<=8*D<27*(W+1)**2 and 81*BM**2<=4*D<81*(BM+1)**2
    # Each dual-basis image is bounded on all three rational isolating intervals.
    dual=sp.Matrix(ar['trace_dual_times_D'])
    tr=sp.Matrix(3,3,lambda i,j:([one,bm,gm][i]*[one,bm,gm][j]).trace())
    assert dual*tr==D*one and tr.det()==D
    upper=[]
    for q in range(3):
        vals=[]
        u,v,w=map(int,dual[:,q])
        for l,h in ar['roots']:
            def poly(x):return u+v*a*x+w*(a*x+b)*x
            # Endpoints plus a rigorous derivative Lipschitz allowance on each unit interval.
            vals.append(abs(poly(l))+(h-l)*(abs(v*a+w*b)+2*abs(w*a)*max(abs(l),abs(h))))
        upper.append((T*max(vals))//D)
    C=max(map(abs,[a,b,c,d,a*d,b*d,1]));Z=max(upper)
    M=3*C*Z; rhs=9*C*W**2; Q=6*M*M*rhs; closure=18*C*W**3
    return dict(trace=T,ideal_norm=W,witness_prime=BM,z_abs=upper,z_bits=[t.bit_length() for t in upper],
                HNF_bits=W.bit_length(),Q_bound=Q,Q_bits=Q.bit_length(),closure_bound=closure,
                closure_bits=closure.bit_length(),C=C,order_mult_entry_bound=M,field_rhs_bound=rhs,
                check_intermediate_bound=max(9*C*Z*Q,3*W*closure,6*M**3,12*W**3,3*M*M*6,4*T*T),
                prime_bits=BM.bit_length())
