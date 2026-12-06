"""Certify principal ideals for a targeted star and for separately anchored primes."""
from flint import fmpz,fmpz_mod_poly_ctx
from math import gcd, prod
from pathlib import Path
import sys,gzip,json
import sympy as s
from sympy.matrices.normalforms import hermite_normal_form as hnf
def main():
    field, lab, inp,out=map(Path,sys.argv[1:]);z=json.loads((field/'inputs.json').read_text());a,b,c,d,D=[int(z[k]) for k in 'abcdD']
    tiny=json.loads((field/'arithmetic.json').read_text())['unramified']['local_records']
    S=set()
    with gzip.open(lab,'rt') as f:
        for l in f:S.add(tuple(map(int,l.split(':'))))
    oldnorms={p for p,t in S}
    ID=s.eye(3);Bm=s.Matrix([[0,0,-a*d],[1,-b,-c],[0,a,0]]);Gm=s.Matrix([[0,-a*d,-b*d],[0,-c,-d],[1,0,-c]])
    def M(z):return z[0]*ID+z[1]*Bm+z[2]*Gm
    def times(I,P):return hnf(s.Matrix.hstack(*[M(I[:,i])*P for i in range(3)]))
    def prime(p,t):
        u=a*t%p;v=(a*t+b)*t%p
        assert (u*u-a*v+b*u)%p==(u*v+a*d+c*u)%p==(v*v+b*d+d*u+c*v)%p==0
        return s.Matrix([[p,-u%p,-v%p],[0,1,0],[0,0,1]])
    def vals(P,z):
        v=0;I=P
        while all(t.q==1 for t in I.inv()*z):
            v+=1;I=times(I,P)
        return v
    def prove(fam,x,v,L,frac):
        hub=1748933
        if fam=='T':z=s.Matrix([x,1,1])
        else:z=s.Matrix([a*x,-v,0]);assert gcd(x,v)==1
        alpha=M(z);norm=abs(int(alpha.det()));fac={}
        if frac:
            fac=dict(frac)
        else:
            known=norm//L
            assert norm%L==0
            fac={int(p):int(e) for p,e in fmpz(known).factor()};fac[L]=fac.get(L,0)+1
        assert prod(p**e for p,e in fac.items())==norm and all(fmpz(p).is_prime() for p in fac)
        new=[];powers=[];H=ID
        for p,e in sorted(fac.items()):
            if (a*D)%p==0:
                assert str(p) in tiny
                for i,w in enumerate(tiny[str(p)]['factors']):
                    P=s.Matrix(w['basis']);k=vals(P,z)
                    # every degree-one exceptional prime supported, and its possible degree-two partner is in H by (p)
                    if k:powers.append([p,'basis'+str(i),k])
                    for _ in range(k):H=times(H,P)
                continue
            if fam=='T':
                ring=fmpz_mod_poly_ctx(p)
                g=ring([d,c,b,a]).gcd(ring([x,a+b,a]))
                fr=g.factor()[1]
                if any(q.degree()!=1 for q,m in fr):return None
                roots=[-int(q[0])*pow(int(q[1]),-1,p)%p for q,m in fr]
            else:
                assert v%p;roots=[(x*pow(v,-1,p))%p]
            for t in roots:
                assert ((a*t+b)*t*t+c*t+d)%p==0
                P=prime(p,t);k=vals(P,z) if fam=='T' else e
                assert k>0
                powers.append([p,t,k])
                if (p,t) not in S:
                    if p<=314206 or p in oldnorms:return None
                    new.append([p,t,k])
                for _ in range(k):H=times(H,P)
        # Exact HNF equality verifies all components, including denominators cleared by a.
        assert H==hnf(alpha)
        if fam=='A':
            if [(p,k) for p,t,k in new]!=[(L,1)]:return None
        else:
            if sorted([(p,k) for p,t,k in new])!=sorted([(hub,1),(L,1)]):return None
            assert [hub,216793,1] in new
        return dict(family=fam,x=x,v=v,leaf=L,element=list(map(int,z)),norm=norm,integer_factors=sorted(fac.items()),labelled_ideal=powers,new=new)
    source=json.loads(inp.read_text())
    records=[];seen=set()
    for row in source:
        fam,x,v,L=row[:4]
        if L in seen:continue
        rec=prove(fam,x,v,L,row[4] if len(row)>4 else None)
        if rec:records.append(rec);seen.add(L)
    assert records
    out.write_text(json.dumps(records,separators=(',',':'))+'\n')
    print('accepted',len(records),{f:sum(r['family']==f for r in records) for f in ['A','B','T']},'rows; all ideal HNFs equal')
if __name__=='__main__':main()
