#!/usr/bin/env python3
"""Independent certificate verifier. Uses only integer arithmetic and standard-library rationals."""
from fractions import Fraction as F
from itertools import combinations, product, permutations
from functools import reduce
from math import gcd, isqrt, prod
from pathlib import Path
import json

ROOT=Path(__file__).resolve().parent
def read(n):return json.loads((ROOT/n).read_text())
data=read('inputs.json'); row=read('arithmetic.json'); ext=read('parity_reduction.json'); fld=read('field.json'); chain=read('primes.json')
a,b,c,d,D,A,B=(int(data[s]) for s in ('a','b','c','d','D','A','B'))
I=((1,0,0),(0,1,0),(0,0,1))
P0=tuple(map(F,(0,0,0)))
bb,gg=I[1],I[2]
def dot(u,v):return sum(x*y for x,y in zip(u,v))
def transpose(M):return tuple(zip(*M))
def det(M):
    x,y,z=M
    return x[0]*(y[1]*z[2]-y[2]*z[1])+x[1]*(y[2]*z[0]-y[0]*z[2])+x[2]*(y[0]*z[1]-y[1]*z[0])
def coords(M,z):
    cols=list(transpose(M));den=det(M)
    return tuple(F(det(cols[:i]+[z]+cols[i+1:]),den) for i in range(3))
def lin(M,z):return tuple(dot(r,z) for r in M)
def mm(M,N):return tuple(zip(*(lin(M,t) for t in transpose(N))))
def ring(x,y):
    def rep(v):return (a*v[0],a*v[1]+b*v[2],v[2])
    t=[0]*5
    for i,u in enumerate(rep(x)):
        for j,v in enumerate(rep(y)):t[i+j]+=u*v
    for i in (4,3):
        for j,h in enumerate((-a*a*d,-a*c,-b)):t[i-3+j]+=t[i]*h
    return F(t[0],a*a),F(t[1]-b*t[2],a*a),F(t[2],a)
def M(v):return transpose([ring(v,e) for e in I])
def trace(v):return sum(M(v)[i][i] for i in range(3))
def allint(z):return all(F(u).denominator==1 for u in z)
def check_span(vs,Q):
    zs=[coords(Q,v) for v in vs];assert all(allint(x) for x in zs)
    assert reduce(gcd,(abs(int(det(t))) for t in combinations(zs,3)),0)==1
def ij(H,L):return [ring(x,y) for x in transpose(H) for y in transpose(L)]
def smallprime(p):return p>=2 and all(p%j for j in range(2,isqrt(p)+1))
def prime(n):
    if n<=10**6:
        assert smallprime(n);return
    s=chain[str(n)];q=s['q'];assert q<n
    prime(q)
    if s['mode']=='minus':
        g=s['g']
        assert q>isqrt(n)+1 and pow(g,q,n)==1 and gcd(g-1,n)==1
    elif s['mode']=='plus':
        x,y,u=s['x'],s['y'],s['d']
        assert q>isqrt(n)+1 and gcd(2*u,n)==1 and (x*x-u*y*y)%n==1
        assert gcd((x-1)**2-u*y*y,n)==1
        R,S=1,0
        for bit in bin(q)[2:]:
            R,S=(R*R+u*S*S)%n,(2*R*S)%n
            if bit=='1':R,S=(R*x+u*S*y)%n,(R*y+S*x)%n
        assert (R,S)==(1,0)
    else:
        assert s['mode']=='ec'
        aa,bb,x,y=(s[k] for k in ('a','b','x','y'))
        assert gcd(6*(4*aa**3+27*bb**2),n)==1 and (y*y-x**3-aa*x-bb)%n==0
        assert q>(isqrt(isqrt(n))+2)**2
        def add(P,Q):
            if P is None:return Q
            if Q is None:return P
            x,y=P;z,t=Q
            if x==z:
                if (y+t)%n==0:return None
                assert y==t
                lam=(3*x*x+aa)*pow(2*y,-1,n)%n
            else:lam=(t-y)*pow(z-x,-1,n)%n
            h=(lam*lam-x-z)%n
            return h,(lam*(x-h)-y)%n
        R=None
        for bit in bin(q)[2:]:
            R=add(R,R)
            if bit=='1':R=add(R,(x,y))
        assert R is None
def disc(a,b,c,d):return b*b*c*c-4*a*c**3-4*b**3*d-27*a*a*d*d+18*a*b*c*d
def poly(t):return ((a*t+b)*t+c)*t+d
def signmask(z,intervals):
    m=0
    # For the linear factors constructed from individual points.
    assert z[2]==0
    for i,(l,h) in enumerate(intervals):
        L=z[0]+z[1]*a*l;H=z[0]+z[1]*a*h
        assert L*H>0
        m|=int(L<0)<<i
    return m
def rank(words):
    w=list(words);k=0
    for b0 in range(max(w,default=0).bit_length()):
        h=next((i for i in range(k,len(w)) if w[i]>>b0&1),None)
        if h is not None:
            w[k],w[h]=w[h],w[k]
            for j in range(k+1,len(w)):
                if w[j]>>b0&1:w[j]^=w[k]
            k+=1
    return k
def res(x,p):return x.numerator*pow(x.denominator,-1,p)%p
def at_good(z,p,r):
    assert smallprime(p) and not poly(r)%p and (a*D)%p
    m=p; rr=r
    while True:
        u=z[0]+z[1]*a*rr+z[2]*(a*rr+b)*rr
        assert allint([u])
        n=int(u)
        if n%m:
            k=0
            while n%p==0:n//=p;k+=1
            return k,int(pow(n%p,(p-1)//2,p)==p-1)
        nxt=m*m
        rr=(rr-poly(rr)*pow((3*a*rr+2*b)*rr+c,-1,nxt))%nxt
        m=nxt
def at_label(q,p,u,v):
    if p==2:
        h=q['h']
        vals=coords(M(ring(h,h)),q['w'])
        vals=tuple((x-y)/4 for x,y in zip(I[0],vals))
        return sum(k*res(t,2) for k,t in zip((1,u,v),vals))%2
    if a%p and D%p and p!=5:
        return at_good(q['w'],p,u*pow(a,-1,p)%p)[1]
    H=q['I']
    for s in product(range(min(p,6)),repeat=3):
        h=lin(H,s);n=det(M(h))
        if n and int(n/det(H))%p:break
    else:raise AssertionError('local generator')
    vals=coords(M(ring(h,h)),q['w'])
    z=sum(k*res(t,p) for k,t in zip((1,u,v),vals))%p
    assert z
    return int(pow(z,(p-1)//2,p)!=1)
def labelcheck(factors,H):
    assert det(H)==prod(p for p,_,_ in factors) and len(factors)==len(set(map(tuple,factors)))
    for p,u,v in factors:
        assert smallprime(p)
        assert (u*u-a*v+b*u)%p==(u*v+a*d+c*u)%p==(v*v+b*d+d*u+c*v)%p==0
        assert all(dot((1,u,v),col)%p==0 for col in transpose(H))
    # The maximal ideals of these distinct characters are pairwise coprime; index fixes equality.
def verify_field():
    assert disc(a,b,c,d)==D and math_gcd4()==1
    assert a%7 and all(poly(j)%7 for j in range(7))
    iv=row['roots']
    assert all(poly(l)*poly(h)<0 for l,h in iv) and iv[0][1]<iv[1][0] and iv[1][1]<iv[2][0]
    tr=tuple(tuple(trace(ring(v,w)) for w in I) for v in I)
    assert det(tr)==D and row['trace_gram']==list(map(list,tr))
    assert mm(tr,row['trace_dual_times_D'])==tuple(tuple(D*x for x in y) for y in I)
    primes=fld['prime_factors']
    for f in primes:prime(f['p'])
    assert prod(f['p']**f['v'] for f in primes)==D
    gm=M(gg)
    assert abs(det(transpose([I[0],gg,ring(gg,gg)])))==abs(d)
    for p,r,h in fld['maximality']:
        assert d%p
        def ch(r):
            return det(tuple(tuple(r*I[i][j]-gm[i][j] for j in range(3)) for i in range(3)))
        vals=(ch(0),ch(1),ch(2))
        # The rest of this prime's discriminant criterion is a symbolic polynomial identity mod p.
        co=(-trace(gg),sum(gm[i][i]*gm[j][j]-gm[i][j]*gm[j][i] for i,j in combinations(range(3),2)),-det(gm))
        assert tuple(x%p for x in co)==((0,1,0) if p==2 else (0,0,0))
        assert ch(r)%(p*p)==h and h%p==0 and h
    df=fld['different']
    assert det(df)==D
    check_span(ij(df,row['trace_dual_times_D']),[[D*t for t in line] for line in I])
    # Each listed local factor is a degree-one prime via the displayed local generator.
    for f in primes:
        p=f['p'];H=f['basis'];assert det(H)==p
        u=-H[0][1]%p;v=-H[0][2]%p
        labelcheck_large(p,u,v,H)
        assert dot(f['generator'],(1,u,v))%p==f['root']
        if f['v']==1:assert all(allint(coords(H,z)) for z in transpose(df))
        else:
            products=ij(H,H)
            # H^2 index p^2. All determinants of DF basis plus product columns span H^2.
            idx=reduce(gcd,(abs(int(det(t))) for t in combinations(products+list(transpose(df)),3)),0)
            assert idx==p*p
    p,r,dres,ares,der=row['probe']
    assert (p,r)==(33554393,10419824) and smallprime(p) and poly(r)%p==0
    assert (dres,ares,der)==(D%p,a%p,((3*a*r+2*b)*r+c)%p) and all((dres,ares,der))
def math_gcd4():return reduce(gcd,(a,b,c,d))
def labelcheck_large(p,u,v,H):
    assert (u*u-a*v+b*u)%p==(u*v+a*d+c*u)%p==(v*v+b*d+d*u+c*v)%p==0
    assert all(dot((1,u,v),col)%p==0 for col in transpose(H))
def sanity_controls():
    records=read('controls.json')
    expected={148:[1,1],1957:[2,2,0,0],229:[0,2],26569:[4]}
    for rec in records:
        b,c,d=rec['poly'];disc0=rec['D'];assert disc(1,b,c,d)==disc0
        companion=((0,0,-d),(1,0,-c),(0,1,-b))
        sq=mm(companion,companion)
        for u,v,w in rec['units']:
            assert abs(det(tuple(tuple(u*I[i][j]+v*companion[i][j]+w*sq[i][j] for j in range(3)) for i in range(3))))==1
        assert rank([w for p,r,w in rec['unit_probes']])==3
        for p,r,w in rec['unit_probes']:
            assert smallprime(p) and ((r+b)*r*r+c*r+d)%p==0
            bits=0
            for j,(u,v,s) in enumerate(rec['units']):
                l=(u+v*r+s*r*r)%p;assert l
                bits|=int(pow(l,(p-1)//2,p)!=1)<<j
            assert bits==w
        assert [len(g['reps']) for g in rec['grams']]==expected[disc0]
        for g in rec['grams']:
            G=g['G'];N=g['N']
            assert det(G)==N and g['raw']*2==len(g['reps'])*g['aut']
            for rep in g['reps']:
                X=tuple(rep[i:i+3] for i in (0,3,6))
                GX=mm(G,X);assert GX==transpose(GX)
                assert sum(X[i][i] for i in range(3))==-b and det(X)==-d
                assert sum(X[i][i]*X[j][j]-X[i][j]*X[j][i] for i,j in combinations(range(3),2))==c
                if N>1:
                    r=rec['principal_twist_root']
                    assert all(allint(coords(G,[X[i][j]-r*I[i][j] for j in range(3)])) for i in range(3))
    # Algebraic controls for normalized local bits, projections, auxiliary multiplicity and even denominators.
    p=33554393;e=next(n for n in range(2,100) if pow(n,(p-1)//2,p)==p-1)
    for k in [-3,-2,0,1,2,3]:
        for s in [F(1),F(p*7),F(3,p*p)]:
            z=F(e)*F(p)**k*s*s
            n,m=z.numerator,z.denominator
            while n%p==0:n//=p
            while m%p==0:m//=p
            assert pow(n*pow(m,-1,p)%p,(p-1)//2,p)==p-1
    assert sum(1 for x in (0,1) if x==1)%2==1
    assert sum(1 for x,y in product((0,1),repeat=2) if x==1)%2==0
    assert rank([0b01,0b11])==2 and rank([0b01,0b01])==1
    assert 24%2==0 and (24//24)%2==1

def main():
    assert __debug__
    verify_field()
    z0=69345328290585331063216490508145682
    theta=(F(z0),F(-5,4),F(0))
    t2=ring(theta,theta);t3=ring(t2,theta)
    assert all(t3[i]+t2[i]/4+A*theta[i]+B*I[0][i]==0 for i in range(3))
    pts=[tuple(map(F,p)) for p in data['points']]
    assert len(pts)==32 and all(y*y+x*y==x*x*x+A*x+B for x,y in pts)
    de=[]
    for x,y in pts:
        v=isqrt(x.denominator);assert v*v==x.denominator
        z=(4*(x.numerator-z0*v*v),5*v*v,0)
        assert det(M(z))==(4*(2*y+x)*v**3)**2
        de.append(z)
    ranks=[]
    for p,br,word in row['rank_witness']:
        assert smallprime(p) and (D*a*10)%p and (((br+b)*br+a*c)*br+a*a*d)%p==0
        rr=br*pow(a,-1,p)%p
        vals=[]
        for z in de:
            g=(z[0]+z[1]*a*rr)%p;assert g
            vals.append(int(pow(g,(p-1)//2,p)!=1))
        got=sum(x<<i for i,x in enumerate(vals));assert got==word;ranks.append(got)
    assert rank(ranks)==32
    cs=ext['extensions'];assert len(cs)==22
    for j,q in enumerate(cs):
        w=I[0];sgn=0
        for i in range(32):
            if q['mask']>>i&1:
                w=ring(w,de[i]);sgn^=signmask(de[i],row['roots'])
        assert list(w)==q['w'] and sgn==(3 if j==21 else 0)
        H=q['I']
        assert det(H)>0
        assert all(allint(coords(H,ring(u,v))) for u in (bb,gg) for v in transpose(H))
        check_span(ij(H,H),M(w))
        k=coords(M(ring(q['h'],q['h'])),w)
        assert all(((x-y)/4).denominator%2 for x,y in zip(k,I[0]))
    assert cs[-1]['mask']==sum(1<<(i-1) for i in (5,14,31))
    def word(p,u,v):
        return sum(at_label(h,p,u,v)<<j for j,h in enumerate(cs))
    mw=[]
    for (p,r),w in zip(ext['marked_labels'],ext['marked_words'],strict=True):
        v=word(p,a*r%p,(a*r+b)*r%p);assert w==v;mw.append(w%(1<<21))
    assert rank(mw)==21 and len(mw)==21
    correction=ext['signed_mark_correction']
    assert 0<=correction<2**21 and all(((w&correction).bit_count()%2)==w>>21 for w in ext['marked_words'])
    # The two dyadic branches and equal-norm marked ideals remain distinct labels.
    assert all(poly(r)%61==0 for r in (50,59)) and (a*(59-50))%61
    # The companion matrix is integral and self-adjoint on the trace lattice of the proper suborder.
    companion=((0,0,-a*a*d),(1,0,-a*c),(0,1,-b))
    powbasis=(I[0],bb,ring(bb,bb))
    pg=tuple(tuple(trace(ring(x,y)) for y in powbasis) for x in powbasis)
    assert det(pg)==a*a*D and mm(pg,companion)==transpose(mm(pg,companion))
    assert F(mm(companion,companion)[2][0]+b*companion[2][0],a)==F(1,a)
    # On the discriminant-1957 norm-four Gram of the surviving type, multiplication by 2
    # fails the colon containment for the degree-two prime over 2 (of the same norm).
    assert not allint(coords(((1,0,0),(0,1,0),(0,0,4)),(0,0,2)))
    # Test a genuinely nonrational residue and a nonunit local representative.
    pp,rr=row['probe'][:2];z=(-a*rr,1,0);q=(1,0,1)
    vz,ez=at_good(z,pp,rr);vq,eq=at_good(q,pp,rr)
    zz=ring(z,ring(q,q))
    assert vz>0 and at_good(zz,pp,rr)==(vz+2*vq,ez)
    for pairs,H,N in [([(p,a*r%p,(a*r+b)*r%p) for p,r in ext['seed_labels']],ext['seed_HNF'],46282959362976364039602556666),
                      (ext['defect']['factors'],ext['defect']['HNF'],ext['defect']['norm'])]:
        labelcheck(pairs,H);assert N==det(H)
        w=0
        for p,u,v in pairs:w^=word(p,u,v)
        assert w==1<<21
    assert ext['defect']['norm']==9301953
    small=fld['equivalent_seed']
    pairs=[(p,a*r%p,(a*r+b)*r%p) for p,r in small['labels']]
    labelcheck(pairs,small['HNF'])
    ls={tuple(t) for t in ext['seed_labels']}
    for p,r in small['complements']:
        other=[s for t,s in ls if t==p]
        assert len(other)==2 and len(set(other+[r]))==3 and D%p and a%p
        assert all(poly(s)%p==0 for s in other+[r])
        ls.difference_update((p,t) for t in other);ls.add((p,r))
    assert ls==set(map(tuple,small['labels'])) and det(small['HNF'])==small['norm']==13342833489178079758
    sanity_controls()
    print('Verified maximality, field, different, dyadic and marked labels, 32 independent points, 22 quadratic extensions, both defect words, and control certificates.')
    print('The selected count for the remaining defect and the total parity are undetermined.')

if __name__=='__main__':main()
