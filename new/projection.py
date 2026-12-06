"""Finite local verification of the point complement, over the displayed maximal order."""
from fractions import Fraction as F
from itertools import product
from math import isqrt,prod
from pathlib import Path
import gzip,json,sys
import sympy as sp
from sympy.matrices.normalforms import hermite_normal_form as hnf
base=Path(sys.argv[1]).resolve()
sys.path.insert(0,str(base/'field'))
import check as k
def run(labels):
    k.main()
    a,b,c,d,D,A,B=k.a,k.b,k.c,k.d,k.D,k.A,k.B
    Id=sp.eye(3);bm=sp.Matrix([[0,0,-a*d],[1,-b,-c],[0,a,0]]);gm=sp.Matrix([[0,-a*d,-b*d],[0,-c,-d],[1,0,-c]])
    def M(x):return x[0]*Id+x[1]*bm+x[2]*gm
    def idealprod(I,J):return hnf(sp.Matrix.hstack(*[M(I[:,i])*J for i in range(3)]))
    vals=[]
    for xx,yy in k.data['points']:
        x=F(xx);v=isqrt(x.denominator);assert v*v==x.denominator
        vals.append(sp.Matrix([4*(x.numerator-69345328290585331063216490508145682*v*v),5*v*v,0]))
    want={}; counts={}
    with gzip.open(labels,'rt') as f:
        for l in f:
            p,t=map(int,l.split(':'))
            if p<=409:want.setdefault(p,set()).add(t)
    def checklabel(p,t):assert t in want[p]
    words=[]
    for p,br,j in k.row['rank_witness']:
        t=br*pow(a,-1,p)%p;checklabel(p,t);words.append(j)
    assert k.rank(words)==32
    pars=[]; supporting=[]; grouped={};records=k.row['unramified']['local_records']
    for ps,rec in records.items():
        p=int(ps); ideallist=[]; loc=[]
        needed={(u,v) for u in range(p) for v in range(p) if (u*u-a*v+b*u)%p==(u*v+a*d+c*u)%p==(v*v+b*d+d*u+c*v)%p==0}
        observed={((-b%p,-c%p) if t==p else (a*t%p,((a*t+b)*t)%p)) for t in want[p]}
        assert needed==observed
        for w in rec['factors']:
            I=sp.Matrix(w['basis']);f=len(w['poly'])-1;e=w['e'];assert I.det()==p**f
            assert hnf(I)==I
            for g in [bm,gm]:assert all(x.q==1 for x in I.inv()*g*I)
            if f==1: assert ((-I[0,1])%p,(-I[0,2])%p) in needed
            elif f==2:
                assert len(needed)==1 and p==89
                # Unique partner of the linear prime. The product is also checked below.
                assert len(w['poly'])==3 and all((x*x+w['poly'][1]*x+w['poly'][2])%p for x in range(p))
            else:raise AssertionError()
            ideallist.append((I,e));power=I;left=list(range(32));vv=[0]*32
            while left:
                inv=power.inv();left=[j for j in left if all(x.q==1 for x in inv*vals[j])]
                for j in left:vv[j]+=1
                if left:power=idealprod(power,I)
            assert vv==w['valuations']; word=sum((v&1)<<j for j,v in enumerate(vv))
            pars.append(word);loc.append(word)
            if word and k.rank(supporting+[word])>len(supporting):supporting.append(word)
        rat=Id
        for I,e in ideallist:
            for _ in range(e):rat=idealprod(rat,I)
        assert rat==p*Id
        grouped[p]=loc
    assert len(supporting)==9 and grouped[2]==[0,0]
    # Normalized residue bits on known good labels. Construct an inverse on 24 point-based virtual classes.
    probes=[tuple(i) for i in k.ext['marked_labels']]+[(29,3),(29,10),(67,11)]
    obs=[]
    for z in vals:
        bits=[]
        for p,t in probes:
            checklabel(p,t);vv,bit=k.at_good(list(map(int,z)),p,t);assert vv%2==0
            bits.append(bit)
        obs.append(sum(v<<i for i,v in enumerate(bits)))
    masks=[v['mask'] for v in k.ext['extensions']]+[9]
    def bitlin(vals,m):
        z=0
        for i,v in enumerate(vals):
            if (m>>i)&1:z^=v
        return z
    assert len(masks)==23 and k.rank(masks)==23
    assert all((v&m).bit_count()%2==0 for m in masks for v in pars)
    codes=[bitlin(obs,m) for m in masks]
    codes.append(sum(int(p%4==3)<<i for i,(p,t) in enumerate(probes)))
    assert k.rank(codes)==24
    # Return binary inverse by row elimination next to the identity.
    mat=[w|1<<(24+i) for i,w in enumerate(codes)]
    for j in range(24):
        h=next(i for i in range(j,24) if (mat[i]>>j)&1)
        mat[j],mat[h]=mat[h],mat[j]
        for i in range(24):
            if i!=j and (mat[i]>>j)&1:mat[i]^=mat[j]
    assert [v%(1<<24) for v in mat]==[1<<i for i in range(24)]
    dy=[]
    for u,v in [(1,0),(0,1)]:
        dy.append(sum(k.at_label(ext,2,u,v)<<j for j,ext in enumerate(k.ext['extensions'][:21])))
    assert dy==[0,343218]
    out=dict(point_rank=k.rank(words),supporting_words=supporting,valuation_words=grouped,
       dyadic_words=dy,dyadic_witness_mask=k.ext['extensions'][1]['mask'],probes=probes,virtual_masks=masks,
       virtual_words=codes,virtual_inverse_rows=[v>>24 for v in mat],marked_rank=k.rank([x%2**21 for x in k.ext['marked_words']]))
    Path('results_projection.json').write_text(json.dumps(out,indent=2)+'\n')
    print('Rational point matrix rank 32 in H. Odd valuation rank 9. Virtual minor rank 24. Dyadic words',dy)
if __name__=='__main__':run(sys.argv[2])
