"""Independent direct contraction on the signed divisor of EACH certificate product.

Read the original hexadecimal relations, group by prime-ideal column, add all
24 multipliers in parallel modulo four, then evaluate the halved ideals.
"""
from pathlib import Path
from array import array
from math import comb
import gzip, json, sys, struct
import numpy as np
r=Path(__file__).resolve().parent;old=r/'work/ICARM4239_Global_Index'
sys.path.insert(0,str(old));from relations import witness
read=lambda p:json.loads(p.read_text())
def bits_rank(rows):
    # Full row reduction by columns, including back elimination.
    a=list(rows);i=0
    for j in range(max(a,default=0).bit_length()):
        pos=next((k for k in range(i,len(a)) if a[k]>>j&1),None)
        if pos is None:continue
        a[i],a[pos]=a[pos],a[i]
        for k in range(len(a)):
            if k!=i and a[k]>>j&1:a[k]^=a[i]
        i+=1
    return i
def dot_int(a,rows):
    q=0
    for j,w in enumerate(rows):
        if (a>>j)&1:q^=w
    return q
def main():
    assert __debug__ and sys.byteorder=='little'
    w=witness();rows=w['relations'];del w
    coeff=array('I');coeff.frombytes(gzip.decompress((r/'certs/source_masks.gz').read_bytes()))
    assert len(rows)==len(coeff) and bits_rank(set(coeff[:1024]))<=24
    assert max(coeff)<1<<24
    primes=(old/'work/labels.txt').read_text().splitlines()+['15389161:12840333']
    index={};ratset=set(int(s[2:]) for s in rows if s.startswith('f:'));by={p:[] for p in ratset}
    word=np.fromfile(r/'work/prime_words.u32',dtype='<u4');assert len(word)==len(primes)
    data=read(old/'base/inputs.json');a,b,c,d=[int(data[t]) for t in 'abcd']
    def degree(p,t):
        if t==p:
            return 1 if b%p else (2 if c%p else 3)
        assert (((a*t+b)*t+c)*t+d)%p==0
        return 1 if ((3*a*t+2*b)*t+c)%p else (2 if (3*a*t+b)%p else 3)
    for k,s in enumerate(primes):
        p,t=map(int,s.split(':'));index[(p<<26)|t]=k
        if p in by:by[p].append((k,degree(p,t)))
    assert all(sum(e for _,e in lst)==3 for lst in by.values())
    lo=array('I',[0])*len(primes);hi=array('I',[0])*len(primes)
    denlo=denhi=0;visits=0
    for s,m in zip(rows,coeff):
        if s.startswith('f:'):
            for k,e in by[int(s[2:])]:
                if e&1:hi[k]^=lo[k]&m;lo[k]^=m
                if e&2:hi[k]^=m
            continue
        xy,fac=s.split(':');x,y=map(int,xy.split(','))
        denhi^=denlo&m;denlo^=m
        for q in fac.split(','):
            if not q:continue
            p=int(q,16);yp=y%p;t=p if yp==0 else (x%p if yp==1 else x*pow(yp,-1,p)%p)
            k=index[(p<<26)|t];hi[k]^=lo[k]&m;lo[k]^=m
            visits+=1
    import sympy as sp
    for p,e in sp.factorint(a).items():
        k=index[(p<<26)|p]
        # Subtract e*(denlo+2*denhi), in all 24 independent bit slices.
        if (-e)%2:hi[k]^=(lo[k]&denlo)^denhi;lo[k]^=denlo
        if (-e)%4>=2:hi[k]^=denlo
    assert not any(lo),'odd signed valuation on an alleged virtual unit'
    got=[];hh=np.asarray(hi,dtype=np.uint32)
    for j in range(24):
        got.append(int(np.bitwise_xor.reduce(word[(hh & (1<<j))!=0],initial=np.uint32(0))))
    got.append(0)
    c=read(r/'certs/contraction.json');assert got==c['half_divisor']
    # Contract in the opposite direction: explicitly transpose every local column.
    probes=read(r/'certs/probes.json');obs=np.fromfile(r/'work/source_obs.u64',dtype='<u8');cc=np.asarray(coeff)
    columns=[]
    for j,(p,t) in enumerate(probes):
        h=int(np.bitwise_xor.reduce(cc[(obs&(np.uint64(1)<<np.uint64(j)))!=0],initial=np.uint32(0)))
        columns.append(h | (int(p%4==3)<<24))
    Ew=[sum((v>>j&1)<<i for i,v in enumerate(columns)) for j in range(25)]
    assert Ew==c['raw_observation'] and bits_rank(Ew)==c['rank']
    ids=c['independent_generators'];k=c['rank'];cols=c['probe_columns']
    R=sp.Matrix([[Ew[i]>>j&1 for j in cols] for i in ids]);det=int(R.det());assert det%2
    inv=sp.Matrix([[(v>>i)&1 for i in range(k)] for v in c['restricted_left_inverse']])
    assert (inv*R-sp.eye(k)).applyfunc(lambda v:v%2)==sp.zeros(k)
    known=list(map(int,word[[index[(p<<26)|t] for p,t in probes]]))
    Kc=[sum((v>>j&1)<<i for i,v in enumerate(known)) for j in range(21)]
    assert Kc==c['known_codes'] and bits_rank(Kc)==21
    for j,code in enumerate(Kc):
        s=c['ordinary_lifts'][j]
        if s is not None:assert dot_int(s,Ew)==code and dot_int(s,got)==c['ordinary_half_words'][j]
    result=dict(signed_rows=len(rows),signed_columns=len(primes),numerator_occurrences=visits,
         zero_parity_columns=len(primes),raw_rank=bits_rank(Ew),minor_determinant=det,
         validators=['all individual signed ideal valuations modulo four','Hensel-lift observations transposed','explicit minor inverse','ordinary lifting and half ideals'])
    (r/'records/check_source.json').write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result))
if __name__=='__main__':main()
