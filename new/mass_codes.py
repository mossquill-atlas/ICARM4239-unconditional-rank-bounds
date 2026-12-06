"""Squarefree relation-code contraction on integer norm bins. Two global subgroup targets."""
from pathlib import Path
import sys,json,gzip,pickle,array,math,bisect
from collections import Counter
from fractions import Fraction as F
from decimal import Decimal,getcontext
from flint import fmpz
from seed_fft import H,D
getcontext().prec=40
def dec(x):
    t=F(x);return str(Decimal(t.numerator)/Decimal(t.denominator))
def measure(lows,start,tl,UNIT,baseQ,sqQ):
    rel=json.loads(Path(sys.argv[3]).read_text())
    anchors=[v['leaf'] for v in rel if v['family']=='A']
    star=[1748933]+[v['leaf'] for v in rel if v['family']!='A']
    assert len(set(anchors+star))==len(anchors)+len(star)
    x0=(D**(H//2)).bit_length()-1
    kmax=x0-start;first=min((p**H-1).bit_length() for p in anchors+star)
    def add(a,k):
        return Counter({i+k:c for i,c in a.items() if i+k<=kmax})
    A=Counter({0:1})
    for p in anchors:A+=add(A,(p**H-1).bit_length())
    ev=A.copy();od=Counter()
    for p in star:
        w=(p**H-1).bit_length()
        ev,od=ev+add(od,w),od+add(ev,w)
    full=A.copy()
    for p in star[1:]:full+=add(A,(p**H-1).bit_length()+(star[0]**H-1).bit_length())
    assert all(full[i]<=c for i,c in ev.items())
    assert full.pop(0)==ev.pop(0)==A.pop(0)==1
    # Scale-four baseline, independently reconstructed.
    lo,hi=pickle.load(gzip.open(sys.argv[4],'rb'));OH=256;shift=40*OH;W=1<<512
    j=(D**(OH//2)).bit_length()-1+2*OH
    oldbase=lo[j+shift]-4*hi[j+1-4*OH+shift]
    # Exact bin endpoints for prime squares (integer p); endpoints at integral powers handled exactly.
    ends=[int(fmpz(1<<i).root(2*OH)) for i in range(1,50*OH+1)]
    sq=array.array('I');sq.frombytes(Path(sys.argv[2]).read_bytes()); sbins=Counter()
    for z in sq:sbins[1+bisect.bisect_left(ends,z//4)]+=z%4
    osq=sum(c*(lo[j-k+shift]-4*hi[j-k+2-4*OH+shift]) for k,c in sbins.items())
    assert 3*1098753*(math.isqrt(D)+1)*W//(10000*(oldbase+osq))==29166121437049
    def measure_part(poly):
        v=0;old=0;count=0
        for k,m in poly.items():
            rl=min(len(anchors)+len(star),k//first)
            cell=x0-k
            lower=min(lows[cell-start:cell-start+rl+1])
            # 1/n >= 2^{-k/H}. Floor at 440 bits, then use integer lower sums.
            nwt=int(fmpz(1<<(440*H-k)).root(H))
            v+=(m*lower*nwt)>>440;count+=m
            oldl=lo[j-2*k+shift]-4*hi[j+1-2*k+2*rl-4*OH+shift]
            old+=m*max(0,oldl)
        return v,old,count
    vv,oldq,nq=measure_part(ev);vf,oldf,nf=measure_part(full);va,olda,na=measure_part(A)
    vs,os,_=measure_part(ev-A)
    assert vs<=vv-va and oldq-olda==os
    KAP=F(1070082,10000)
    cq=KAP*UNIT/(tl+baseQ+vv);cj=KAP*UNIT/(tl+vf)
    lowtot=F(oldbase+osq,W)
    out=dict(exact_old_baseline=str(lowtot),old_mass=dec(lowtot),old_unit_mass=dec(F(oldbase,W)),
        old_cross_family=dec(F(oldq,W)),old_anchored_part=dec(F(olda,W)),old_star_gain=dec(F(oldq-olda,W)),
        new_cross_over_rootD=dec(F(vv,UNIT)),new_anchored_over_rootD=dec(F(va,UNIT)),
        new_star_over_rootD=dec(F(vs,UNIT)),full_mass_over_rootD=dec(F(tl+vf,UNIT)),
        elementary_mass_over_rootD=dec(F(tl+baseQ+vv,UNIT)),new_full_cap=int(cj),new_Q2_cap=int(cq),
        full_raw=dec(cj),q_raw=dec(cq),anchors=len(anchors),star=len(star),rank=len(rel),sf_words=2**len(rel),
        counted_Q_patterns=nq,counted_full_patterns=nf,counted_anchored_patterns=na,
        exact_new_code_over_rootD=str(F(vv,UNIT)),exact_new_square_over_rootD=str(F(baseQ,UNIT)),
        pos_denom=str(UNIT),new_Funit_lower=str(tl),new_full_numer=str(tl+vf),new_Q_numer=str(tl+baseQ+vv),new_oldcode_numer=str(oldq))
    Path('results_codes.json').write_text(json.dumps(out,indent=2)+'\n')
    print(out)
