"""Sharp finite lower sum and an upper bound for every prime-local parity remainder."""
from collections import Counter
from pathlib import Path
import sys,math,pickle,gzip,json
import numpy as np
from flint import arb, ctx
prior=Path(sys.argv[1]);sys.path.insert(0,str(prior.resolve()))
from histogram import D
from theta_bounds import PREC,GRID as H,MIN_X,make_table
P=Path(sys.argv[2]);cache=Path(sys.argv[3]) if len(sys.argv)>3 else None
if cache and cache.exists():
 with gzip.open(cache,'rb') as f:lo,hi=pickle.load(f)
 if len(lo)==(320-(-40))*H+1:MIN_X=-40
else:lo,hi=make_table(prior/'blocks.tsv')
G=1<<PREC;start=MIN_X*H;j=(D**(H//2)).bit_length()-1+2*H
L=lambda k:lo[k-start];U=lambda k:hi[k-start]
base=L(j)-4*U(j+1-4*H);base_upper=U(j+1)-4*L(j-4*H)
# Recover exact ceil(256 log_2(p^2)) using integer bin endpoints, avoiding logs.
from bisect import bisect_left
from flint import fmpz
ends=[int(fmpz(1<<i).root(2*H)) for i in range(1,50*H+1)]
ns=np.fromfile(P,dtype='<u4')
bins=Counter()
for z in ns:
 p=int(z)//4;mult=int(z)%4
 bins[1+bisect_left(ends,p)]+=mult
gain=0
for i,m in bins.items():
 low=L(j-i)-4*U(j-i+2-4*H)
 assert low>0
 gain+=m*low
cap=306303*(3)*(math.isqrt(D)+1)*G
J=cap//(2500*(base+gain))
ctx.prec=160;HIST=[tuple(map(int,l.split())) for l in (prior/'blocks.tsv').read_text().splitlines()]
best=None
for numerator in range(69,92):
 s=arb(numerator)/100
 E=0
 for idx,count in HIST:
  step=idx-int(idx!=H)
  u=arb(2)**(-s*step/H)
  E-=count*(-u).log1p()
 gamma=2*(3*arb.pi()/2)**(-3*s/2)*(3*s/4).gamma()**2
 def tail(B,k):
  return arb(B)**(1-k*s)/((k*s-1)*(1-arb(B)**(-k*s)))
 T=tail(314205,3)+3*tail(10**6,2)+4*arb(10**33)**(-s)/(1-arb(10**33)**(-s))
 mass=gamma*(4*arb(D).sqrt())**s*E.exp()*T.expm1()
 M=arb(base_upper)/G+mass
 threshold=(3*arb(306303)/2500*arb(D).sqrt())/M
 if best is None or threshold>best[0]:best=(threshold,numerator,mass)
t,s,mass=best
assert s==79 and arb(base_upper)/base<arb(1169380)/1000000 and mass/(arb(base)/G)<arb(120981)/1000000
print('finite square ideal count',sum(bins.values()),'distinct norms',len(ns),'smallest prime',int(ns.min())//4,'number bins',len(bins))
print('certified cap with finite family', J,'ratio vs prior',float(base/(base+gain)))
print('baseline upper / lower',float(base_upper/base),'best s',s,'infinite mass gain upper / baseline',float(mass/(arb(base)/G)))
print('infinite-family best possible cap lower at fixed kernel and residue cap',t)
print('mass required for index < 2 / total guaranteed mass >',t/2)
print('delta logarithm of q bound',math.log2(J))

new_num,new_den=1098753,10000
old_cap=3*new_num*(math.isqrt(D)+1)*G
print('improved real cap, full index, elementary quotient',
      old_cap//(new_den*base),old_cap//(new_den*(base+gain)))
print('ratio to forcing q2<2 with improved cap',
      t*new_num*2500/(2*new_den*306303))
