"""Independent split-type monotone majorants and exact positivity by dyadic Bernstein subdivision."""
import math,json
from fractions import Fraction
from pathlib import Path
from flint import arb,arb_series,ctx,fmpq_poly
import json
R=Path(__file__).resolve().parent
def read(p):return json.loads(p.read_text())
def checkpoly(s,w,expected):
 y=fmpq_poly([0,1]);one=fmpq_poly([1]);n=0*one;den=one
 def insert(a,b):
  nonlocal n,den
  n=n*b+den*__import__('flint').fmpq(str(a))
  den=den*b
 import flint
 def q(v):return flint.fmpq(str(v))
 a=(s-1)**2;b=s*s-1;insert(a,2*y+q(a));insert(b,2*y+q(b+2))
 for h,c in w.items():
  insert(-c*(h-1),y+q((h-1)**2));insert(-c*h,y+q(h*h))
 co=list(n.coeffs());rat=n.leading_coefficient()/expected[0];assert all(co[i]==rat*expected[-1-i] for i in range(len(co))) and rat>0
 # Map y=t/(1-t). Bernstein coefficients there are original coefficients/binom.
 d=len(co)-1; stack=[[v/math.comb(d,i) for i,v in enumerate(co)]]; leaves=0
 while stack:
  v=stack.pop()
  if min(v)>0:leaves+=1;continue
  assert leaves<100000
  left=[v[0]];right=[v[-1]]
  while len(v)>1:v=[(a+b)/2 for a,b in zip(v,v[1:])];left.append(v[0]);right.append(v[-1])
  stack.extend([left,right[::-1]])
 return leaves
def main():
 ctx.prec=160;c=read(R/'analysis.json');q=read(R/'kernel_choice.json')
 s=Fraction(q['s'],1000);w={Fraction(h,1000):Fraction(k,10**8) for h,k in q['weights']};w[2]-=Fraction(1,10000)
 leaves=checkpoly(s,w,c['strip_numerator']);D=int(read(R.parent/'field/inputs.json')['D'])
 from collections import defaultdict
 bins=[]
 for z in (R/'splitting.tsv').read_text().splitlines():
  p,fs=z.split();p=int(p);bins.append((p,p,[(fs,1)]))
 for z in (R/'large_splitting.tsv').read_text().splitlines():
  l,h,*nn=map(int,z.split());bins.append((l,h,list(zip(['111','12','3'],nn))))
 bins=[(arb(l).log(),arb(h).log(),nn) for l,h,nn in bins]
 def evalat(b,mode):
  t=arb(b.numerator)/b.denominator;Z=arb_series([t,1],2).zeta()
  if mode=='log':ans=2*Z[0].log()
  else:ans=(-2 if mode=='max' else 2)*Z[1]/Z[0]
  for lo,hi,items in bins:
   x=(-hi*t).exp();base=x/(1-x)
   for fs,nn in items:
    if not nn:continue
    if mode=='log':
     if fs=='111':continue
     if fs=='12':v=(-x).log1p()-x.log1p()
     elif fs=='3':v=3*(-x).log1p()-(-x**3).log1p()
     else:v=3*(-x).log1p()-sum((-x**int(f)).log1p() for f in fs)
     ans+=nn*v;continue
    tr=sum(int(f)*x**int(f)/(1-x**int(f)) for f in fs)-base
    if mode=='max':ans-=nn*lo*(2*base-tr)
    else:ans+=nn*lo*(2*base+tr)
  return ans
 t=arb(s.numerator)/s.denominator
 logV=(t-1)*arb(D).log()/2+t*(-arb.pi().log())+2*(t/2).lgamma()+evalat(s,'log')
 for b,v in w.items():
  h=arb(b.numerator)/b.denominator
  H=arb(D).log()/2+(h/2).digamma()-arb.pi().log()-evalat(b,'max' if v>0 else 'min')
  logV-=(arb(v.numerator)/v.denominator)*H
 assert logV.exp()<arb(c['residue_bound'])

 print('Whole-strip Bernstein leaves',leaves,'zeta residue upper bound',logV.exp())
if __name__=='__main__':main()
