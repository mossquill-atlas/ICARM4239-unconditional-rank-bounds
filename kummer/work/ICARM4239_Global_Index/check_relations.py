"""Independent signed valuations of every published source. Retains the basis at infinity."""
import json,math
from collections import Counter
from pathlib import Path
from array import array
from flint import fmpz_mod_poly_ctx
from relations import witness
root=Path(__file__).resolve().parent
def main():
 assert __debug__;w=witness();d,c,b,a=map(int,w['field']['poly']);lines=w.pop('relations');del w
 labels=(root/'work/labels.txt').read_bytes().splitlines();code={s:i for i,s in enumerate(labels)}
 alpha_primes={2:10,3:4,11:1,13:1,17:1,23:1,31:1,37:1,41:2,43:1,53:1,89:1}
 assert math.prod(p**e for p,e in alpha_primes.items())==a
 def label(p,r):return f'{p}:{r}'.encode()
 den={label(p,p):-e for p,e in alpha_primes.items()}
 extra=set();seen=set();sign_support=0;maxp=0
 src=(root/'work/rel.out').open('rb')
 for idx,line in enumerate(lines):
  left,right=line.split(':'); vals={}
  if left=='f':
   p=int(right);seen.add(p);poly=fmpz_mod_poly_ctx(p)([d,c,b,a]);deg=poly.degree()
   if deg!=3: vals[label(p,p)]=3-deg
   for pol,e in poly.factor()[1]:
    if pol.degree()==1:k=label(p,-int(pol[0])*pow(int(pol[1]),-1,p)%p)
    else:k=f'{p}::{pol.degree()}'.encode()
    vals[k]=e
  else:
   x,y=map(int,left.split(','));assert math.gcd(x,y)==1
   fs=[int(t,16) for t in right.split(',') if t];seen.update(fs)
   assert math.prod(fs)==abs(((a*x+b*y)*x+c*y*y)*x+d*y**3)
   vals=den.copy()
   for p,e in Counter(fs).items():
    k=label(p,x*pow(y,-1,p)%p if y%p else p);vals[k]=vals.get(k,0)+e
  odd={k for k,v in vals.items() if v%2};fl,ri,*rs=src.readline().split();assert fl==b'R' and int(ri)==idx and len(rs)==len(odd) and set(rs)==odd
  for k,v in vals.items():
   if v:
    sign_support+=1
    if k not in code:extra.add(k)
 assert not src.read(1)
 mx=max(seen);assert mx<50_000_000
 sieve=bytearray(b'\x01')*(mx+1);sieve[0:2]=b'\0\0'
 for p in range(2,math.isqrt(mx)+1):
  if sieve[p]:sieve[p*p::p]=b'\0'*((mx-p*p)//p+1)
 assert all(sieve[p] for p in seen)
 # For the original relations, each singleton step removes exactly one unknown, in the certified order.
 with (root/'work/rank.bin').open('rb') as f:
  head=array('I');head.fromfile(f,5);nr,nc,_,nops,npiv=head;rows=array('I');offs=array('I',[0])
  for i in range(nr):
   n=int.from_bytes(f.read(4),'little');rows.fromfile(f,n);offs.append(len(rows))
 pc=array('I');pc.frombytes((root/'work/pivotcols.u32').read_bytes());known=bytearray(nc)
 for t in pc:assert not known[t];known[t]=1
 trace=array('I');trace.frombytes((root/'work/closure.u32').read_bytes())
 for i in trace:
  t,=[c for c in rows[offs[i]:offs[i+1]] if not known[c]];known[t]=1
 assert all(known) and list(known)==list((root/'work/known.bin').read_bytes())
 rec=dict(rows=nr,all_parity_labels=nc,full_support_occurrences=sign_support,even_only=sorted(k.decode() for k in extra),closure_steps=len(trace),core_columns=len(pc),prime_count=len(seen),maximum_rational_prime=mx)
 (root/'certs/full_support.json').write_text(json.dumps(rec,indent=2)+'\n');print(rec)
if __name__=='__main__':main()
