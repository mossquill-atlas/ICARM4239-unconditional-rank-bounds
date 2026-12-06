from pathlib import Path
from math import isqrt
import json
R=Path(__file__).resolve().parent
field=json.loads((R.parent/'field/inputs.json').read_text())
a,b,c,d,D=[int(field[k]) for k in ('a','b','c','d','D')]
def split(p):
 if a*D%p==0 or p==2:
  assert p<=100
  co=[d%p,c%p,b%p,a%p];n=3
  while not co[n]:n-=1
  out=([1] if n<3 else []);co=co[:n+1]
  for i in range(p):
   seen=False
   while len(co)>1:
    s=list(reversed(co));v=[s[0]]
    for z in s[1:]:v.append((v[-1]*i+z)%p)
    if v[-1]:break
    seen=True;co=v[-2::-1]
   if seen:out.append(1)
  if len(co)>1:out.append(len(co)-1)
  return sorted(out)
 if pow(D%p,(p-1)//2,p)==p-1:return [1,2]
 inv=pow(a,-1,p);v=[-w*inv%p for w in (d,c,b)]
 def mul(u,w):
  z=[0]*5
  for i in range(3):
   for k in range(3):z[i+k]+=u[i]*w[k]
  for i in (4,3):
   h=z[i]%p
   for k in range(3):z[i-3+k]+=h*v[k]
  return [t%p for t in z[:3]]
 f=[1,0,0];t=[0,1,0];e=p
 while e:
  if e%2:f=mul(f,t)
  t=mul(t,t);e//=2
 return [1,1,1] if f==[0,1,0] else [3]
def splitting():
 table=[(int(p),list(map(int,fs))) for p,fs in (l.split() for l in (R/'splitting.tsv').read_text().splitlines())]
 cap=10**6;sieve=bytearray([1])*(cap+1);sieve[:2]=b'\0\0'
 for p in range(2,isqrt(cap)+1):
  if sieve[p]:sieve[p*p::p]=bytes((cap-p*p)//p+1)
 assert [p for p,f in table]==[p for p in range(cap+1) if sieve[p]]
 for p,fs in table:assert fs==split(p),(p,fs)
 return table

if __name__=='__main__':
 print('small rational primes',len(splitting()))
