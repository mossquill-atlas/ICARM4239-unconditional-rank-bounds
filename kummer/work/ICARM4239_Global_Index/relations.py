"""Verify principal rows and construct their complete binary support."""
from pathlib import Path
from array import array
from itertools import accumulate
from hashlib import sha256
from math import prod
import sys,gzip,json,subprocess,time
root=Path(__file__).resolve().parent
W=root/'work'
data=json.loads((root/'base/inputs.json').read_text())
def witness():
 with (W/'icarm4239.json.gz').open('rb') as f:
  f.seek(0)
  raw=gzip.GzipFile(fileobj=f).read()
 assert sha256(raw).hexdigest()=='6dc7df4e6177beb2d494ad222aa504531108cee1e54bbab9f9568c4d1383e35b'
 w=json.loads(raw); assert list(map(int,w['field']['poly']))==[int(data[k]) for k in 'dcba']
 assert int(w['field']['dK'])==int(data['D']) and w['rank_lower_bound']['points']==data['points']
 return w
def run():
 assert __debug__;w=witness();from sympy import factorint
 n=len(w['relations'])
 fs=factorint(int(data['a']));print('denominator',fs,flush=True)
 with (W/'rel.in').open('w') as f:
  print('F',*(data[k] for k in 'dcba'),file=f)
  for p,e in fs.items():print('L',p,e,file=f)
  for line in w.pop('relations'):
   u,v=line.split(':')
   if u=='f':print('[%s]'%v,file=f);continue
   x,y=u.split(',');hs=','.join(str(int(p,16)) for p in v.split(',') if p)
   print('[%s,%s,[%s]]'%(x,y,hs),file=f)
 with (W/'rel.in').open('rb') as f,(W/'rel.out').open('wb') as out:subprocess.run([W/'ref','rel'],stdin=f,stdout=out,check=True)
 names={};flat=array('I')
 with (W/'rel.out').open('rb') as f:
  for j,line in enumerate(f):
   flag,i,*labels=line.split();assert flag==b'R' and int(i)==j and len(labels)==len(set(labels))
   flat.append(len(labels))
   for l in labels:flat.append(names.setdefault(l,len(names)))
 assert j+1==n
 pos=sorted(names,key=lambda l:(l.count(b':')==1 and int(l.split(b':')[0])<314206,l))
 nl=sum(l.count(b':')!=1 or int(l.split(b':')[0])>=314206 for l in names)
 (W/'labels.txt').write_bytes(b'\n'.join(pos)+b'\n')
 T=array('I',[0])*len(pos)
 for i,l in enumerate(pos):T[names[l]]=i
 piv=array('I',accumulate(w['pivots']));ops=array('I',w.pop('ops'))
 with (W/'rank.bin').open('wb') as out:
  array('I',[n,len(pos),nl,len(ops)//2,len(piv)]).tofile(out)
  k=0
  while k<len(flat):
   t=flat[k];flat[k+1:k+1+t]=array('I',(T[s] for s in flat[k+1:k+1+t]));k+=t+1
  flat.tofile(out);ops.tofile(out);piv.tofile(out)
 print('binary',n,len(pos),nl,len(ops)//2,len(piv),flush=True)
if __name__=='__main__':run()
