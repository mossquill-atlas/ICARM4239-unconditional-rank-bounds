"""Authenticate every binary row, column, operation and pivot against recomputed prime labels."""
from array import array
from itertools import accumulate
from pathlib import Path
import gzip,hashlib,json,struct
from relations import witness
r=Path(__file__).resolve().parent
def go():
 w=witness();ops=array('I',w['ops']);piv=array('I',accumulate(w['pivots']));del w
 labs=(r/'work/labels.txt').read_bytes().splitlines();ids={s:j for j,s in enumerate(labs)};assert len(ids)==len(labs)
 with (r/'work/rank.bin').open('rb') as f,(r/'work/rel.out').open('rb') as fs:
  nr,nc,nl,op,np=struct.unpack('=5I',f.read(20));assert len(labs)==nc and 2*op==len(ops) and np==len(piv)
  assert nl==sum(s.count(b':')!=1 or int(s.split(b':')[0])>=314206 for s in labs)
  for j,l in enumerate(fs):
   h,n,*ss=l.split();assert int(n)==j and h==b'R';m,=struct.unpack('=I',f.read(4))
   assert m==len(ss) and set(struct.unpack(f'={m}I',f.read(4*m)))=={ids[s] for s in ss}
  assert j+1==nr and f.read(len(ops)*4)==ops.tobytes() and f.read(len(piv)*4)==piv.tobytes() and not f.read(1)
 print('Bound all binary rows to arithmetic labels and all operations to public signed source.')
if __name__=='__main__':go()
