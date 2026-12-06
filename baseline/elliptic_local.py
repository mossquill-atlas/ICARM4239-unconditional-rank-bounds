"""Independent minimality, conductor terms, and all local root numbers without PARI."""
import json
from math import gcd,prod
from pathlib import Path
from flint import fmpz_mod_poly_ctx

root=Path(__file__).resolve().parent
def read(path):
    return json.loads((root/path).read_text())
def val(n,p):
    assert n
    v=0
    while n%p==0:
        v+=1
        n//=p
    return v
def symbol(u,p):
    v=pow(u%p,(p-1)//2,p)
    assert v in (1,p-1)
    return 1 if v==1 else -1

field=read('field/inputs.json')
a,b,c,d,A,B=(int(field[k]) for k in ('a','b','c','d','A','B'))
b2,b4,b6,b8=1,2*A,4*B,B-A*A
c4=b2*b2-24*b4
c6=-b2**3+36*b2*b4-216*b6
delta=-b2*b2*b8-8*b4**3-27*b6**2+9*b2*b4*b6
assert delta>0 and 1728*delta==c4**3-c6**2
# Primality of the listed large integers is certified from field/primes.json in field/check.py.
primes={2,3,5,11,13,17,23,31,37,41,43,53,89}
primes.update(int(i['p']) for i in read('field/field.json')['prime_factors'])
assert prod(p**val(delta,p) for p in primes)==delta
rows=[];nodes2=[]
for p in sorted(primes):
    v=val(delta,p)
    assert v>0 and (v<12 or val(c4,p)<4)
    co=fmpz_mod_poly_ctx(p)([d,c,b,a])
    factors=co.factor()[1]
    g=len(factors)+int(co.degree()<3)
    if c4%p:
        fE=1
        if p>2:
            w=-symbol(-c6,p)
        else:
            xy=[(x,y) for x in range(2) for y in range(2)
                if (y*y+x*y-x**3-A*x-B)%2==0 and (2*y+x)%2==0 and (y-3*x*x-A)%2==0]
            (x,y),=xy
            nodes2=[t for t in (0,1) if (t*t+t-3*x)%2==0]
            assert len(nodes2) in (0,2)
            w=-1 if len(nodes2)==2 else 1
        n=int(v%2==0)
    else:
        assert p>3 and 3*val(c4,p)>=v
        e=12//gcd(v,12)
        assert e in (2,3)
        w=symbol(-1 if e==2 else -3,p)
        fE=2
        n=g-1
    rows.append([p,v,fE,g,w,n])
expected=[[v[0],v[1],v[2],v[5],v[6],v[7]] for v in read('certs/local_curve.json')]
assert rows==expected and sum(row[-1] for row in rows)==10 and -prod(row[-2] for row in rows)==1
print('Verified 15 local signs, the global root number +1, and finite descent correction 10.')
