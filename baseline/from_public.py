"""Recover the distinct odd-valuation projective labels from the public v2 relation stream."""
import argparse
import gzip
import hashlib
import json
import math
from collections import Counter
from pathlib import Path
from flint import fmpz_mod_poly_ctx
from histogram import D, histogram

PUBLIC_HASH = '50796c49ac0fe9a17007080abb5b703df04ed56d31f4e027f5164ef0cbfae8fd'
PAYLOAD_HASH = '6dc7df4e6177beb2d494ad222aa504531108cee1e54bbab9f9568c4d1383e35b'
a,b,c,d=(1813690731140259738624,-166428787897404794551719577219549637,
    -5009932096737849124644837873392342123568857560132,
    2308509480565594206724847964837977063282595421093820130709495)
denom={2:10,3:4,11:1,13:1,17:1,23:1,31:1,37:1,41:2,43:1,53:1,89:1}

def recover(source, target):
    assert hashlib.sha256(source.read_bytes()).hexdigest()==PUBLIC_HASH
    with source.open('rb') as f:
        f.seek(0)
        raw=gzip.GzipFile(fileobj=f).read()
    assert hashlib.sha256(raw).hexdigest()==PAYLOAD_HASH
    data=json.loads(raw)
    assert list(map(int,data['field']['poly']))==[d,c,b,a] and int(data['field']['dK'])==D
    rows=data['relations']
    del raw,data
    assert len(rows)==1453304 and math.prod(p**e for p,e in denom.items())==a
    sieve=bytearray([1])*(33554371+1)
    sieve[:2]=bytes(2)
    for p in range(2,1+math.isqrt(len(sieve))):
        if sieve[p]:
            sieve[p*p::p]=bytes((len(sieve)-1-p*p)//p+1)
    den={(p,p) for p,e in denom.items() if e%2}
    labels=set()
    for row in rows:
        left,right=row.split(':')
        if left=='f':
            p=int(right)
            assert sieve[p]
            poly=fmpz_mod_poly_ctx(p)([d,c,b,a])
            if (3-poly.degree())%2:
                labels.add((p,p))
            for fac,e in poly.factor()[1]:
                assert fac.degree()==1
                if e%2:
                    labels.add((p,-int(fac[0])*pow(int(fac[1]),-1,p)%p))
            continue
        x,y=map(int,left.split(','))
        primes=[int(t,16) for t in right.split(',') if t]
        assert math.gcd(x,y)==1 and math.prod(primes)==abs(((a*x+b*y)*x+c*y*y)*x+d*y**3)
        odd=set(den)
        for p,e in Counter(primes).items():
            assert sieve[p]
            if e%2:
                lab=(p,x*pow(y,-1,p)%p if y%p else p)
                if lab in odd:odd.remove(lab)
                else:odd.add(lab)
        labels.update(odd)
    assert len(labels)==1453301
    # Verify that every degree-one place above a has a support label, in the maximal basis.
    for p in denom:
        seen={((-b)%p,(-c)%p) if t==p else (a*t%p,(a*t+b)*t%p)
              for t in range(p+1) if (p,t) in labels}
        expected={(u,v) for u in range(p) for v in range(p)
                  if (u*u-a*v+b*u)%p==0 and (u*v+a*d+c*u)%p==0
                  and (v*v+b*d+d*u+c*v)%p==0}
        assert seen==expected and seen
    with gzip.open(target,'wt') as f:
        for p,t in sorted(labels):
            f.write(f'{p}:{t}\n')

if __name__=='__main__':
    args=argparse.ArgumentParser()
    args.add_argument('public_gzip',type=Path)
    args.add_argument('output_labels',type=Path)
    ns=args.parse_args()
    recover(ns.public_gzip,ns.output_labels)
    weights=histogram(ns.output_labels,256)
    expected=Path(__file__).with_name('blocks.tsv').read_text().splitlines()
    assert weights == dict(tuple(map(int,line.split())) for line in expected)
    print('Public source, distinct labels, different support and full block histogram agree.')
