"""Build the finite support multiplicities and check the small-prime completeness used in the tail bound."""
from pathlib import Path
import json,gzip,sys
base,labels,target=map(Path,sys.argv[1:])
D=int(json.loads((base/'field/inputs.json').read_text())['D'])
counts=bytearray((1<<25)+1)
with gzip.open(labels,'rt') as f:
    for line in f:
        p,r=map(int,line.split(':'));assert 0<=r<=p
        counts[p]+=1
assert sum(counts)==1453301
for line in (base/'residue/splitting.tsv').read_text().splitlines():
    pp,shape=line.split();p=int(pp);n=counts[p]
    if D%p==0: assert n==len(shape) and set(shape)=={'1'}
    elif shape=='111': assert n>=2
    elif shape=='12': assert n==1
    else: assert shape=='3' and n==0
other=D
for pp in range(2,10**6+1):
    while other%pp==0:other//=pp
huge=[int(p['p']) for p in json.loads((base/'field/field.json').read_text())['prime_factors'] if int(p['p'])>10**6]
from math import prod
assert len(huge)==2 and min(huge)>10**33 and prod(huge)==other
Path(target).write_bytes(counts)
print('All small-prime remainder classifications and the two large ramified primes checked.')
