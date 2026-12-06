"""Compute the histogram from a gzip file of the distinct binary support labels p:r."""
import gzip
from collections import Counter
from pathlib import Path
D = 1712410389264910444350314973281060839985988255497034079359147037970523840092115858860020067019691385229442246235233564202511128246447409421041116565756829269956269765884

def histogram(labels, h):
    counts = Counter()
    small = {}
    with gzip.open(labels, 'rt') as f:
        for line in f:
            p, t = map(int,line.split(':'))
            counts[p] += 1
            if p <= 89:
                small.setdefault(p,set()).add(t)
    assert sum(counts.values()) == 1453301
    assert all(len(small.get(p,())) >= 1 for p in (2,3,11,13,17,23,31,37,41,43,53,89))
    # Include a single rational block for each omitted rational prime below this cutoff.
    cutoff = 314206
    sieve = bytearray([1])*cutoff
    sieve[:2] = bytes(2)
    for p in range(2,1+int(cutoff**0.5)):
        if sieve[p]:
            sieve[p*p::p] = bytes((cutoff-1-p*p)//p+1)
    out = Counter()
    for p,n in counts.items():
        weight = (p**h-1).bit_length()
        out[weight] += n
        if D%p and n<3:
            out[(p**(h*(3-n))-1).bit_length()] += 1
    for p in range(2,cutoff):
        if sieve[p] and p not in counts:
            out[(p**(3*h)-1).bit_length()] += 1
    return out
if __name__ == '__main__':
    import argparse
    parser=argparse.ArgumentParser()
    parser.add_argument('labels',type=Path)
    parser.add_argument('output',type=Path)
    parser.add_argument('--grid',type=int,default=256)
    args=parser.parse_args()
    bins=histogram(args.labels,args.grid)
    args.output.write_text(''.join(f'{j} {count}\n' for j,count in sorted(bins.items())))
    print('blocks',sum(bins.values()),'bins',len(bins))
