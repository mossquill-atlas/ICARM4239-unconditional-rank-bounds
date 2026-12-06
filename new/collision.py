from flint import arb,ctx
from pathlib import Path
from fractions import Fraction as F
import sys,json
ctx.prec=128
p=Path(sys.argv[1]);D=int(json.loads((p/'field/inputs.json').read_text())['D'])
R=json.load(open('results_codes.json'))
def arbF(x):
    t=F(x);return arb(t.numerator)/t.denominator
base=arbF(R['exact_old_baseline']);X=4*arb(D).sqrt()
n=0;d1=0;bins=[]
for line in (p/'residue/splitting.tsv').read_text().splitlines():
    a,shape=line.split();items=[(shape,1)]; bins.append((int(a),items))
for line in (p/'residue/large_splitting.tsv').read_text().splitlines():
    a,b,s,t,u=map(int,line.split());bins.append((a,[('111',s),('12',t),('3',u)]))
for a,z in bins:
    n+=sum(v for shape,v in z);d1+=sum(v*shape.count('1') for shape,v in z)
print('rational primes and all degree-one ideals including seed up to 2^29',n,d1,flush=True)
def cs(s):return 2*(3*arb.pi()/2)**(-3*s/2)*(3*s/4).gamma()**2
def total(num):
    s=arb(num)/100;v=0
    for p,z in bins:
        x=arb(p)**(-s)
        for shape,c in z:v-=c*sum((-x**int(f)).log1p() for f in shape)
    return cs(s)*X**s*v.exp()
# A fixed checked saddle value, and a second cross-check.
for s in (83,86):
    t=total(s);print('sig',s,'mass over Q=2^42 / scale-four baseline',t/(2**42*base),flush=True)
s=arb(79)/100
E=arb(0)
for l in (p/'blocks.tsv').read_text().splitlines():
    j,n=map(int,l.split());E-=n*(-arb(2)**(-s*(j-(j!=256))/256)).log1p()
r=json.load(open(sys.argv[2]));an=[v['leaf'] for v in r if v['family']=='A'];star=[1748933]+[v['leaf'] for v in r if v['family']!='A']
a=b=c=arb(1)
for x in an:a/=1-arb(x)**(-s)
for x in star:
    q=arb(x)**(-s);b/=1-q;c/=1+q
upper=cs(s)*X**s*E.exp()*(a*(b+c)/2-1)
print('all positive powers in 57-row code, upper old mass/base',upper/base)
s=arb(83)/100
weights=[26179896,-41353344,16435934,-277701,15215];dils=[2,16,128,1024,65536]
gain=sum((arb(max(w,0))*arb(z)**s+arb(max(-w,0))*arb(z)**(1-s))/(10**6*(z-1)) for w,z in zip(weights,dils))
ut=total(83)*gain/4**s
normalized=ut/arb(D).sqrt()
print('all anchored through 2^29, restored signed kernel mass/sqrtD upper',normalized)
print('even-q triviality threshold / optimistic finite-prime maximum, at new rational cap', (arb(1070082)/40000)/normalized)
