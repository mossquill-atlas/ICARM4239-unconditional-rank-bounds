"""Rigorous normalized theta samples for a finite Euler product. Python 3 and python-flint."""
from pathlib import Path
from collections import Counter
from bisect import bisect_right
import gzip, sys, math, json, pickle, time
from flint import arb, acb, ctx, fmpz
ctx.prec=180
H,L=128,1024
N=H*L
CUT=110
R=24
BITS=125
W=1<<BITS
D=1712410389264910444350314973281060839985988255497034079359147037970523840092115858860020067019691385229442246235233564202511128246447409421041116565756829269956269765884
def blocks(labels):
    cnt=Counter()
    with gzip.open(labels,'rt') as f:
        for ln in f:cnt[int(ln.partition(':')[0])]+=1
    out=Counter(cnt);assert sum(cnt.values())==1453301
    for p,n in cnt.items():
        if D%p and n<3:out[p**(3-n)]+=1
    cut=314206;s=bytearray([1])*cut;s[:2]=bytes(2)
    for p in range(2,math.isqrt(cut-1)+1):
        if s[p]:s[p*p::p]=bytes(len(s[p*p::p]))
    for p in range(2,cut):
        if s[p] and p not in cnt:out[p**3]+=1
    assert sum(out.values())==2205269
    return out
def moments(labels):
    lo=[int(fmpz(1<<j).root(H)) for j in range(H*CUT+2)]
    ceil=[v+(j%H!=0) for j,v in enumerate(lo)]
    rb=300
    inv=[int(fmpz(1<<(rb*H-j)).root(H)) for j in range(len(lo))]
    b=[[0]*len(lo) for r in range(R+1)]
    count=0;allwt=0
    for n,mul in blocks(labels).items():
        p=n;m=1
        while p<=1<<CUT:
            j=bisect_right(ceil,p)-1
            ix=inv[j]
            v=((H*(p*ix-(1<<rb))) >> (rb-BITS))
            if v<0:v=0
            assert 0<=v<W
            wt=(mul*ix)//(m << (rb-BITS))
            allwt+=wt
            b[0][j]+=wt
            for u in b[1:]:
                wt=(wt*v)>>BITS
                if not wt:break
                u[j]+=wt
            count+=1;p*=n;m+=1
    assert count<(1<<25) and allwt+2*count<16*W
    print('moments',count,'integer rows',len(b),flush=True)
    return b
def construct(b,base):
    pi=arb.pi(); ln=arb(2).log(); period=L*ln
    K=int((50*period/(2*pi)).floor().unique_fmpz())
    ts=[2*pi*k/period for k in range(K+1)]
    s=[acb(1,x) for x in ts]
    a=[acb(0) for _ in s]; ca=[acb(1) for _ in s]
    for r,br in enumerate(b):
        ft=acb.dft([arb(j)/(1<<BITS) for j in br]+[0]*(N-len(br)))[:K+1]
        for k in range(K+1):
            a[k]+=ca[k]*ft[k];ca[k]*=(-s[k]-r)/(H*(r+1))
    hist=[tuple(map(int,z.split())) for z in Path(base).read_text().splitlines()]
    for sig,B in [(arb(4)/5,18),(arb(1),6)]:
        lE=-sum(n*(-arb(2)**(-sig*(j-(j!=256))/256)).log1p() for j,n in hist)
        assert lE<B
    # Uniform log-E error from moments, binomial tail and discarded prime powers.
    efix=arb(2)**(-BITS)*(1<<25)*(R+2)+arb(16)*R*2**(1-BITS)
    q=arb(51)/H # ratio bounds for successive binomial coefficients
    assert q<1
    poly=arb(1)
    for j in range(R+1):poly*=arb(51+j)/(H*(j+1))
    elog=efix/(1-q)+16*poly/(1-q)+arb(2*2205269)*arb(2)**(-CUT)
    assert elog<arb(2)**-82
    g=[((z/2).gamma()*(-z*pi.log()/2).exp())**3*v.exp()/period for z,v in zip(s,a)]
    # DFT rounding, quadrature tails, sample quantization are treated separately.
    vec=g+[0]*(N-2*K-1)+[x.conjugate() for x in reversed(g[1:])]
    vals=acb.dft(vec,inverse=True)
    exponent=120; nums=[]
    for v in vals:
        x=v.real*(N*(1<<exponent))
        assert x.rad()<1
        nums.append(int(x.mid().floor().unique_fmpz()))
    # Spectral truncation in the sampled series + finite Euler table error.
    kap=2*pi/period; E0=arb(6).exp(); rate=3*pi/4
    errfreq=2*3*E0*(-rate*kap*(K+1)).exp()/(period*(1-(-rate*kap).exp()))
    errcoef=(2*K+1)*E0*2*elog/period # |Gamma_R(1+it)|<=1
    # For z between -60 and 350, positive and negative periodic copies.
    C08=2*(3*pi/2)**(-arb(6)/5)*(arb(3)/5).gamma()**2
    alias=C08*arb(18).exp()*2**12/(arb(2)**(arb(L)/5)-1)+8*arb(2)**350/(arb(2)**L-1)
    total=errfreq+errcoef+alias+arb(2)**(-exponent+2)
    assert total<arb(2)**-74
    print('frequency cutoff',K,'uniform sample error',total,flush=True)
    return nums
if __name__=='__main__':
    labels,hist,out=map(Path,sys.argv[1:])
    b=moments(labels)
    nums=construct(b,hist)
    with gzip.open(out,'wb',compresslevel=4) as f:pickle.dump(nums,f)
