"""Rigorous enclosures for the smooth-ideal theta sum on a dyadic log grid."""
from collections import Counter
from pathlib import Path
from flint import arb, ctx, fmpz_poly
from series import euler_coefficients

GRID = 256
PREC = 512
SCALE = 1 << PREC
NORM_LIMIT = 450
MIN_X = -4
MAX_X = 282

def lower(z):
    return int(z.lower().floor().unique_fmpz())

def upper(z):
    return int(z.upper().ceil().unique_fmpz())

def dyadic_ceil(exponent):
    return 1 << max(0,exponent)

def kernel_table(h, k_first, k_last):
    ctx.prec = 640
    two = arb(2)
    cut = 4*h
    start = -24*h-2-2*cut
    base_lo, base_hi = [], []
    elementary_scale = 1<<256
    for i in range(start,cut+1):
        term = (-arb.pi()*two**(arb(2*i)/h)).exp()*elementary_scale
        base_lo.append(max(0,lower(term)))
        base_hi.append(upper(term))
    cube_lo, cube_hi = fmpz_poly(base_lo)**3, fmpz_poly(base_hi)**3
    factor=8*(two.log()/h)**2 * SCALE/elementary_scale**3
    # The omitted tail of the upper convolution is <2^-440 on [-24,5].
    errorscale = 1<<(PREC-440)
    short_lo = [max(0,lower(factor*cube_lo[k+2-3*start])) for k in range(-24*h,5*h+1)]
    short_hi = [upper(factor*cube_hi[k-2-3*start])+errorscale for k in range(-24*h,5*h+1)]
    # Elementary Young bounds for y<2^-24 and y>32 respectively.
    for s,cap in [(arb(1)/4,64),(arb(8),1)]:
        assert 2*(3*arb.pi()/2)**(-3*s/2)*(3*s/4).gamma()**2 < cap
    lo,hi=[],[]
    for k in range(k_first,k_last+1):
        if k < -24*h:
            lo.append(short_lo[0])
            hi.append(upper(64*SCALE*two**(-arb(k)/(4*h))))
        elif k>5*h:
            lo.append(0)
            hi.append(upper(SCALE*two**(-arb(8*k)/h)))
        else:
            lo.append(short_lo[k+24*h])
            hi.append(short_hi[k+24*h])
    return lo,hi

def make_table(bins):
    h=GRID
    hist=dict(tuple(map(int,l.split())) for l in Path(bins).read_text().splitlines())
    hist_under=Counter()
    for j,n in hist.items():
        hist_under[j-(j!=h)] += n
    print('counting lower norm bins',flush=True)
    above=euler_coefficients(hist,h*NORM_LIMIT)
    print('counting upper norm bins',flush=True)
    below=euler_coefficients(hist_under,h*NORM_LIMIT)
    first,last=-MAX_X*h,(NORM_LIMIT-MIN_X)*h
    print('enclosing the cubic gamma kernel',flush=True)
    kl,ku=kernel_table(h,first,last)
    # Coefficient at last+j equals sum_i a_i K(i-j).
    L=fmpz_poly(above)*fmpz_poly(kl[::-1])
    U=fmpz_poly(below)*fmpz_poly(ku[::-1])
    lo=[];hi=[]
    for j in range(MIN_X*h,MAX_X*h+1):
        # For missing products Norm>=2^NORM_LIMIT, use C_8<1, zeta_K(2)<8.
        exp=PREC+3+8*(-(-j//h))-6*NORM_LIMIT
        lo.append(int(L[last+j]))
        hi.append(int(U[last+j])+dyadic_ceil(exp))
    return lo,hi

