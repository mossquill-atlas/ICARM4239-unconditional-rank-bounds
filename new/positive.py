from fractions import Fraction as F
from math import lcm, factorial, isqrt
import gzip,pickle,json,sys
from pathlib import Path
from flint import arb,ctx
from seed_fft import D,H,L,N
ctx.prec=160
J=[1,4,7,10,16]
w=[26179896,-41353344,16435934,-277701,15215]
assert sum(w)==10**6
C=[1<<j for j in J]
co=[F(m,10**6*(c-1)) for m,c in zip(w,C)]
den=lcm(*(u.denominator for u in co)); a=[int(den*x) for x in co]
A=sum(abs(u)*(c+1) for c,u in zip(C,co))
W=1<<120
UNIT=den*W
def ce(x):return -(-x.numerator//x.denominator)
errsamp=ce(A*UNIT/(1<<74))
def main():
    nums=pickle.load(gzip.open(sys.argv[1],'rb'))
    m=16
    # Upper bound for the m-th derivative divided by H^m, from the Mellin integral.
    rem=arb(A.numerator)/A.denominator*3*arb(6).exp()/arb.pi()*factorial(m)*(arb(2).log()/H)**m/(3*arb.pi()/4)**(m+1)
    errR=int((rem*UNIT).ceil().unique_fmpz())
    def sample(i):
        return sum(x*(c*nums[(i+j*H)%N]-nums[(i-j*H)%N]) for j,c,x in zip(J,C,a))
    start=-16*H
    end=(D**(H//2)).bit_length()-1
    vals=[sample(i) for i in range(start,end+m)]
    init=vals.copy()
    # Newton interpolation on nodes k..k+m-1. For 0<=v<=1, |binom(v,l)|<=1.
    # For l=1 use the smaller of the two endpoint values.
    lows=vals[:len(vals)-m+1]; totalerr=(2**m)*errsamp+errR
    for order in range(1,m):
        vals=[y-x for x,y in zip(vals,vals[1:])]
        lows=[l+(min(0,x) if order==1 else -abs(x)) for l,x in zip(lows,vals)]
    lows=[l-totalerr for l in lows]
    print('bounds',start,end,'failed',sum(x<=0 for x in lows),'min',min(lows)/UNIT,'loc',(start+lows.index(min(lows)))/H)
    assert min(lows)>0
    # Exact target point can be enclosed more sharply than the full final cell.
    z=arb(D).log()/ (2*arb(2).log());v=H*z-end
    assert 0<v<1
    seq=init[-m:]; c=arb(1); S=arb(0)
    for i in range(m):
        S+=c*seq[0];c*= (v-i)/(i+1)
        seq=[v-u for u,v in zip(seq,seq[1:])]
    tl=int((S-totalerr).lower().floor().unique_fmpz()); assert tl>=lows[-1] or tl>0
    bound=1098753*UNIT//(10000*tl)
    assert bound < 2**44
    # f(z) is the coefficient normalized by t. At t<=2^-16 the only largest dilation is positive.
    assert co[-1]>0 and A*F(1,1<<150)<co[-1]
    # 64^{2/3}=16, 45 pi >150 log 2.
    assert 45*arb.pi()>150*arb(2).log()
    rec=dict(grid=[start,end],cells=len(lows),degree=m-1,weights=w,exponents=J,
        normalized_denom=str(UNIT),mass_numer_at_target=str(tl),error_numer=str(totalerr),
        min_numer=str(min(lows)),min_cell=start+lows.index(min(lows)),
        exact_Q_cap_unit=bound,old_full_index=29166192392029)
    if len(sys.argv)>2:
        from collections import Counter
        import array,bisect
        sq=array.array('I'); data=Path(sys.argv[2]).read_bytes();sq.frombytes(data);assert sys.byteorder=='little'
        # p unique per row, multiple distinct prime ideals can occur.
        assert len(sq)==456601 and sum(w%4 for w in sq)==583495
        gain=0
        # i=floor(H log2(sqrt(D)/p^2)), certified by integer shifted comparisons.
        dH=D**(H//2)
        for word in sq:
            p=word//4; power=p**(2*H)
            i=int(end-2*H*__import__('math').log2(p)); shifted=power<<i
            while shifted>dH:i-=1;shifted>>=1
            while (shifted<<1)<=dH:i+=1;shifted<<=1
            assert shifted<=dH<2*shifted
            gain+=((word%4)*lows[i-start])//(p*p)
        ecap=(F(1098753*UNIT,10000)/(tl+gain)).__floor__()
        rec['signed_square_gain_over_sqrtD_lower']=str(float(F(gain,UNIT)))
        rec['squares_Q_cap']=ecap
        if len(sys.argv)>4:
            from mass_codes import measure
            measure(lows,start,tl,UNIT,gain,ecap)
    Path('results_positive.json').write_text(json.dumps(rec,indent=2)+'\n')
    print(rec)
if __name__=='__main__':main()
