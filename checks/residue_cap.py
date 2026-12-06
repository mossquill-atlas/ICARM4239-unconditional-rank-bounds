"""Strip-positive log comparison and exact bounds for the known prime intervals."""
import sys, math
from pathlib import Path
from flint import arb, ctx
ctx.prec=136
K=[1,2,3,4,5,6,8,10,12,16,20,26,32,40,52,70,90,120]
raw=[229894,-2069969,4000000,4000000,-3576916,-4000000,-593357,4000000,1952936,-4000000,-1323368,4000000,278276,-4000000,2882467,-811178,-19259,50473]
raw[2]+=10**6-sum(raw)
# One part per thousand of a single positive shift leaves strict margins in both tests.
coef=[999*x for x in raw];coef[2]+=10**6
den=1000*10**6
weights=[arb(x)/den for x in coef];a=[arb(k)/100 for k in K]
A=[u*u-1 for u in a];B=[u*u+2*u for u in a]
one=arb(1)
def val(z):
    return sum(c*((u*z).log1p()+(v*z).log1p()) for c,u,v in zip(weights,A,B))-(-z).log1p()
def deriv_regular(z):
    return sum(c*(u/(1+u*z)+v/(1+v*z)) for c,u,v in zip(weights,A,B))
# Each candidate interval is dyadic and has exact representable endpoints.
def positive_zero_pairs():
    todo=[(0,1)]; count=0
    while todo:
        l,n=todo.pop();lo=arb(l)/n;hi=arb(l+1)/n
        z=arb(2*l+1)/ (2*n); box=lo.union(hi); count+=1
        if l+1==n:
            if deriv_regular(box)+1/(1-lo)>0 and (not l or val(lo)>0):continue
        else:
            dv=deriv_regular(box)+1/(1-box)
            if dv>0 and (l==0 or val(lo)>0):continue
            if val(z)-abs(dv)/(2*n)>0:continue
        assert n<2**40
        todo.extend(((2*l,2*n),(2*l+1,2*n)))
    return count
def positive_prime_tail():
    # x=exp(-t/100) with t>=29 log 2. Remove the positive factor x.
    assert arb(2)**(-arb(29)/100)<arb(819)/1000
    terms=dict(zip(K,weights))
    todo=[(0,1)]; count=0
    while todo:
        l,n=todo.pop();box=arb(l).union(arb(l+1))*arb(819)/(1000*n)
        # Evaluate a dyadic interval by Horner in fixed exponent order.
        p=arb(0)
        for k in range(max(K),0,-1):
            p=p*box+terms.get(k,0)
        count+=1
        if p>0:continue
        assert n<2**32
        todo.extend(((2*l,2*n),(2*l+1,2*n)))
    return count
def compute(baseline):
    import json
    D=int(json.loads((baseline/'field/inputs.json').read_text())['D'])
    bins=[]
    for line in (baseline/'residue/splitting.tsv').read_text().splitlines():
        p,fs=line.split()
        if fs!='111':bins.append((int(p),int(p),[(fs,1)]))
    for ln in (baseline/'residue/large_splitting.tsv').read_text().splitlines():
        lo,hi,_,n2,n3=map(int,ln.split());bins.append((lo,hi,[('12',n2),('3',n3)]))
    bins=[(arb(lo).log(),arb(hi).log(),items) for lo,hi,items in bins]
    cap=arb(0)
    for u,c in zip(a,weights):
        s=1+u
        base=u*arb(D).log()/2-u*arb.pi().log()+2*((s/2).lgamma()-(one/2).lgamma())+2*s.zeta().log()
        for lo,hi,items in bins:
            # Each correction is minus a sum of nonnegative trace deficits.
            # It is therefore decreasing as a function of x. The input log(p)
            # bound depends on the sign of the outside coefficient.
            x=(-s*(hi if c>0 else lo)).exp()
            v1=(-x).log1p()
            for shape,nn in items:
                if not nn: continue
                if shape=='12':term=v1-x.log1p()
                elif shape=='3':term=3*v1-(-x**3).log1p()
                else:term=3*v1-sum((-x**int(f)).log1p() for f in shape)
                base+=nn*term
        cap+=c*base
    return cap.exp()
if __name__=='__main__':
    print('strip nodes, Euler nodes',positive_zero_pairs(),positive_prime_tail(),flush=True)
    bound=compute(Path(sys.argv[1]))
    print('residue cap',bound,flush=True)
