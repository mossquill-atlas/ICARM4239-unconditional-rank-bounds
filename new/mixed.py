from pathlib import Path
from flint import arb,arb_series,ctx
import json,sys
ctx.prec=165
d=10**6; selection=json.loads(Path(__file__).with_name('mixraw.json').read_text())
c=dict(selection[0]);c[2]+=d-sum(c.values())
# Blend in one positive log shift at the smallest selected shift to give strict margins.
mix=1
c={k:(1000-mix)*v for k,v in c.items()};c[2]+=mix*d
v={k:(1000-mix)*v for k,v in selection[1]}
den=1000*d
cc={k:arb(i)/den for k,i in c.items()};dd={k:arb(i)/den for k,i in v.items()}
assert sum(c.values())==den
ab=sorted(set(cc)|set(dd))
Z={k:(arb(k)/100,(arb(k)/100)**2-1,(arb(k)/100)**2+2*arb(k)/100) for k in ab}
def f(z):
    ans=-(-z).log1p()
    for k,c in cc.items():
        a,A,B=Z[k];ans+=c*((A*z).log1p()+(B*z).log1p())
    for k,v in dd.items():
        a,A,B=Z[k];ans+=2*v*z*(a/(1+A*z)+(1+a)/(1+B*z))
    return ans
def df0(z):
    s=0
    for k,c in cc.items():
        a,A,B=Z[k];s+=c*(A/(1+A*z)+B/(1+B*z))
    for k,v in dd.items():
        a,A,B=Z[k];s+=2*v*(a/(1+A*z)**2+(1+a)/(1+B*z)**2)
    return s
def strip():
    stack=[(0,1)];count=0
    while stack:
        i,n=stack.pop();l=arb(i)/n;h=arb(i+1)/n;z=(l+h)/2;box=l.union(h);count+=1
        dv=df0(box)
        if i+1==n:
            if dv+1/(1-l)>0 and (i==0 or f(l)>0):continue
        else:
            dv+=1/(1-box)
            if dv>0 and (i==0 or f(l)>0):continue
            if f(z)-abs(dv)/(2*n)>0:continue
        if n>=2**32:raise ValueError(('strip',i/n,f(z)))
        stack.extend([(2*i,2*n),(2*i+1,2*n)])
    return count
def tail():
    # x=exp(-t/100) <= 819/1000. Divide by x^2. Horner returns a polynomial and its derivative.
    X=arb(819)/1000
    assert arb(2)**(-arb(29)/100)<X
    def val(k,z):return sum(c*z**(i-2) for i,c in k.items())
    def der(k,z):return sum(c*(i-2)*z**(i-3) for i,c in k.items() if i>2)
    stack=[(0,1)];count=0
    while stack:
        i,n=stack.pop();l=X*i/n;h=X*(i+1)/n;z=(l+h)/2;b=l.union(h);count+=1
        if i==0:
            if h<arb(1)/4:
                # |x^j log x| <= h^j |log h| whenever h<1/4, j>=1.
                if cc[2]-sum(abs(c)*h**(k-2) for k,c in cc.items() if k>2)-100*sum(abs(v)*h**(k-2)*abs(h.log()) for k,v in dd.items())>0:continue
        else:
            dz=der(cc,b)+100*(b.log()*der(dd,b)+sum(v*b**(k-3) for k,v in dd.items()))
            cen=val(cc,z)+100*z.log()*val(dd,z)
            if cen-abs(dz)*(h-l)/2>0:continue
        if n>=2**32:raise ValueError(('prime',i/n))
        stack.extend([(2*i,2*n),(2*i+1,2*n)])
    return count
def bound(base):
    D=int(json.loads((base/'field/inputs.json').read_text())['D']);pi=arb.pi()
    bins=[]
    for ln in (base/'residue/splitting.tsv').read_text().splitlines():
        p,sh=ln.split()
        if sh!='111':
            l=arb(int(p)).log();bins.append((l,l,[(sh,1)]))
    for ln in (base/'residue/large_splitting.tsv').read_text().splitlines():
        l,h,_,n,m=map(int,ln.split());bins.append((arb(l).log(),arb(h).log(),[('12',n),('3',m)]))
    S=arb(0)
    for k in ab:
        a,A,B=Z[k];s=1+a;zs=arb_series([s,1],2).zeta()
        c=cc.get(k,arb(0));v=dd.get(k,arb(0))
        baseL=a*arb(D).log()/2-a*pi.log()+2*((s/2).lgamma()-(arb(1)/2).lgamma())+2*zs[0].log()
        baseD=arb(D).log()/2-pi.log()+(s/2).digamma()+2*zs[1]/zs[0]
        for lo,hi,items in bins:
            if c!=0:
                x=(-s*(hi if c>0 else lo)).exp();l1=(-x).log1p()
                for sh,n in items:baseL+=n*(3*l1-sum((-x**int(f)).log1p() for f in sh))
            if v!=0:
                x=(-s*(lo if v>0 else hi)).exp();t=hi if v>0 else lo
                for sh,n in items:baseD+=n*t*(3*x/(1-x)-sum(int(f)*x**int(f)/(1-x**int(f)) for f in sh))
        S+=c*baseL+v*baseD
    return S.exp()
if __name__=='__main__':
    s=strip();t=tail();print('strip and tail nodes',s,t,flush=True)
    b=bound(Path(sys.argv[1]));assert b<arb(1070082)/10000;print('mixed residue bound',b)
