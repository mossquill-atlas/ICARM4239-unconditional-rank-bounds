"""Check a primitive unit constraint from the public signed relations and local arithmetic."""
import gzip
import json
import math
import sys
from collections import Counter
from pathlib import Path
from itertools import combinations_with_replacement
from fractions import Fraction
from from_public import a,b,c,d,denom,PUBLIC_HASH
import hashlib

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT/'field'))
import check as field

# The reciprocal simple root h gives the quadratic factor T^2+u*T+v.
# The two other reciprocal roots are -u/2 +/- i*sqrt(v-(u/2)^2).
M=1<<160
h=0
for _ in range(10):
    h=(h-(((d*h+c)*h+b)*h+a)*pow((3*d*h+2*c)*h+b,-1,M))%M
assert h%2==0 and (((d*h+c)*h+b)*h+a)%M==0
u=(c*pow(d,-1,M)+h)%M
v=(b*pow(d,-1,M)+h*u)%M
assert u%2==0
sq=(v-(u//2)**2)%M
assert sq%8==1
s=1
for k in range(3,155):
    if ((s*s-sq)>>k)&1:
        s+=1<<(k-1)
Q=1<<150
assert (s*s-sq)%Q==0
rec=(-u//2%Q,s%Q)

def add(x,y,m):
    return ((x[0]+y[0])%m,(x[1]+y[1])%m)

def times(x,y,m):
    return ((x[0]*y[0]-x[1]*y[1])%m,(x[0]*y[1]+x[1]*y[0])%m)

def scale(x,t,m):
    return (x[0]*t%m,x[1]*t%m)

def quadratic_norm(x):
    return x[0]*x[0]+x[1]*x[1]

def v2(z):
    return ((z & -z).bit_length()-1) if z else 999

alpha=scale((rec[0],-rec[1]),pow(quadratic_norm(rec),-1,Q),Q)
assert times(alpha,rec,Q)==(1,0)
gam=add((-c%Q,0),scale(rec,-d,Q),Q)
bet=scale(alpha,a,Q)
simple_beta=(-b-c*h-d*h*h)%Q
simple_gamma=(-c-d*h)%Q

def radicand_data(z,H):
    # Check the exact ideal square. Together with integrality of the six
    # pairwise quotients and equal ideal norms this proves equality.
    assert all(all(n.denominator==1 for n in field.coords(H,field.ring(t,col)))
               for t in (field.bb,field.gg) for col in field.transpose(H))
    assert field.det(H)>0 and field.det(H)**2==abs(field.det(field.M(z)))
    quot=[]
    cols=field.transpose(H)
    for i,j in combinations_with_replacement(range(3),2):
        coeff=field.coords(field.M(z),field.ring(cols[i],cols[j]))
        assert all(val.denominator==1 for val in coeff)
        if i==j:
            quot.append(tuple(map(int,coeff)))
    return z,quot

def algebraic_images(w):
    x,y,z=w
    ram=add((x%Q,0),add(scale(bet,y,Q),scale(gam,z,Q),Q),Q)
    return (x+y*simple_beta+z*simple_gamma)%Q,ram

def unit_images(quot):
    images=[algebraic_images(col) for col in quot]
    simple=next(x for x,_ in images if x%2)
    ram=next(y for _,y in images if quadratic_norm(y)%2)
    return simple,ram

def local_class(x):
    # 256-adic-coordinate residues give ramified precision 16. Modulo
    # (1+i)^5 already determines a unit squareclass in Q_2(i).
    return x[0]%256,x[1]%256
units=[(x,y) for x in range(256) for y in range(256) if (x+y)%2]
squares={times(z,z,256):z for z in units}

def ram_part(z):
    k=min(v2(z[0]),v2(z[1]))
    assert k+10<150
    x,y=z[0]>>k,z[1]>>k
    if x%2==y%2:
        v=2*k+1
        x,y=(x+y)//2,(y-x)//2
    else:
        v=2*k
    # pi^2=2*i; divide also by i^k to normalize by pi^v.
    return v,times((x%256,y%256),[(1,0),(0,-1),(-1,0),(0,1)][k%4],256)

def rational_part(x):
    k=v2(x)
    assert k+6<150
    return k,(x>>k)%8

def width(bits):
    return sum((x.bit_count() for x in bits))

def main(public,labels_path):
    assert hashlib.sha256(public.read_bytes()).hexdigest()==PUBLIC_HASH
    with public.open('rb') as f:
        f.seek(0)
        obj=json.loads(gzip.GzipFile(fileobj=f).read())
    rows=obj['relations']
    del obj
    codes=(ROOT/'certs/unit_selector.bin').read_bytes()
    assert len(rows)==1453304 and len(codes)==(len(rows)+7)//8 and width(codes)==726708
    exts=field.ext['extensions'][:21]
    comparator=json.loads((ROOT/'certs/comparator.json').read_text())
    all_data=[radicand_data(x['w'],x['I']) for x in exts]
    all_data.append(radicand_data(comparator['z'],comparator['I']))
    # The comparator is the second ordinary radical times the point radicals 1 and 4.
    pt_radicals=[]
    theta0=69345328290585331063216490508145682
    for j in [0,3]:
        x=Fraction(field.data['points'][j][0])
        pt_radicals.append((4*(x.numerator-theta0*x.denominator),5*x.denominator,0))
    assert tuple(comparator['z'])==field.ring(field.ring(exts[1]['w'],pt_radicals[0]),pt_radicals[1])
    assert field.signmask(pt_radicals[0],field.row['roots'])==field.signmask(pt_radicals[1],field.row['roots'])
    simple_word=ram_word=0
    for j,(_,quot) in enumerate(all_data):
        simp,ram=unit_images(quot)
        r=local_class(ram)
        if j==21:
            assert simp%8==1 and times(r,(0,1),256) in squares
            continue
        assert simp%8 in (1,5)
        simple_word+=int(simp%8==5)<<j
        if r not in squares:
            assert times(r,(5,0),256) in squares
            ram_word+=1<<j
    assert (simple_word,ram_word)==(0,343218)
    bits=26;mask=(1<<bits)-1
    with gzip.open(labels_path,'rt') as f:
        support={ (int(p)<<bits)|int(t) for p,t in (l.split(':') for l in f)}
    assert len(support)==1453301
    special=(15389161<<bits)|12840333
    fix=json.loads((ROOT/'certs/repair.json').read_text())
    xx=fix['x']; assert fix['y']==1
    assert math.prod(p**e for p,e in fix['factorization'])==abs(((a*xx+b)*xx+c)*xx+d)
    repair=Counter({(p<<bits)|p:-e for p,e in denom.items()})
    for p,e in fix['factorization']:
        repair[(p<<bits)|(xx%p)]+=e
    assert special not in support and repair[special]==1
    assert all(x in support or x==special for x,n in repair.items() if n)
    support.add(special)
    # Rational row labels are read from the support and checked for total degree 3.
    rational_primes={int(row[2:]) for j,row in enumerate(rows)
                     if (codes[j//8]>>(j%8))&1 and row.startswith('f:')}
    fibers={p:[] for p in rational_primes}
    for code in support:
        p,t=code>>bits,code&mask
        if p not in fibers:
            continue
        if t==p:
            e=1 if b%p else 2 if c%p else 3
        else:
            e=1 if ((3*a*t+2*b)*t+c)%p else 2 if (3*a*t+b)%p else 3
        fibers[p].append((code,e))
    assert all(sum(e for _,e in terms)==3 for terms in fibers.values())
    vals=Counter()
    signs=0;simple_v=ram_v=0;simple_prod=1;ram_prod=(1,0);affine=0
    hval,hunit=rational_part(h)
    roots=field.row['roots']
    for j,row in enumerate(rows):
        if not (codes[j//8]>>(j%8))&1:
            continue
        left,right=row.split(':')
        if left=='f':
            x,y=int(right),0
            for code,e in fibers[x]:
                vals[code]+=e
        else:
            affine+=1
            x,y=map(int,left.split(','))
            for p,e in Counter(int(t,16) for t in right.split(',') if t).items():
                lab=(x*pow(y,-1,p))%p if y%p else p
                vals[(p<<bits)|lab]+=e
        if y:
            for i,(l,r) in enumerate(roots):
                leftsign=x-y*l;rightsign=x-y*r
                if leftsign*rightsign>0:
                    neg=leftsign<0
                else:
                    numerator=((a*x+b*y)*x+c*y*y)*x+d*y**3
                    # On (l,r), F(T) has the sign of F(l) exactly to the left of the root.
                    t=Fraction(x,y)
                    if t<=l:neg=(y>0)
                    elif t>=r:neg=(y<0)
                    else:neg=((numerator>0)==(field.poly(l)>0)) if y>0 else ((-numerator>0)!=(field.poly(l)>0))
                signs^=int(neg)<<i
        elif x<0:
            signs^=7
        n,unit=rational_part((x*h-y)%Q)
        simple_v+=n-hval
        simple_prod=(simple_prod*unit*hunit)%8
        n,unit=ram_part(((x-y*alpha[0])%Q,(-y*alpha[1])%Q))
        ram_v+=n;ram_prod=times(ram_prod,unit,256)
    for p,e in denom.items():
        vals[(p<<bits)|p]-=e*affine
    assert all(n%2==0 and code in support for code,n in vals.items() if n)
    assert vals[(2<<bits)|2]==simple_v and vals[(2<<bits)|1]==ram_v
    assert signs==3 and simple_prod==1 and ram_prod in squares
    root=squares[ram_prod]
    norm=quadratic_norm(root)%8
    hilbert_bit=int(norm in (3,5))  # (Norm(root),2)_Q2; (Norm(pi),2)=(2,2)=+1.
    localword=0
    for code,n in vals.items():
        if n%4!=2:
            continue
        p,t=code>>bits,code&mask
        if p==2:
            localword^=simple_word if t==2 else ram_word
            continue
        be,ga=((-b)%p,(-c)%p) if t==p else ((a*t)%p,((a*t+b)*t)%p)
        for j,(z,quot) in enumerate(all_data):
            u=(z[0]+be*z[1]+ga*z[2])%p
            if not u:
                for g in quot:
                    u=(g[0]+be*g[1]+ga*g[2])%p
                    if u:break
                assert u
            if pow(u,(p-1)//2,p)==p-1:
                localword^=1<<j
    assert localword%2**21==0
    assert hilbert_bit^(localword>>21)==0
    print('half-ideal ordinary word',localword%2**21,'real signs',signs,
          'ramified dyadic and odd Hilbert bits',hilbert_bit,localword>>21)
    print('Validated the primitive unit constraint and both dyadic Frobenius words.')
if __name__=='__main__':
    main(Path(sys.argv[1]),Path(sys.argv[2]))
