"""Finite control for the mod-four representation comparison. Plain Python."""
from itertools import permutations,product
def plus(a,b,p):return tuple((x+y)%p for x,y in zip(a,b))
def scale(c,a,p):return tuple(c*x%p for x in a)
def mul(a,b,p):return tuple(sum(a[2*i+k]*b[2*k+j] for k in range(2))%p for i in range(2) for j in range(2))
def det(a,p):return (a[0]*a[3]-a[1]*a[2])%p
def inv(a,p):return scale(pow(det(a,p),-1,p),(a[3],-a[1],-a[2],a[0]),p)
I=(1,0,0,1);std={}
for perm in permutations(range(3)):
 s=tuple(int(perm[c]==r)-int(perm[2]==r) for r in range(2) for c in range(2))
 std[scale(1,s,2)]=scale(1,s,4)
G=[a for a in product(range(4),repeat=4) if det(a,2)]
def red(g):return scale(1,g,2)
def model(g):return scale(det(g,4),std[red(g)],4)
def t(g):return tuple(((v-i)%4)//2 for v,i in zip(mul(g,inv(model(g),4),4),I))
K=[g for g in G if red(g)==I]
for g in G:
 assert red(model(g))==red(g)
 for h in G:
    gh=mul(g,h,4);assert model(gh)==mul(model(g),model(h),4)
    assert t(gh)==plus(t(g),mul(mul(red(g),t(h),2),inv(red(g),2),2),2)
assert len(G)==96 and len({t(g) for g in K})==16
for g in K:
 x=tuple(((v-i)%4)//2 for v,i in zip(g,I))
 assert t(g)==plus(x,scale(x[0]+x[3],I,2),2)
N=(0,1,0,0);o={mul(mul(red(g),N,2),inv(red(g),2),2) for g in G}
V={(0,0,0,0)}
for a in o:V|={plus(x,a,2) for x in V}
assert len(o)==3 and len(V)==8 and all(x[0]==x[3] for x in V)
print('96 mod-four matrices, 9216 crossed identities, all 16 kernel images and the trace-zero conjugate span verified.')

# A fully enumerated joint lift for d=1, including independent elliptic and model kernels.
from collections import deque
def act(g,x):return ((g[0]*x[0]+g[1]*x[1])%4,(g[2]*x[0]+g[3]*x[1])%4)
def tsum(x,y):return tuple((i+j)%4 for i,j in zip(x,y))
def comp(A,B):
 x,y,g=A;u,v,h=B
 return tsum(x,act(g,u)),tsum(y,act(model(g),v)),mul(g,h,4)
o=(0,0);id=(o,o,I)
gens=[(o,o,g) for g in [(1,1,0,1),(0,3,1,0),(3,0,0,1)]]+[(x,x,I) for x in [(1,0),(0,1)]]
seen={id};todo=deque([id])
while todo:
 h=todo.popleft()
 for g in gens:
  k=comp(h,g)
  if k not in seen:seen.add(k);todo.append(k)
assert len(seen)==6144 and all(all((a-b)%2==0 for a,b in zip(x,y)) for x,y,g in seen)
kernel=[(x,y) for x,y,g in seen if g==I and not any(i%2 for i in x)]
assert len(kernel)==16 and len({tuple((a-b)%4 for a,b in zip(x,y)) for x,y in kernel})==4
print('Complete one-class affine control: 6144 elements, 16-element joint kernel above the quadratic data and four difference values.')
