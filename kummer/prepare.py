from field import *
from hashlib import sha256
from collections import Counter
import gzip
X=load(old/'base/parity_reduction.json')
labels=(old/'work/labels.txt').read_text().splitlines()
assert len(labels)==len(set(labels))==1453301 and all(l.count(':')==1 for l in labels)
extra='15389161:12840333'
assert extra not in set(labels)
assert [l for l in labels if l.startswith('2:')]==['2:1','2:2']
ms=[tuple(v) for v in X['marked_labels']]
assert (239,129) in ms and len(ms)==21
other=list(sorted((int(s.split(':')[0]),int(s.split(':')[1])) for s in labels if int(s.split(':')[0])<1000))
probes=ms+[t for t in other if t not in ms and a*D%t[0]!=0][:43]
assert len(probes)==len(set(probes))==64
assert all(a*D%p and ((a*x+b)*x*x+c*x+d)%p==0 for p,x in probes)
dump('probes.json',probes);(r/'work/probes.txt').write_text(''.join(f'{p} {t}\n' for p,t in probes))
(r/'work/abcd.txt').write_text(' '.join(map(str,(a,b,c,d)))+'\n')
out=[];mask=[]
for ex in X['extensions'][:21]:
    tab=quotient(ex['w'],ex['I']);out.append(tab);mask.append(ex['mask'])
dump('matrix_quotients.json',out)
(r/'work/diag.txt').write_text('\n'.join(' '.join(map(str,t[j])) for t in out for j in [0,3,5])+'\n')
# The residue of (w/h^2-1)/4 at the dyadic branch gives the unramified Artin bit.
dy=[]
for p,rt in [(2,1),(2,2)]:
    wr=0
    for j,ex in enumerate(X['extensions'][:21]):
        h=sp.Matrix(ex['h']);u=(mul(h)**2).inv()*sp.Matrix(ex['w'])
        y=(u-sp.Matrix([1,0,0]))/4
        assert all(t.q%2 for t in y);v=residue(p,rt,[int(t.p)%2 for t in y]);wr|=v<<j
    dy.append(wr)
dump('dyadic_words.json',dy)
(r/'work/dyadic.txt').write_text(' '.join(map(str,dy))+'\n')
rec=bound();assert not sp.integer_nthroot(D,2)[1]
dump('bounds.json',rec)
print('Trace bound',rec['trace'],'coefficient bits',rec['z_bits'],'HNF bits',rec['HNF_bits'],'quotient bits',rec['Q_bits'],'closure',rec['closure_bits'])
