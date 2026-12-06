import sys,gzip,pickle
from pathlib import Path
base,target=map(Path,sys.argv[1:])
sys.path.insert(0,str(base.resolve()))
import theta_bounds as t
t.MIN_X=-40;t.MAX_X=320
a,b=t.make_table(str(base/'blocks.tsv'))
with gzip.open(target,'wb',compresslevel=1) as z:pickle.dump((a,b),z)
print('Old two-sided theta table regenerated',len(a))
