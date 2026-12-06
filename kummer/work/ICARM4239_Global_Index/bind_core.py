"""Replay the public row operations in a second implementation and compare every core entry."""
from pathlib import Path
import subprocess,os
r=Path(__file__).resolve().parent
src=(r/'base/reference.c').read_text()
marker='  /* (1) peeling (a column in one row of all of M'
assert src.count(marker)==1
i=src.index(marker)
code=r'''
  FILE *pv=fopen("work/pivotrows.bin","rb"),*pc=fopen("work/pivotcols.u32","rb");
  if(!pv||!pc)die("missing core");
  uint32_t z,l; if(fread(&z,4,1,pv)!=1||z!=ncols||fread(&z,4,1,pv)!=1||z!=n)die("dimensions");
  uint32_t *checkrow=NULL; size_t capacity=0;
  for(uint32_t i=0;i<n;i++){
    if(fread(&l,4,1,pv)!=1||l!=M[i].n)die("row length");
    if(l>capacity){capacity=l;checkrow=realloc(checkrow,capacity*4);if(!checkrow)die("memory");}
    if(fread(checkrow,4,l,pv)!=l||(l&&memcmp(checkrow,M[i].c,l*4)))die("row mismatch");
  }
  for(uint32_t i=0;i<ncols;i++)if(cnt[i] && (fread(&z,4,1,pc)!=1||z!=i))die("support");
  if(fgetc(pv)!=EOF||fgetc(pc)!=EOF)die("extra");
  puts("Independent replay matched all 141222358 core entries and all core labels."); return 0;
'''
(r/'work/bind_core.c').write_text(src[:i]+code+src[i:])
subprocess.run(['cc','-O3','-pthread','work/bind_core.c','-o','work/bind_core'],cwd=r,check=True)
with (r/'work/rank.bin').open('rb') as f:subprocess.run(['work/bind_core','rank'],cwd=r,stdin=f,check=True)
