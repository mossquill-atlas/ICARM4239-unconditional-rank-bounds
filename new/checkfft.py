from pathlib import Path
import pickle,gzip,sys
import seed_fft as m
m.H=64;m.L=2048;m.N=m.H*m.L;m.R=34
b=m.moments(Path(sys.argv[1]));other=m.construct(b,Path(sys.argv[2]))
v=pickle.load(gzip.open(sys.argv[3],'rb'))
ids=range(-30*m.H,301*m.H)
mxd=max(abs(other[i%len(other)]-v[(2*i)%len(v)]) for i in ids)
assert mxd <2**47
print('independently re-binned Fourier check at',len(ids),'sites; maximum scaled discrepancy',mxd,'units of 2^-120')
