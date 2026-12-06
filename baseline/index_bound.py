"""Certify the global order bound from the supplied block histogram."""
from pathlib import Path
from math import isqrt
from theta_bounds import make_table, GRID, MIN_X, SCALE
from histogram import D
def main():
    assert __debug__
    root=Path(__file__).resolve().parent
    lo,hi=make_table(root/'blocks.tsv')
    C=4
    last=(D**(GRID//2)).bit_length()-1+2*GRID
    assert last==72046
    smallest=10**12
    for j in range(last+1):
        low=lo[j-MIN_X*GRID]
        high=C*hi[j+1-4*GRID-MIN_X*GRID]
        assert low>high>0
        smallest=min(smallest,(10**6*low)//high)
    assert smallest==2037052
    difference=low-high
    bound=306303*(C-1)*(isqrt(D)+1)*SCALE//(2500*difference)
    regulator_product=difference//(4*(C-1)*SCALE)
    assert bound==32523022838639 and 2**44<bound<2**45
    assert regulator_product==1232435709273460192211860157110704732899752172805005870705722049981559315
    print('cells',last+1,'minimum lower ratio, rounded down in millionths',smallest)
    print('index upper bound',bound,'joint lower bound',regulator_product)
    print('class 2-rank upper',21+bound.bit_length()-1,'curve rank upper',76)
if __name__=='__main__':main()
