"""Exact arithmetic for Figure 1. Rank exclusion at 439 uses Proposition 2.2."""
from prime29 import shift, mm, det
from fractions import Fraction

if not __debug__:
    raise RuntimeError("Enable assertions")
C = [[0,1,1],[1,0,1],[1,1,0],[0,0,2]]
D = [[205,221,211,215],[303,206,292,217],[220,219,216,223]]
assert det(C[:3]) == 2 and all(sum(r)==2 for r in C)
assert min(map(min,C))>=0
for n in (438,439,440):
    right = [[z+Fraction(n-438,2) for z in row] for row in D]
    assert mm(C,right)==shift(n)
    assert det([row[:3] for row in shift(n)[:3]])==29**2*n
    assert all(x>0 and x.denominator==(2 if n==439 else 1) for row in right for x in row)
    print(n, 'first two entries:', *right[0][:2], 'product verified')
for a,b,c in zip(shift(438),shift(439),shift(440)):
    assert all(x+z==2*y for x,y,z in zip(a,b,c))
print('Midpoint verified. For exclusion of all other factors use Proposition 2.2.')
