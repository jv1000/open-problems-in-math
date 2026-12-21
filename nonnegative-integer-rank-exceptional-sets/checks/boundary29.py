"""Exact cutoff at 440. No third-party modules."""
from itertools import combinations,product
from prime29 import det,mm,tr,shift,trial,solve

def lower():
    n=439
    assert all(n%p for p in range(2,21))
    X=shift(n)
    H=[r[:3] for r in X[:3]]
    assert (H[0][0]*H[1][1]-H[0][1]**2)%29==18 and det(H)==439*29**2
    rows=[]
    for a,b,c in product(range(30),repeat=3):
        if not 0<=a+b-c<=29:continue
        s,r=divmod(3*a+25*b+c,29)
        if r or not 1<=s<=27:continue
        x=-(a-s)-6*(b-s)
        y=-(a-s)-7*(b-s)
        if (s-n*(-7*x-8*y))%29:continue
        rows.append((a,b,c,a+b-c))
    count=0
    for B in combinations(rows,3):
        if abs(det([row[:3] for row in B]))!=29**2:continue
        count+=1
        A=[solve(tr(B)[:3],r[:3]) for r in X]
        assert not all(A)
    print('N=439. Candidate rows:',len(rows),'determinant survivors:',count,'nonnegative integral solutions: 0')

def upper(n):
    if n==443:
        A=[[15,17,30],[33,15,13],[16,17,28],[32,15,15]]
        B=[[5,4,1,8],[9,20,24,5],[10,1,3,8]]
        assert mm(A,B)==shift(n)
        return
    for p in range(2,n+1):
        if n%p or p%29==0:continue
        q=n//p
        for R,q0 in [(699,1),(15,29),(2,841)]:
            a=R+(p-R)%29
            k,A,B,s,t=trial(a,q0)
            Ap=[[x+(p-a)//29*b for x,b in zip(row,t)] for row in A]
            Bp=[[b+(q-q0)*u for b in row] for u,row in zip(s,B)]
            if min(map(min,Ap+Bp))>=0:
                assert mm(Ap,Bp)==shift(n)
                return
    raise AssertionError(n)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Run without -O')
    lower()
    for n in range(440,699):upper(n)
    print('N=440 through 698. All 259 products verified.')
