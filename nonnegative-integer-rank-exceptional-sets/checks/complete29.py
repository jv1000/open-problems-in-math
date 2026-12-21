"""Determine all ranks for 13 <= N < 440. Only Python integers are used."""
from itertools import combinations, product
from math import comb,gcd
from pathlib import Path
import json
from prime29 import det, dot, mm, shift, solve, tr, trial

# This list specifies which inputs must pass the impossibility test.
# EVERY other input must instead supply a product, apart from the proved power.
SPORADIC = [*range(13,25),26,27,31,33,37,41,43,47,49,51,53,57,59,61,67,69,
            71,73,87,89,93,103,107,109,113,127,149,157,163,167,169,211,223,
            227,263,281,379,397,439]
def verify(n,A,B):
    assert len(A)==len(B[0])==4 and len(B)==3
    assert all(len(r)==3 for r in A) and all(len(r)==4 for r in B)
    assert all(type(x)==int and x>=0 for row in A+B for x in row)
    assert mm(A,B)==shift(n)

def special(j):
    t=[2,3,23]
    s=[118,10,25]
    A=[[7,18,5],[2,2,35],[7,13,7],[2,7,33]]
    B=[[10,3,13,0],[3,0,1,2],[0,1,0,1]]
    A=[[a+j*k for a,k in zip(row,t)] for row in A]
    N=39+29*j
    assert gcd(*t)==gcd(*s)==1 and dot(t,s)==841
    assert mm([[3,25,1]],A[:3])==[[N*k for k in t]]
    assert mm([[3,25,1]],tr(B)[:3])==[s]
    assert mm([t],B)==[[29]*4]
    verify(N,A,B)

def seed(n):
    for p in range(2,n+1):
        if n%p or p%29==0:continue
        q=n//p
        for start,q0 in ((699,1),(15,29),(2,841)):
            p0=start+(p-start)%29
            _,A,B,s,t=trial(p0,q0)
            A=[[a+(p-p0)//29*k for a,k in zip(row,t)] for row in A]
            B=[[b+(q-q0)*u for b in row] for u,row in zip(s,B)]
            if min(map(min,A+B))>=0:
                verify(n,A,B)
                return True
    return False

def left(P):
    # First three entries of one column of A. The fourth is a+b-c.
    return [(a,b,c) for a,b,c in product(range(P+1), repeat=3)
            if 0<=a+b-c<=P and (3*a+25*b+c)%P==0
            and P<=3*a+25*b+c<=27*P]

def right(P,Q):
    # First three entries of one row of B.
    rows=[]
    for a,b in product(range(29*Q+1), repeat=2):
        for u in range(1,28):
            c=29*Q*u-3*a-25*b
            if not (0<=c<=29*Q and 0<=a+b-c<=29*Q):continue
            x=-(a-Q*u)-6*(b-Q*u)
            y=-(a-Q*u)-7*(b-Q*u)
            if (u-P*(-7*x-8*y))%29==0:rows.append((a,b,c))
    return rows

def reject(n):
    assert (113*n+1)%29!=0
    X=shift(n)
    counts=[0]*6
    for P in range(2,n+1):
        if n%P or P%29==0:continue
        Q=n//P
        if P<=13:
            rows=left(P)
            target=P
            j=0
        else:
            assert Q<=3
            rows=right(P,Q)
            target=841*Q
            j=3
        counts[j]+=1
        counts[j+1]+=comb(len(rows),3)
        # X is symmetric. With A columns, solve for B columns.
        # With B rows, solve for A rows. Both use the same test.
        for triple in combinations(rows,3):
            if abs(det(triple))!=target:continue
            counts[j+2]+=1
            system=tr(triple)
            assert not all(solve(system,row[:3]) is not None for row in X), (n,P,triple)
    assert counts[0]+counts[3]>0
    return counts

def main():
    if not __debug__:raise SystemExit('Run with assertions enabled.')
    extra=json.loads(Path(__file__).with_name('extra29.json').read_text())
    assert len(SPORADIC)==len(set(SPORADIC))==51 and 29 not in SPORADIC
    assert min(SPORADIC)==13 and max(SPORADIC)==439
    special(10**18)
    tally=[0]*6
    hits=[0]*3
    for n in range(13,440):
        if n==29:continue
        if n in SPORADIC:
            tally=[x+y for x,y in zip(tally,reject(n))]
        elif n%29==10:
            special((n-39)//29)
            hits[0]+=1
        elif str(n) in extra:
            verify(n,*extra.pop(str(n)))
            hits[1]+=1
        else:
            assert seed(n),n
            hits[2]+=1
    assert sum(hits)==375 and not extra
    print('N = 13..439. Width three:',sum(hits),'sporadic exclusions:',len(SPORADIC),'power: 29')
    print('Products from 39, stored factors, seed lifts:',*hits)
    print('Column search: splits, triples, determinant survivors:',*tally[:3])
    print('Row search: splits, triples, determinant survivors:',*tally[3:])
    print('Nonnegative integral completions of candidate triples: 0')
    print('Sporadic exceptions:',*SPORADIC)
if __name__=='__main__':main()
