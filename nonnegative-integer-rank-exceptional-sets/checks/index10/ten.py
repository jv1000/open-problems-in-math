"""Exact checks for the index-ten example. Python 3.10+ standard library."""
from itertools import combinations_with_replacement, product
from math import gcd, isqrt
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O.")

Y=[(1,0),(0,1),(-3,-6),(-2,-7)]
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def wedge(u,v):
    a,b,c=u
    x,y,z=v
    return b*z-c*y,c*x-a*z,a*y-b*x
def transpose(A):
    return list(zip(*A))
def X(N):
    return [[N+dot(x,y) for y in Y] for x in Y]
def verify(N,A,B):
    assert min(map(min,A+B))>=0
    assert [[dot(x,y) for y in transpose(B)] for x in A]==X(N)

# Rows in the manuscript. Last nine numbers are the leading 3 by 3 block of B in row order.
data=[
 (82, 4,(1,1,1), 1,0,1, 1,3,3, 2,1,0),
 (92, 4,(1,1,1), 0,1,2, 1,2,1, 3,1,1),
 (71, 5,(1,1,1), 0,2,3, 2,3,1, 3,0,1),
 (17, 5,(1,1,1), 0,0,2, 2,3,2, 3,2,1),
 (44, 5,(1,1,1), 0,1,4, 2,3,1, 3,1,0),
 (133,10,(1,1,1), 1,5,7, 4,3,0, 5,2,3),
 (117,3,(1,1,1), 0,2,3, 1,0,0, 2,1,0),
 (55,50,(1,1,4), 0,1,44, 6,5,2, 11,11,1),
 (65,50,(1,1,2), 4,3,20, 16,15,12, 15,16,9),
 (135,50,(1,1,1), 14,15,18, 15,14,21, 21,21,11),
 (45,50,(1,1,2), 5,4,11, 27,28,1, 9,9,19),
 (75,250,(1,3,3), 25,22,43, 24,23,40, 51,53,29),
 (175,250,(2,3,5), 27,26,13, 22,21,58, 26,27,10)]
def bases():
    out={}
    for n,v,t,*entries in data:
        B=[entries[j:j+3] for j in (0,3,6)]
        for row in B:
            row.append(row[0]+row[2]-row[1])
        a,b,c,d=transpose(B)
        D=dot(a,wedge(b,c))
        assert D and all(dot(t,z)==v for z in (a,b,c,d))
        R=transpose([wedge(b,c),wedge(c,a),wedge(a,b)])
        A=[]
        for row in X(n):
            nums=[dot(row[:3],x) for x in R]
            assert all(w%D==0 for w in nums)
            A.append([w//D for w in nums])
        verify(n,A,B)
        w=[3*i+6*j+k for i,j,k,z in B]
        s=tuple(z//gcd(*w) for z in w)
        h=dot(t,s)
        u=dot(A[0],s)
        assert min(s)>0 and all(dot(row,s)==u for row in A) and u*v==h*n
        if v in (50,250): assert h==10
        print(f'N={n:3} u={u:3} v={v:3} h={h:2} s={s} A={A}')
        out[n]=(A,B,s,t,v)
    return out

def lift(N,bank):
    assert N>=114
    i=j=0
    if N%2==0:
        b=82 if N%4 else 92
    elif N%5:
        b={1:71,2:17,4:44,3:133}[N%5] if N!=123 else 117
    else:
        P,Q=N,1
        while P%5==0:
            P//=5
            Q*=5
        if P==1: return None
        b={1:55,3:65,7:135,9:45}[P%10]
        if P==3: b=75
        if P in (7,17): b=175
        q=bank[b][4]//10
        i,rem=divmod(P-b//q,10)
        j=Q-q
        assert rem==0 and min(i,j)>=0
    A,B,s,t,v=bank[b]
    if N%2==0 or N%5:
        i,rem=divmod(N-b,v)
        assert rem==0 and i>=0
    return ([[x+i*y for x,y in zip(row,t)] for row in A],
            [[x+j*y for x in row] for row,y in zip(B,s)])

def last():
    assert all(113%z for z in range(2,isqrt(113)+1))
    expected={2:[3,307,149,24,0,0],5:[29,13258,5772,3128,0,0],10:[172,405131,167495,129344,6,0]}
    for v in (2,5,10):
        count=[0]*6
        for t in combinations_with_replacement(range(1,v+1),3):
            if gcd(*t)!=1:continue
            count[0]+=1
            V=[z for z in product(range(v+1),repeat=3) if dot(z,t)==v]
            count[1]+=len(V)**3
            for a,b,c in product(V,repeat=3):
                d=(a[0]+c[0]-b[0],a[1]+c[1]-b[1],a[2]+c[2]-b[2])
                if min(d)<0:continue
                count[2]+=1
                bc=wedge(b,c)
                D=dot(a,bc)
                if not D:continue
                count[3]+=1
                ca=wedge(c,a)
                ab=wedge(a,b)
                R=[tuple(r*x+s*y+z*w for x,y,w in zip(bc,ca,ab))
                   for r,s,z,_ in matrix]
                if any(x%D for row in R for x in row):continue
                count[4]+=1
                if any(x//D<0 for row in R for x in row):continue
                count[5]+=1
        print('113, v =', v, count)
        assert count==expected[v]
matrix=X(113)
if __name__=='__main__':
    assert min(map(min,X(0)))==-7 and min(map(min,X(7)))==0
    bank=bases()
    last()
    tested=0
    for N in list(range(114,100001))+[c*5**k for c in (1,2,3,7,9,11,17,27,101) for k in (7,53,400)]:
        pair=lift(N,bank)
        if pair is None:
            while N%5==0:N//=5
            assert N==1
        else:
            verify(N,*pair)
            tested+=1
    print('Additional explicit lifted products:',tested)
    print('PASS')
