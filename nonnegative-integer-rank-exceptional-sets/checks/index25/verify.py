"""Independent replay using only exact integer products. Run without -O."""
from pathlib import Path
from math import isqrt
from itertools import product
import json

if not __debug__:raise RuntimeError("Assertions must be enabled")
Z=[[1,-19],[0,1],[-2,16],[3,-34]]
W=[[sum(a*b for a,b in zip(i,j)) for j in Z] for i in Z]
assert min(map(min,W))==-550
C=json.loads(Path(__file__).with_name("certificates.json").read_text())
assert len(C)==100
lookup={}
def shape(M,n,m):
    assert len(M)==n and all(len(row)==m and all(type(v)==int for v in row) for row in M)
def check(A,B,N):
    assert min(map(min,A+B))>=0
    assert all(sum(A[i][k]*B[k][j] for k in range(3))==N+W[i][j] for i,j in product(range(4),repeat=2))
for item in C:
    A,B,s,t,p,q,L=[item[k] for k in ('A','B','s','t','p','q','L')]
    assert type(p)==type(q)==int and p>1 and q in (1,5,25,125,625) and p%5
    shape(A,4,3)
    shape(B,3,4)
    shape([s,t],2,3)
    shape(L,3,2)
    assert min(s+t)>0
    assert s==[(p*(20*x+y))%25 for x,y in L]
    assert B==[[q*s[i]+u*x+v*y for u,v in Z] for i,(x,y) in enumerate(L)]
    check(A,B,p*q)
    assert all(sum(A[i][k]*s[k] for k in range(3))==p for i in range(4))
    assert all(sum(t[k]*B[k][j] for k in range(3))==25*q for j in range(4))
    assert sum(v*w for v,w in zip(s,t))==25
    assert (q,p%25) not in lookup
    lookup[q,p%25]=item
for q in [1,5,25,125,625]:
    for r in range(1,25):
        if r%5==0:continue
        z=lookup[q,r]
        low=max(2,(5658+q-1)//q) if q<625 else 2
        base=next(k for k in range(low,low+25) if k%25==r)
        if q==1 and r==7:base=5757
        if q==125 and r==13:base=13
        assert z['p']==base
print('100 base products, 1600 entries, both increments and the mixed term passed.')
def product_at(P,Q,level):
    z=lookup[level,P%25]
    A,B,s,t,p,q=[z[k] for k in ('A','B','s','t','p','q')]
    j,rem=divmod(P-p,25)
    ell=Q-q
    assert rem==0 and min(j,ell)>=0
    return [[a+j*b for a,b in zip(row,t)] for row in A],[[b+ell*k for b in row] for row,k in zip(B,s)]
def lift(N):
    if N in (5682,5732): return product_at(2,N//2,625)
    if N==5707: return product_at(13,439,125)
    P,Q=N,1
    while P%5==0:P//=5;Q*=5
    if P==1:return None
    return product_at(P,Q,min(625,Q))
for n in list(range(5658,15626))+[u*5**k for u in (1,2,3,13,26,51) for k in (5,6,39,1000)]:
    z=lift(n)
    if z is None:
        a=n
        while a%5==0:a//=5
        assert a==1
    else:check(*z,n)
print('Explicit products checked across [5658,15625] for every nonpower and at large endpoints.')
# Independent check of the small elimination at the last extra exception.
n=5657
assert all(n%d for d in range(2,isqrt(n)+1))
assert (401*n+1)%5!=0
for h in [5,25]:
    # B entries are bounded by h from t^T B=h e^T.
    rows=[]
    for c in range(1,h-1):
        for x,y in product(range(-c,h-c+1),repeat=2):
            if (c-n*(20*x+381*y))%h:continue
            if min(c-2*x-22*y,c+3*x+23*y)<0:continue
            rows.append((c,x,y))
    masks=[]
    for r in rows:
        c,x,y=r
        for w in rows:
            d,u,v=w
            if w<=r or c+2*d>h: continue
            k=abs(x*v-y*u)
            if k==0:continue
            for z in rows:
                f,a,b=z
                if f*k+d+c>h:break
                if z<=w:continue
                i,j=u*b-v*a,a*y-b*x
                sg=1 if x*v-y*u>0 else -1
                if i*sg>0 and j*sg>0 and c*i*sg+d*j*sg+f*k==h:
                    masks.append([r,w,z])
    assert masks==([] if h==5 else [[(3,8,-1),(10,-1,0),(12,-7,1)]])
    print('h =',h,'admissible unordered row triples',masks)
b=lookup[1,7]['B']
assert b==[[11,2,9,4],[9,10,12,7],[5,13,4,14]]
A=[[v-4 for v in row] for row in lookup[1,7]['A']]
assert A[3][1]==min(map(min,A))==-4
assert all(sum(A[i][k]*b[k][j] for k in range(3))==n+W[i][j] for i,j in product(range(4),repeat=2))
print('5657 has a unique candidate up to permutation and transposition. Entry A[4,2] = -4.')
print('PASS')
