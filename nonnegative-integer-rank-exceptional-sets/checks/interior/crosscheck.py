"""Optional finite cross-check of the proof. Python >=3.10, standard library.
No step of the paper relies on this script. Run with assertions enabled.
"""
from itertools import product
from collections import Counter
if not __debug__:raise RuntimeError('Do not run with -O')
Y = [(1,0),(0,1),(-2,-2),(2,4)]
U = [[1,0,0,0],[0,1,0,0],[0,0,1,0],[1,-1,0,1]]
def tr(X):return [list(l) for l in zip(*X,strict=True)]
def dot(x,y):return sum(a*b for a,b in zip(x,y,strict=True))
def mat(A,B):return [[dot(x,y) for y in tr(B)] for x in A]
def X(p,Y):return [[5*p+dot(x,y) for y in Y] for x in Y]
def shift(A,j):return [[x+j for x in a] for a in A]
def det(M):
    (a,b,c),(d,e,f),(g,h,i)=M
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def canon(M):return tuple(sorted(tuple(r) for r in M))
YD=mat(U,Y)
assert YD[-1]==[3,3]
seeds={
 32:([[6,7,6],[6,8,5],[8,2,10],[4,14,0]],[[2,6,9,3],[11,10,8,12],[12,9,8,10]]),
 62:([[12,14,11],[12,15,10],[14,4,20],[10,26,0]],[[0,8,9,7],[12,9,8,10],[13,8,8,8]])}
for q,(A,B) in seeds.items():
    assert mat(A,B)==X(q,Y)
    assert min(map(min,A))==0 and min(map(min,B))>=0
    assert [sum(x) for x in tr(B)]==[25]*4
    assert mat(A,[[1],[2],[2]])==[[q]]*4
    assert tr(mat(B,tr(U)))[-1]==[-1,13,13]
    assert min(map(min,mat(U,A)))>=0
    for j in (-1,0,1,3,27,10**80):
        p=q+5*j
        M=shift(A,j)
        assert mat(M,B)==X(p,Y)
        assert (min(map(min,M))>=0)==(j>=0)
        L,R=mat(U,M),mat(B,tr(U))
        assert mat(L,R)==X(p,YD)
        if j>=0:assert [v for r in L+R for v in r if v<0]==[-1]
    print('Shift identity, threshold and single negative entry checked for base',q)
# Enumerate the first three columns before using the new congruence or parity.
# Reserve the fourth column until after the signed left factor test.
# Require t dot s = 5 and t^T B = (25,25,25).
def possible(s,t):
    return [(x,y,25*s-2*x-2*y) for x in range(25//t+1) for y in range(25//t+1)
            if 0<=25*s-2*x-2*y<=25//t]
def signed(B):
    d=det(B)
    if d==0:return None
    L=[]
    for row in X(2,Y)[:3]:
        a=[]
        for i in range(3):
            v=det(B[:i]+[row[:3]]+B[i+1:])
            if v%d:return None
            a.append(v//d)
        L.append(a)
    assert mat(L,B)==[r[:3] for r in X(2,Y)[:3]]
    return L
out={};count=Counter()
for pairs in product(product(range(1,4),repeat=2),repeat=3):
    if tuple(sorted(pairs))!=pairs:continue
    t,s=zip(*pairs)
    if dot(t,s)!=5:continue
    count['direction pairs']+=1
    R=[possible(j,i) for i,j in pairs]
    last=set(R[2])
    for a,b in product(*R[:2]):
        w=[25-t[0]*x-t[1]*y for x,y in zip(a,b)]
        if any(c%t[2] for c in w):continue
        c=tuple(d//t[2] for d in w)
        if c not in last:continue
        B=[a,b,c]
        count['candidates']+=1
        A=signed(B)
        if A is None:continue
        count['integral']+=1
        assert [r[2]+i for r,i in zip(B,s)]==[10,10,10] and t==(1,1,1)
        D=[x+y-z for x,y,z in B]
        assert min(D)<0
        C=[2*y-z for x,y,z in B]
        if min(C)<0:continue
        count['C ordered with sorted directions']+=1
        Bc=[list(r)+[v] for r,v in zip(B,C)]
        A4=[2*y-z for y,z in zip(A[1],A[2])]
        Ac=A+[A4]
        assert mat(Ac,Bc)==X(2,Y)
        j=-min(map(min,Ac))
        out[canon(Bc)]=2+5*j
assert out=={canon(B):q for q,(A,B) in seeds.items()}
print(dict(count))
print('C base parameters up to permutation:',sorted(out.values()))
print('D has no compatible nonnegative fourth column.')
print('PASS')
