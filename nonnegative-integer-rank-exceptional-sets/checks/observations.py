"""Appendix B. Exact finite tests with no third-party packages.
The proofs of the infinite family and the lower bound are in the paper.
"""
from math import comb
from itertools import product

def transpose(a):
    return list(zip(*a))

def mm(a,b):
    return [[sum(x*y for x,y in zip(u,v,strict=True))
             for v in transpose(b)] for u in a]

def det3(a):
    (x,y,z),(u,v,w),(r,s,t)=a
    return x*(v*t-w*s)+y*(w*r-u*t)+z*(u*s-v*r)

def factors(m,q,sign):
    k=max(3,3*m-1)
    assert m>=1 and q>=k*(k-2)
    pts=[]
    for j in range(m):
        p=1+3*j
        pts.extend([(p,0),(0,p),(-p,-p)])
    pts.extend([(sign*x,sign*y) for x,y in [(-2,0),(-1,2),(3,-2)]])
    n=len(pts)
    N=k*(3*q+1)
    assert (0,0)==tuple(map(sum,transpose(pts))) and len(set(pts))==n
    X=[[N+x*u+y*v for u,v in pts] for x,y in pts]
    assert min(map(min,X))>0 and all(sum(row)==n*N for row in X)
    left,right=[],[]
    for j,(x,y) in enumerate(pts,1):
        if sign==1:
            assert (3*q+1-x-y)%3==0
            h=(3*q+1-x-y)//3
            a=[k+x,k+y,k-x-y]
            b=[x+h,y+h,h]
        else:
            h=q+int(j%3==0)
            a=[k+x,k+y,k-1-x-y,1]
            b=[x+h,y+h,h,N-k*(x+y)-(3*k-1)*h]
        left.append(a)
        right.append(b)
    right=list(map(list,transpose(right)))
    assert mm(left,right)==X and min(map(min,left+right))>=0
    assert all(sum(u)==3*k for u in left)
    assert all(sum(v)==(m+1)*(3*q+1) for v in right)
    assert 3*k*(m+1)*(3*q+1)==n*N
    if sign==-1:
        assert abs(det3([[1,*pts[i]] for i in (0,1,n-3)]))==1
        # Multiply the right factor by 3 to get integral entries.
        a=[[k+x,k+y,k-x-y] for x,y in pts]
        b=[[3*x+3*q+1-x-y,3*y+3*q+1-x-y,3*q+1-x-y] for x,y in pts]
        assert min(map(min,a+b))>=0
        assert mm(a,transpose(b))==[[3*x for x in row] for row in X]
    return X,left,right

def word_weights(X,length):
    n=len(X)
    emissions=[[j] for j in range(n-3)]+[list(range(n-3,n))]
    for word in product(emissions,repeat=length):
        v=[int(i in word[0]) for i in range(n)]
        for label in word[1:]:
            v=[sum(v[i]*X[i][j] for i in range(n)) if j in label else 0 for j in range(n)]
        yield sum(v)

def verify():
    if not __debug__:
        raise SystemExit('Enable Python assertions')
    ncases=0
    for m in (1,2,3,4,6,8,12,18,30,50):
        k=max(3,3*m-1)
        for q in (k*(k-2),k*(k-2)+1,10**11+7):
            X,L,R=factors(m,q,1)
            Y,F,G=factors(m,q,-1)
            n=len(X)
            for i in range(n):
                for j in range(n):
                    if (i<n-3)==(j<n-3):
                        assert X[i][j]==Y[i][j]
                    else:
                        assert X[i][j]+Y[i][j]==2*k*(3*q+1)
            assert Y[0][n-3]-X[0][n-3]==4
            if m==1 and q==3:
                assert (X[0][3],Y[0][3])==(28,32)
                print('Six states, N=30. First draw has 9 outcomes, second has 20.')
                for name,a,b in [('+',L,R),('-',F,G)]:
                    print(name,'encoder',a)
                    print(name,'decoder',b)
                U,V=X,Y
                for t in range(1,31):
                    assert all(U[i][j]==V[i][j] for i in range(n) for j in range(n)
                               if (i<n-3)==(j<n-3))
                    U,V=mm(U,X),mm(V,Y)
                words=0
                for length in range(1,8):
                    for a,b in zip(word_weights(X,length),word_weights(Y,length),strict=True):
                        assert a==b
                        words+=1
                print('Matched both diagonal blocks through power 30 and',words,'observable words of lengths 1 to 7.')
            ncases+=1
    print('Exact product, row total, reflection and minor tests passed for',ncases,'parameter pairs.')
if __name__=='__main__':
    verify()
