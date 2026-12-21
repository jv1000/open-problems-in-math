"""Exact tests. The small search uses only the four rows of X, not the proof."""
from itertools import product
from sympy import Matrix, ones
from math import gcd

def matrix(n):
    return [[n+v for v in row] for row in ((4,-2,2,0),(-2,1,-1,0),(2,-1,2,2),(0,0,2,4))]
def mm(a,b):
    return [[sum(u*v for u,v in zip(r,c)) for c in zip(*b)] for r in a]
def witness(n):
    p=n
    while p%3==0: p//=3
    if p==1: return None
    q=n//p
    pts=((2,0),(-1,0),(1,1),(0,2))
    if p%3==2:
        a=[[(p+2*x-d)//3,(p-x-d)//3,d] for x,d in pts]
        bt=[[q+x,2*q-x,q+d] for x,d in pts]
    elif q>=2:
        a=[[(p+x-2*d)//3,(p-2*x-2*d)//3,d] for x,d in pts]
        bt=[[2*q+x,q-x,2*q+d] for x,d in pts]
    else:
        a=[[0,1,2],[2,0,1],[1,1,1],[2,1,0]]
        bt=list(zip(*[[(n+x)//3 for x in r] for r in [[-4,2,-1,2],[8,-4,8,8],[2,-1,-1,-4]]]))
    assert min(map(min,a))>=0 and min(map(min,bt))>=0
    assert mm(a,list(zip(*bt)))==matrix(n)
    return a,bt
def search(n):
    x=matrix(n)
    H=Matrix(x)[:3,:3]
    d=int(H.det())
    K=[list(map(int,r)) for r in H.adjugate().tolist()]
    assert d>0
    # The fourth row and fourth column are twice the third minus the first.
    # Thus each inner column and row has the same relation. A nonzero
    # partner bounds its maximum by max X. Group by exact maximum.
    L=max(map(max,x))
    groups=[[] for _ in range(L+1)]
    for a,b,c in product(range(L+1),repeat=3):
        e=2*c-a
        if 0<=e<=L and a+b+c: groups[max(a,b,c,e)].append((a,b,c,e))
    terms=[]
    for u in range(1,L+1):
        for a in groups[u]:
            f,g,h=(i*a[0]+j*a[1]+k*a[2] for i,j,k in K)
            for v in range(1,L//u+1):
                for b in groups[v]:
                    if f*b[0]+g*b[1]+h*b[2]!=d:continue
                    if any(a[i]*b[j]>x[i][j] for i in range(4) for j in range(4)):continue
                    terms.append((a,b,(f,g,h)))
    # A basis product implies b_i^T H^{-1} a_j = [i=j] in the first three
    # coordinates. Conversely a mutually orthogonal triple with these
    # diagonal values is a basis product. Check the whole matrix too.
    def ok(i,j):
        b=terms[i][1]; g=terms[j][2]
        return b[0]*g[0]+b[1]*g[1]+b[2]*g[2]==0
    for i in range(len(terms)):
        neighbors=[]
        for j in range(i):
            if ok(i,j) and ok(j,i):
                for k in neighbors:
                    if ok(k,j) and ok(j,k):
                        a,b,_=zip(*(terms[t] for t in (i,j,k)))
                        assert mm(list(zip(*a)),b)==x
                        return True,len(terms)
                neighbors.append(j)
    return False,len(terms)
if __name__=='__main__':
    Y=Matrix([[2,0],[-1,0],[1,1],[0,2]])
    assert Y*Y.T==Matrix(matrix(0)) and ones(4,1).row_join(Y).rank()==3
    for n in [*range(2,13),27]:
        ok,t=search(n)
        print('N = %2d  admissible terms = %5d  width three = %s'%(n,t,ok),flush=True)
        assert ok==(witness(n) is not None)
    values=set(range(2,10001))|{3**k*u for k in (12,60,250) for u in (1,2,4,5,7,19)}
    powers={3**j for j in range(1,260)}
    for n in sorted(values): assert (witness(n) is None)==(n in powers)
    print('Formula checked at %d inputs. Every returned pair multiplied out.'%len(values))
