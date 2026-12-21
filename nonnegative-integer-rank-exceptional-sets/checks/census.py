"""Full last-point census with exact thresholds for the two bases of order 8."""
from graphs import graph_rows
from sympy import Matrix,eye,ones,diag
from collections import Counter
from itertools import combinations_with_replacement
def run(G,sign):
    m=6;r=7
    V=eye(m)[:-1,:].col_join(Matrix([[-1]*5+[0]])).col_join(eye(m)[-1,:])
    W=V*diag(G,sign)*V.T
    count=compatible=0; best={}; seen=set()
    short=(1,-1,0,0,0,0,1)
    for rows in graph_rows(6,G.inv()*ones(5,1)):
        count+=1
        key=tuple(sorted(zip(*rows)))
        assert key not in seen
        seen.add(key)
        C=Matrix(rows);J=2*C.inv(method='DM')
        assert all(x.is_Integer for x in J) and J*C==2*eye(r)
        K=J*W
        weights=list(map(int,J*ones(r,1)))
        assert all(w in [1,2] for w in weights)
        assert all((K[i,j]+weights[i])%2==0 for i in range(r) for j in range(r))
        K=[list(map(int,row)) for row in K.tolist()]
        J=[list(map(int,row)) for row in J.tolist()]
        base=max((-min(row)+w-1)//w for w,row in zip(weights,K))
        for a,b in combinations_with_replacement([i for i,w in enumerate(weights) if w==1],2):
            v=[x+y for x,y in zip(J[a],J[b])]
            if v[-1]<2 or any(i%2 for i in v):continue
            lam=tuple(x//2 for x in v)
            if lam==(0,0,0,0,0,0,1):continue
            assert sum(lam)==1 and lam[-1]==1 and max(map(abs,lam))<=2
            bound=max(base,max((-sum(x*y for x,y in zip(row,lam))+w-1)//w for w,row in zip(weights,K)))
            bound=max(1,bound);bound+=1-bound%2
            if lam==short:compatible+=1
            best[lam]=min(best.get(lam,bound),bound)
    def firstpower(t):
        j=3
        while j<t:j*=3
        return j
    print('sign',sign,'graphs',count,'eligible for short point',compatible,'least graph threshold',best[short])
    print('distinct points',len(best),'first powers and counts',sorted(Counter(map(firstpower,best.values())).items()))
    assert count==2116
    if sign<0:
        assert len(best)==320 and compatible==42
        assert all(tuple(int(k==a)-int(k==b) for k in range(6))+(1,) in best for a in range(6) for b in range(6) if a!=b)
    else:assert compatible==281 and best[short]==11
if __name__=='__main__':
    run(Matrix([[47,1,-2,-3,-5],[1,0,0,0,0],[-2,0,1,0,0],[-3,0,0,1,0],[-5,0,0,0,1]]),-1)
    D=eye(5);D[0,1]=1
    run(D.T*D,1)
