"""The graph decision for M=2. Exact integer and rational arithmetic."""
from itertools import product,permutations
from sympy import Matrix, ones, eye, diag, zeros
from math import gcd

def graph_rows(m,gamma):
    # An odd cycle contains U. For each of the two possible sets of cycle
    # labels enumerate orders modulo reversal. Noncycle labels are isolated
    # units or attached by an edge from a fresh vertex to its parent.
    r=m+1
    for bit in (0,1):
        L=[i for i,x in enumerate([*gamma,0]) if (int(x)+bit)%2]
        assert len(L)%2==0
        rest=sorted(set(range(m))-set(L))
        for perm in permutations(L):
            if not perm or perm[0]>perm[-1]:continue
            cycle=(m,)+perm
            for a in product(range(-1,r),repeat=len(rest)):
                pa=dict(zip(rest,a))
                def valid(i):
                    if pa[i]<0:return True
                    seen=set()
                    while i in pa:
                        if i in seen or pa[i]<0:return False
                        seen.add(i);i=pa[i]
                    return True
                if not all(valid(i) for i in rest):continue
                pa.update(zip(cycle,cycle[1:]+cycle[:1]))
                yield [[int(i==j)+int(pa[i]==j) for j in range(r)] for i in range(r)]

def example():
    G=Matrix([[47,1,-2,-3,-5],[1,0,0,0,0],[-2,0,1,0,0],[-3,0,0,1,0],[-5,0,0,0,1]])
    gamma=G.inv()*ones(5,1)
    assert list(gamma)==[1,2,3,4,6] and G.det()==-1
    Y=eye(6)[:5,:].col_join(Matrix([[-1]*5+[0]])).col_join(eye(6)[-1,:])
    W=Y*diag(G,-1)*Y.T
    L=[[1,-1,0,0,0,0,1],[2,-2,0,0,0,0,1],[4,-1,-1,-1,-1,0,1]]
    L += [[-int(i==k) for i in range(6)]+[2] for k in range(6)]
    T=[eye(7).col_join(Matrix([a])) for a in L]
    assert [min(t*W*t.T) for t in T[:3]]==[-38,-74,-158]
    counts=[0]*len(L);at81=0; graphs=0
    for rows in graph_rows(6,gamma):
        graphs+=1
        for j,w in enumerate(L):
            if any(sum(a*b for a,b in zip(col,w))<0 for col in zip(*rows)):continue
            counts[j]+=1
            C=Matrix(rows)
            B=C.inv()*(W+81*ones(7))*T[j].T
            assert all(x.is_Integer for x in B)
            assert (T[j]*C)*B==T[j]*(W+81*ones(7))*T[j].T
            if j==0 and min(B)>=0:at81+=1
    print('F22 graphs modulo vertex names:',graphs)
    print('Compatible graphs (difference, doubled difference, F22 long point, six singleton S):',counts)
    print('Difference graphs with nonnegative product at N=81:',at81)
    assert counts[0]>0 and at81>0 and not any(counts[1:])
    C=eye(7)
    for i,j in enumerate((4,4,4,6,7,5,2)):C[i,j-1]+=1
    A=T[0]*C;D=2*C.inv()*W*T[0].T
    assert abs(C.det())==2 and min(D)==-49 and all(v%2==1 for v in D) and min(A)>=0
    print('F22 short point certificate, A =',A.tolist())
    print('2B - NJ =',D.tolist())
    for N in [49,81,243,3**100]:
        B=(N*ones(7,8)+D)/2
        assert A*B==N*ones(8)+T[0]*W*T[0].T and min(B)>=0 and all(x.is_Integer for x in B)
    print('All four lifts multiplied out.')

def gram(m):
    n=m-1
    U=eye(n);U[0,1]=1;G=U.T*U
    Y=eye(m)[:n,:].col_join(Matrix([[-1]*n+[0]])).col_join(eye(m)[-1,:])
    T=eye(m+1).col_join(Matrix([[1,-1]+[0]*(m-2)+[1]]))
    W=Y*diag(G,1)*Y.T
    e=eye(m+1)
    C=Matrix.vstack(*[e[i,:]+e[1,:] if i!=1 else e[m,:]+e[1,:] for i in range(n)],e[m-1,:]+e[1,:],e[m,:]+e[m-1,:])
    A=T*C; D=2*C.inv()*W*T.T
    assert min(A)>=0 and min(D)==-m-5 and all(x%2==1 for x in D) and abs(C.det())==2
    for N in (m+5,3*m+1,10**60+1):
        B=(N*ones(m+1,m+2)+D)/2
        assert min(B)>=0 and all(v.is_Integer for v in B) and A*B==N*ones(m+2)+T*W*T.T
    print('Gram m =',m,'minimum of 2B-NJ =',min(D),'three products verified')
if __name__=='__main__':
    example()
    for m in (6,10,14,18,22,26,30,50,54):gram(m)
