"""Exact products violating unrestricted divisibility for one zero direction."""
from sympy import Matrix,eye,ones,zeros
from math import gcd
def verify(m,c,Q):
    assert m>=4 and m%c==0 and c>1 and (Q+1)%c==0 and Q>=m+2
    n=m-1;N=n*Q
    D=eye(n);D[0,n-1]=1
    G=D.T*D
    Y=eye(n).col_join(-ones(1,n)).col_join(zeros(1,n)).col_join(eye(n)[0,:]-eye(n)[1,:])
    d=Matrix([0]*m+[1,1])
    R=ones(m)-eye(m)
    x=Matrix([[1]*(m-2)+[0,0]])
    A=R.col_join(x).col_join(x+R[0,:]-R[1,:]).row_join(c*d)
    B=(Q*ones(m,m+2)-Y[:m,:]*G*Y.T).col_join((Q*ones(1,m+2)+d.T+ones(1,n)*Y.T)/c)
    s=Matrix([c]*m+[1]);t=Matrix([1]*m+[0])
    X=N*ones(m+2)+Y*G*Y.T+d*d.T
    assert min(A)>=0 and min(B)>=0 and all(z.is_Integer for z in B) and min(X)>0
    assert A*B==X and A*s==c*n*ones(m+2,1) and t.T*B==m*Q*ones(1,m+2)
    assert t.dot(s)==m*c and N%(c*n)!=0 and gcd(N,c*n)==n
    delta=gcd(m,1+int(sum(G.inv()*ones(n,1))+1)*N)
    assert delta%c==0 and gcd(n,m)==1 and n>1 and gcd(Q,c)==1
    L=B[:m,:n]-B[:m,m]*ones(1,n)
    u=ones(m,1)
    assert R*L==Y[:m,:]*G and R*u==n*u
    assert abs(R.det(method="domain-ge"))==n
    assert abs(u.row_join(L).det(method="domain-ge"))==m
    assert (ones(1,m)*L).is_zero_matrix
    if (m,c,Q)==(4,2,7):
        print('N =',N,'p =',c*n,'q =',m*Q,'h =',m*c)
        print('A =',A.tolist());print('B =',B.tolist())
if __name__=='__main__':
    count=0
    for m in list(range(4,24))+[30,36]:
        for c in range(2,m+1):
            if m%c:continue
            q=m+2+(-m-3)%c
            for Q in [q,q+c,q+10**10*c]:
                verify(m,c,Q);count+=1
    print(count,'integral Gram examples verified.')
