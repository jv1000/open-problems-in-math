"""Shared exact arithmetic for the path and height constructions. Python 3.10+, SymPy."""
from math import gcd
from sympy import Matrix,eye,zeros,ones,ceiling,Rational
def unit(n,i):
    return eye(n)[:,i]
def points(m,a,b):
    I=eye(m-1)
    return I.col_join(-ones(1,m-1)).col_join(zeros(1,m-1)).col_join(I[a,:]-I[b,:]),Matrix([0]*m+[1,1])

def form(gamma,gram=False,return_U=False):
    n=gamma.rows
    assert gamma[0]==1
    V=eye(n);V[:,0]=gamma
    L=eye(n);L[0,:]=ones(1,n);L[:,0]=ones(n,1)
    L[0,0]=sum(gamma); L[1,1]=0
    if gram:
        k=(n+1)//2
        # A vector of norm 2k^2-1, or 3 when k=2
        vec=[1,1,1] if k==2 else [k,k-1,2]+[1]*(2*k-6)
        v=Matrix(vec+[0]*(n-len(vec)))
        if n%2==0:
            v=Matrix([k,k]+[1]*(sum(gamma)-2*k*k)+[0]*(n-2-sum(gamma)+2*k*k))
        assert v.dot(v)==sum(gamma)
        def normal(z,f):
            W=eye(n)
            # Use extended Euclid operations on the covector via columns.
            from sympy import gcdex
            for j in range(1,n):
                x,y=(f*W)[0],(f*W)[j]
                if x==0 and y==0:continue
                u,vv,d=gcdex(x,y)
                X,Y=W[:,0],W[:,j]
                W[:,0]=u*X+vv*Y
                W[:,j]=(-y//d)*X+(x//d)*Y
            R=W.inv()
            assert R[0,:]==f
            for j in range(2,n):
                while (R*z)[j]!=0:
                    R[1,:]-=((R*z)[1]//(R*z)[j])*R[j,:]
                    R.row_swap(1,j)
            N,g=(R*z)[0],(R*z)[1]
            u=pow(int(g),-1,int(N))
            R[2,:]+=u*R[1,:]+((1-u*g)//N)*R[0,:]
            R[1,:]-=g*R[2,:]
            R.row_swap(1,2)
            assert R*z==Matrix([N,1]+[0]*(n-2)) and abs(R.det())==1
            return R
        U=normal(v,v.T).inv()*normal(gamma,ones(1,n))
        assert U*gamma==v and U.T*v==ones(n,1)
        return U if return_U else U.T*U
    return V.inv().T*L*V.inv()
def fable(sign):
    if sign==-1:
        return Matrix([[31,1,-3,-4,0],[1,0,0,0,0],[-3,0,1,0,0],[-4,0,0,1,0],[0,0,0,0,1]])
    U=Matrix([[0,1,0,0,0],[1,-3,1,1,1],[-2,-1,1,2,2],[-2,1,0,1,1],[-1,-2,1,1,2]])
    return U.T*U
def path(m,p):
    return Matrix.hstack(*[unit(m,i*p%m-1)-unit(m,i*p%m) for i in range(1,m)])
def corrected(m,p,sign):
    k=m//2
    gamma=Matrix(range(1,m));gamma[k-1]=1 if sign<0 else (m-1 if m>4 else -1)
    j=k+sign
    E=path(m,p)
    E[:,j-1]+=E[:,k-1]
    return gamma,j-1,k-1,E
def odd_repair(m,p):
    E=path(m,p)
    if m%2 and 2*p%m==1:
        u=(m+1)//2
        H={i*p%m:i-1 for i in range(1,m)}
        for i,sign in [(u,1),(1,-1),(u-1,-1)]:
            E[:,H[i]]+=sign*E[:,H[u+1]]
    return E
def tree6(p,sign):
    assert p%6 in (1,5)
    return (-sign)*(1 if p%6==1 else -1)*Matrix.hstack(*[unit(6,i)-unit(6,j) for i,j in [(0,1),(1,2),(2,3),(3,4),(5,2)]])
def verify(A,B,G,Y,d,sgn,N):
    assert A.cols==G.rows+2==B.rows
    assert all(z.is_integer for z in A) and all(z.is_integer for z in B)
    assert min(A)>=0 and min(B)>=0
    assert A*B==N*ones(Y.rows)+Y*G*Y.T+sgn*d*d.T
def large(G,Y,d,sgn,E,p,q,b=None):
    m=G.rows+1
    if b is None:b=p%m
    A=(Y*G).row_join(p*ones(m+2,1)-b*d)*E.row_join(ones(m,1)).inv()
    A=A.row_join(d)
    B=(q*ones(m,m+2)+E*Y.T).col_join(q*b*ones(1,m+2)+sgn*d.T)
    return A,B
def circ(G,a,b,p,Y,d,sgn):
    m=G.rows+1
    u=p%m
    assert u!=0 and gcd(m,p)==1 and p>=2
    C=zeros(m)
    for i in range(m):
        for j in range(m):C[i,j]=p//m+int((j-i)%m<u)
    order=[a,b]+[i for i in range(m) if i not in (a,b)]
    R=C[[order.index(i) for i in range(m)],:]
    assert abs(R.det())==p
    A=R.col_join(unit(m,u).T).col_join(unit(m,0).T).row_join(d)
    E=R[:m-1,:].col_join(ones(1,m)).inv()[:,:m-1]*G
    assert all(x.is_integer for x in E)
    C0=E*Y.T
    B0=C0.col_join(sgn*d.T-C0[u,:])
    Q0=max(1,-min(C0),ceiling(-min(B0[-1,:])/(p-1)))
    return A,B0,ones(m,1).col_join(Matrix([p-1]))*ones(1,m+2),int(Q0)

def chain(G,a,b,Y,d,sgn,ell):
    # Use the first m+1 rows to fix A. Index m is the height row.
    m=G.rows+1
    w=G.inv()*ones(m-1,1)
    rho=sum(w)+sgn
    assert m%ell==0 and rho%ell!=0
    z=[int(sgn*t)%ell for t in w]+[0]
    t=pow(int(sgn*rho),-1,ell)
    seq=[m,b,a]+[i for i in range(m) if i not in (a,b)]
    beta=[(t*(x-z[b])-t)%ell for x in z]+[t]
    assert sum(beta)%ell==1 and beta[b]+t==ell
    prefix=[(sum(beta[i] for i in seq[:h])-1)%ell for h in range(1,m+1)]
    order=sorted(range(m),key=lambda i:(prefix[i],-i))
    assert order[-1]==1
    vals=[0]+[prefix[i] for i in order]+[ell]
    row=Matrix([[v-u for u,v in zip(vals,vals[1:])]])
    A=zeros(m+1)
    for h,label in enumerate(seq):
        A[label,:]=row
        if h<m:
            pos=order.index(h)
            row[pos]+=1;row[pos+1]-=1
    assert abs(A.det())==ell and min(A)>=0,(m,a,b,sgn,ell,beta,seq,A)
    assert all(x%ell==0 for x in Matrix(beta).T*A),(m,a,b,sgn,ell,beta,seq,A)
    R=A.inv()
    A=A.col_join(A[m,:]+A[a,:]-A[b,:])
    assert min(A)>=0
    C=R*(Y*G*Y.T+sgn*d*d.T)[:m+1,:]
    N0=int((-pow(int(rho),-1,ell))%ell)
    N=N0+ell*int(ceiling(max(0,-min(C)-Rational(N0,ell))))
    B=C+N*ones(m+1,m+2)/ell
    verify(A,B,G,Y,d,sgn,N)
    return A,B,N

