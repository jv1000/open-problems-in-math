"""Exact constructions and congruences, m=12, plus further ternary tests."""
from sympy import Matrix, eye, ones, diag, zeros
from itertools import combinations
def gap(b):
    assert sum(b)%3==1
    k=len(b)
    pos=sorted(range(k-1),key=lambda i:((sum(b[:i+1])-1)%3,-i))
    z=[0]+[(sum(b[:i+1])-1)%3 for i in pos]+[3]
    rows=[[y-x for x,y in zip(z,z[1:])]]
    for i in range(k-1):
        a=rows[-1].copy();j=pos.index(i);a[j]+=1;a[j+1]-=1;rows.append(a)
    R=Matrix(rows)
    assert min(R)>=0 and abs(R.det())==3 and all(x%3==0 for x in Matrix([b])*R)
    return R
def singleton(beta,i):
    t=beta[-1];m=len(beta)-1
    assert (t+beta[i])%3==0
    other=[k for k in range(m) if k!=i]
    b=[beta[k] for k in other]
    R=gap(b)
    k=next(k for k,v in enumerate(b) if v%3)
    j=next(j for j,x in enumerate(R[k,:]) if x)
    u=eye(m-1)[:,k];v=R[:,j]-u
    if (b[k]-t)%3:u,v=v,u
    R.col_del(j)
    T=u.row_join(v).row_join(zeros(m-1,1)).row_join(R)
    C=zeros(m+1)
    for l,a in enumerate(other):C[a,:]=T[l,:]
    C[m,:3]=Matrix([[1,1,1]]);C[i,:3]=Matrix([[2,0,1]])
    assert all(x%3==0 for x in Matrix([beta])*C)
    return C
def trial(D,sig,n,tag):
    G=D.T*D;m=G.rows+1;r=m+1
    gamma=G.inv()*ones(m-1,1)
    V=eye(m)[:-1,:].col_join(Matrix([[-1]*(m-1)+[0]])).col_join(eye(m)[-1,:])
    W=V*diag(G,sig)*V.T
    rho=sum(gamma)+sig
    assert abs(D.det())==1 and (1+n*rho)%3==0
    H=n*ones(r)+W
    def certificate(C,lam):
        T=eye(r).col_join(lam)
        A=T*C;L=C.inv()
        assert abs(C.det())==3 and min(A)>=0
        weights=3*L*ones(r,1)
        assert min(weights)>0 and all(x.is_Integer for x in weights) and all(x.is_Integer for x in L*H)
        N=2 if n==2 else 4
        K=3*L*W*T.T
        if tag=="new Gram" and m==12 and lam[0,12]==3:assert max(-K[a,b]/weights[a] for a in range(r) for b in range(r+1))==11
        cutoff=max((-K[a,b]+weights[a]-1)//weights[a] for a in range(r) for b in range(r+1))
        while N<cutoff:N*=4
        for P in [N,4*N,4**43*N]:
            B=L*(P*ones(r)+W)*T.T
            assert min(B)>=0 and all(x.is_Integer for x in B)
            assert A*B==P*ones(r+1)+T*W*T.T
        return int(cutoff),N
    E=eye(r);u=E[m,:];starts=[]
    for i in range(m):
        t=(-n*sig)%3
        raw=[(-n*x)%3 for x in gamma]+[0]
        beta=[(x-t-raw[i])%3 for x in raw]+[t]
        assert all(x%3==0 for x in Matrix([beta])*H)
        starts.append(certificate(singleton(beta,i),2*u-E[i,:])[1])
    found=[]
    for a,b in combinations(range(m),2):
        for i,j in [(a,b),(b,a)]:
            ok=all(x%3==0 for x in H[i,:]-H[j,:]-H[m,:])
            assert ok==all(x%3==0 for x in V[i,:-1].T-V[j,:-1].T-n*gamma)
            if not ok:continue
            C=eye(r)
            for k,row in [(m,[1,1,1]),(i,[2,0,1]),(j,[1,2,0])]:
                for l,v in zip((m,i,j),row):C[k,l]=v
            found.append((i+1,j+1,certificate(C,3*u-E[i,:]-E[j,:])))
    print(tag,'rho',rho,'class',n,'singletons',len(starts),'largest construction start',max(starts),'pairs (labels, cutoff and power)',found)
    assert len(found)<=1
    if tag=='new Gram':assert found[0][:2]==(1,2)
    if tag=="new Gram" and m==12:
        T=eye(r).col_join(3*u-E[0,:]-E[1,:])
        assert min(T*W*T.T)==-9 and found==[(1,2,(11,32))]
    if tag=='F24':
        assert not found
        C=zeros(r);C[m,:3]=Matrix([[1,1,1]]);C[1,:3]=Matrix([[2,1,0]]);C[m-1,:3]=Matrix([[2,0,1]])
        for j,k in enumerate([0]+list(range(2,m-1)),3):
            C[k,j]=1;C[k,:3]=Matrix([[2,0,0] if k==0 else [0,1,1]])
        for lam in (u+E[0,:]-E[1,:],2*u-E[1,:],2*u-E[m-1,:]):
            a,b=certificate(C,lam)
            assert b==64
            print('F24 block, cutoff',a,'first power of 4 for this certificate',b)
if __name__=='__main__':
    for m in (12,24):
        D=eye(m-1);D[0,1]=1
        trial(D,1,1,'F24' if m==12 else 'shear')
        D=eye(m-1)
        D[:3,:3]=Matrix([[1,-1,0],[0,1,1],[0,1,0]])
        for j in range(3,m-1):D[0,j]=1
        trial(D,1,2,'new Gram')
        trial(D,-1,1,'negative')

def determinant_six(m):
    r=m+1;e=eye(r)
    D=eye(m-1)
    for i in range(1,m-1):D[0,i]=1
    V=eye(m)[:-1,:].col_join(Matrix([[-1]*(m-1)+[0]])).col_join(eye(m)[-1,:])
    W=V*diag(D.T*D,1)*V.T
    C=Matrix.vstack(*[e[i,:]+e[(i+1)%m,:]+e[0 if i in [0,2] else m,:] for i in range(m)],e[0,:]+2*e[1,:])
    assert abs(C.det(method='domain-ge'))==6 and all(sum(col)%2==0 for col in zip(*C[:m,:].tolist()))
    assert all(x.is_Integer for x in C.inv()*(ones(r)+W))
    T=eye(r).col_join(2*e[m,:]-e[0,:]);A=T*C
    assert A[-1,:]==3*e[1,:] and min(A)>=0
    assert C*ones(r,1)==3*ones(r,1)
    if m==12:
        K=3*C.inv()*W*T.T
        assert min(K)==-451 and all((x+1)%3==0 for x in K)
        assert C.det()==-6 and C.adjugate(method='berkowitz')*(ones(r)+W) % 6==zeros(r)
        from math import gcd
        assert gcd(*list(ones(1,m)*C[:m,:]))==2
        N=1024
        B=(K+N*ones(r,r+1))/3
        assert min(B)==191 and all(x.is_Integer for x in B)
        assert A*B==N*ones(r+1)+T*W*T.T
        print('m = 12, index 6, facet gcd 2, minimum correction -451, N = 1024, minimum right entry 191')
    N=4**10
    B=C.inv()*(N*ones(r)+W)*T.T
    assert min(B)>=0 and all(x.is_Integer for x in B) and A*B==N*ones(r+1)+T*W*T.T
    print('determinant 6, m =',m,'product verified at',N)
if __name__=='__main__':
    for m in (12,24,48):determinant_six(m)
