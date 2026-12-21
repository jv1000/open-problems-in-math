"""Construct both factors for selected instances of the splitting lemma.
Select exact lattice bases with rational arithmetic and verify the final products.
"""
from math import gcd
import sympy as S
from witnesses import form
def positive_coordinates(t,h):
    # Coordinate change R preserving the first covector until the last operation.
    r=t.rows
    R=S.eye(r)
    for i in range(2,r):
        x,y=(R*t)[1],(R*t)[i]
        if x==0 and y==0:continue
        s,u,g=S.gcdex(x,y)
        X,Y=R[1,:],R[i,:]
        R[1,:]=s*X+u*Y
        R[i,:]=(-y//g)*X+(x//g)*Y
    v=int((R*t)[1])
    assert gcd(h,v)==1
    w=pow(v,-1,h)
    R[2,:]+=w*R[1,:]+((1-v*w)//h)*R[0,:]
    R[1,:]+=(1-v)*R[2,:]
    for j in range(3,r):R[j,:]+=R[2,:]
    for j in range(1,r):R[0,:]-=R[j,:]
    assert R*t==S.Matrix([h-r+1]+[1]*(r-1))
    assert abs(R.det())==1
    return R
def case(m,sig,a,b,d,n1,n2,variant,z1,z2):
    r,h=m+1,a*b*d
    assert m%(a*b)==0 and b%d==0 and gcd(a*n1,b)==gcd(a,n2)==1 and h>m
    w=S.Matrix(range(1,m))
    G=form(w)
    F=S.diag(G,sig)
    g=F.inv()*S.ones(m,1)
    rho=int(sum(g))
    assert (1+rho*n1*n2)%d==0
    # Change n2 by a multiple of h and n1 by a multiple of bd.
    q0=b*n2
    beta=((1+rho*n1*n2)//d)*pow(a*n1,-1,b)%b
    K=S.eye(r)
    K[1:,0]=-S.Rational(q0,h)*g
    K[1,0]+=beta
    K[1,1]=b
    for j in range(2,r):K[1,j]=-1
    t=K.inv()[:,0]*h
    assert all(x.is_Integer for x in t)
    R=positive_coordinates(t,h)
    V=S.eye(m)[:-1,:].col_join(S.Matrix([[-1]*(m-1)+[0]])).col_join(S.eye(m)[-1,:])
    if variant==0:extra=V[0,:]+m*V[m,:]
    if variant==1:extra=V[m,:]+V[0,:]-V[2,:]
    if variant==2:extra=5*V[m,:]+13*V[0,:]-17*V[1,:]
    V=V.col_join(extra)
    B0=K*R.inv()
    assert B0[0,:]==S.ones(1,r)
    N1=n1*pow(z1,S.totient(b*d)*32)
    N2=n2*pow(z2,S.totient(h)*32)
    assert (N2-n2)%h==0 and (N1-n1)%(b*d)==0
    p,q=d*a*N1,b*N2
    A=(B0.inv()*S.Matrix.vstack(p*S.ones(1,m+2),V.T)).T
    B=B0.T*S.Matrix.vstack(S.Rational(q,h)*S.ones(1,m+2),F*V.T)
    assert all(x.is_Integer and x>=0 for x in A) and all(x.is_Integer and x>=0 for x in B)
    assert A*B==N1*N2*S.ones(m+2)+V*F*V.T
    print('m',m,'sign',sig,'a,b,d',a,b,d,'point',variant,'verified',m+2,'by',r,'and',r,'by',m+2)
if __name__=='__main__':
    if not __debug__:raise SystemExit('Use Python without -O')
    for v in range(3):
        case(6,-1,1,3,3,4,4,v,2,2)
        case(10,1,1,5,5,2,2,v,2,2)
        case(30,-1,2,15,3,4,25,v,2,5)
        case(30,-1,5,6,3,25,4,v,5,2)
        case(30,1,5,6,3,5,4,v,5,2)
