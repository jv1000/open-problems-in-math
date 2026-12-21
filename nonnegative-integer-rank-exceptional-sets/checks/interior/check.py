"""Finite stress tests for the proposed interior theorem, with no solver imports.
Python >= 3.10, standard library. Run without -O. No files are written.
"""
from math import gcd, lcm, prod
from collections import Counter
from itertools import product, combinations
from random import Random
if not __debug__:raise ValueError("Assertions must be enabled")
rng=Random(334881)
def dot(a,b):return sum(x*y for x,y in zip(a,b,strict=True))
def tr(M):return list(map(list,zip(*M,strict=True)))
def mv(M,v):return [dot(a,v) for a in M]
def mul(A,B):
    T=tr(B)
    return [[dot(a,b) for b in T] for a in A]
def eye(n):return [[int(i==j) for j in range(n)] for i in range(n)]
def det(M):
    if len(M)==1:return M[0][0]
    if len(M)==2:return M[0][0]*M[1][1]-M[0][1]*M[1][0]
    return sum((-1)**i*v*det([a[:i]+a[i+1:] for a in M[1:]]) for i,v in enumerate(M[0]) if v)
def bezout(a,b):
    x,y,u,v=1,0,0,1
    while b:
        q=a//b
        a,b,x,y,u,v=b,a-q*b,u,v,x-q*u,y-q*v
    return (a,x,y) if a>=0 else (-a,-x,-y)
def add(a,b,c):return [x+c*y for x,y in zip(a,b,strict=True)]
def divide(a,b):
    q,r=divmod(a,b)
    assert r==0
    return q
def rows(A,inv,i,j,a,b,c,d):
    # Update A by a unimodular 2-by-2 block on the left, its inverse on the right.
    assert a*d-b*c==1
    X,Y=A[i],A[j]
    A[i],A[j]=([a*x+b*y for x,y in zip(X,Y)],[c*x+d*y for x,y in zip(X,Y)])
    for R in inv:
        R[i],R[j]=d*R[i]-c*R[j],-b*R[i]+a*R[j]
def reduce_tail(V,I,w,i):
    for j in range(i+1,len(w)):
        a,b=dot(V[i],w),dot(V[j],w)
        if a==b==0:continue
        g,x,y=bezout(a,b)
        rows(V,I,i,j,x,y,-b//g,a//g)
def positive_change(w):
    k=len(w)-1
    h=w[0]
    assert h>=k+1 and gcd(*w)==1
    V,I=eye(k+1),eye(k+1)
    reduce_tail(V,I,w,1)
    g,x,y=bezout(h,dot(V[1],w))
    assert g==1
    for i,a in [(0,x),(1,y)]:
        rows(V,I,2,i,1,a,0,1)
    for j in range(1,k+1):
        if j!=2:rows(V,I,j,2,1,1-dot(V[j],w),0,1)
    for j in range(1,k+1):rows(V,I,0,j,1,-1,0,1)
    assert mv(V,w)==[h-k]+[1]*k and I[0]==[1]*(k+1)
    assert mul(V,I)==eye(k+1)
    return V,I
def change(k,steps):
    A,I=eye(k),eye(k)
    for _ in range(steps):
        i,j=rng.sample(range(k),2)
        rows(A,I,i,j,1,rng.choice([-2,-1,1,2]),0,1)
    assert mul(A,I)==eye(k)
    return A,I
def sample(k,d,mode):
    # Unimodular transports of e_1 and the pairs e_1 +/- d e_1, e_1 +/- e_i.
    # All rows together span Z^k and have the origin strictly inside when d>1.
    U,Ui=change(k,2*k)
    e=eye(k)[0]
    Y=[e]
    for i,v in enumerate(eye(k)):
        for sign in (-1,1):
            Y.append(add(e,v,sign*(d if i==0 else 1)))
    assert d>=2
    Y=mul(Y,U)
    alpha=tr(Ui)[0]
    E=eye(k)
    if mode==1:E[0][0]=-1
    if mode==2:E[0],E[1]=E[1],E[0]
    F,Fi=change(k,k)
    G=mul(mul(tr(F),E),F)
    Gi=mul(mul(Fi,E),tr(Fi))
    assert mul(G,Gi)==eye(k) and all(dot(a,alpha)%d==1 for a in Y)
    return Y,alpha,G,Gi
stats=Counter()
def construct(k,d,Y,alpha,G,Gi,P,Q):
    N=P*Q
    phi=mv(Gi,alpha)
    c=dot(phi,alpha)
    delta=gcd(d,1+c*N)
    h=d*delta
    if h<k+1:return
    # Alternate between all valid assignments for the prime powers not used by P or Q.
    choices=[(D,d//delta//D) for D in range(1,d//delta+1) if (d//delta)%D==0
        and gcd(D,d//delta//D)==gcd(D,Q)==gcd(d//delta//D,P)==1]
    assert choices
    D,E=rng.choice(choices)
    m=delta*D
    a=delta*E
    u=m*P
    v=a*Q
    assert u*v==h*N and m*a==h and gcd(Q,m)==gcd(P,a)==1
    V,I=eye(k),eye(k)
    reduce_tail(V,I,phi,0)
    assert mv(V,phi)==[1]+[0]*(k-1)
    # H has columns V^T diag(m,1,...). I^T gives coordinates before division.
    def coord(y):
        t=mv(tr(I),y)
        t[0]=divide(t[0],m)
        return t
    H=tr([[m*x for x in V[0]]]+V[1:])
    z0=(divide(1+c*N,delta)*pow(E*Q,-1,D))%D
    z=[x*z0 for x in V[0]]
    bnum=add([a*x for x in z],alpha,-P)  # b=bnum/a
    assert gcd(a,*bnum)==1 and gcd(m,dot(phi,bnum))==1
    assert (Q*dot(phi,bnum)-1)%m==0
    A0=[[divide(P+dot(y,bnum),a)]+row for y,row in zip(Y,mul(Y,H))]
    B0=tr([[v]+coord(add(mv(G,y),bnum,-Q)) for y in Y])
    s0=[h]+coord([-m*x for x in bnum])
    X=[[N+x for x in row] for row in mul(mul(Y,G),tr(Y))]
    assert mul(A0,B0)==X and mv(A0,s0)==[u]*len(Y)
    L,R=positive_change(s0)
    A,B=mul(A0,R),mul(L,B0)
    s,t=mv(L,s0),R[0]
    assert min(s+t)>0 and dot(s,t)==h
    assert mv(A,s)==[u]*len(Y) and mv(tr(B),t)==[v]*len(Y)
    assert mul(A,B)==X
    # Form genuine nonnegative products and verify all entries from scratch.
    i=max([0]+[-(x//y) for row in A for x,y in zip(row,t)])+rng.randrange(4)
    j=max([0]+[-(x//y) for row in tr(B) for x,y in zip(row,s)])+rng.randrange(4)
    left=[add(row,t,i) for row in A]
    right=tr([add(row,s,j) for row in tr(B)])
    moved=(P+a*i)*(Q+m*j)
    assert min(map(min,left))>=0 and min(map(min,right))>=0
    assert mul(left,right)==[[moved-N+x for x in row] for row in X]
    stats['products']+=1
    for key,test in [('delta > 1',delta>1),('1 < delta < d',1<delta<d),
            ('d < r',d<k+1),('both D,E > 1',min(D,E)>1),('delta,D,E > 1',min(delta,D,E)>1),
            ('gcd(delta,d/delta)>1',gcd(delta,d//delta)>1),('h = r',h==k+1),
            ('no unit coordinate in alpha',all(gcd(x,d)>1 for x in alpha)),
            ('P and Q share a prime outside d',gcd(P,Q)>1),('index 10',d==10)]:
        stats[key]+=int(test)
for k in range(2,7):
    for d in [*range(2,32),36,42,60,72,90,105,210]:
        for mode in range(3):
            Y,alpha,G,Gi=sample(k,d,mode)
            for j in range(12):
                P,Q=(1,1) if j==0 else (rng.randrange(1,3*d),rng.randrange(1,3*d))
                if gcd(P,Q,d)==1:construct(k,d,Y,alpha,G,Gi,P,Q)
print("Constructive tests by overlapping category")
for label,n in stats.items():print(f"  {label}: {n}")
assert min(stats.values())>0

# A separate necessity check. No positive-basis routine or construction above is used.
# Y rows based at e_1 with differences spanning d Z x Z. In saturation coordinates
# (d x0,x1+x0,x2), the three columns below generate the input lattice.
def divisors(n):return [i for i in range(1,n+1) if n%i==0]
def admissible(d,N,G):
    ((aa,bb),(_,cc))=G
    index=d*d*N
    cols=[(d*N,N+aa,bb),(0,d*aa,d*bb),(0,bb,cc)]
    # Enumerate all positive diagonal column HNF bases [[a,b,c],[0,f,g],[0,0,j]].
    for j in divisors(gcd(*(z for x,y,z in cols))):
        for f in divisors(index//j):
            for g in range(f):
                if any((y-g*(z//j))%f for x,y,z in cols):continue
                pairs=[(x,(y-g*(z//j))//f,z//j) for x,y,z in cols]
                for a in divisors(index//j//f):
                    for b in range(a):
                        rhs=[((x-b*y)%a,z) for x,y,z in pairs]
                        if any(not z and r for r,z in rhs):continue
                        for c in range(a):
                            if all((z*c-r)%a==0 for r,z in rhs):
                                # e0=(d,1,0) in saturation coordinates. First
                                # coordinate content is gcd(a,b,c)/d.
                                u=f*(a//gcd(a,d*f-b))
                                yield (divide(u*d,gcd(a,b,c)),u,divide(N*d,gcd(a,b,c)))
count=cases=0
for d,N,G in product(range(1,8),range(1,10),[
        ((1,0),(0,1)),((0,1),(1,0)),((0,1),(1,1)),((1,2),(2,3))]):
    alpha_Ginv_alpha=G[1][1]*det(G)
    bound=d*gcd(d,1+N*alpha_Ginv_alpha)
    actual=Counter(admissible(d,N,G))
    predicted=Counter()
    for a,b,P in product(divisors(d),divisors(d),divisors(N)):
        Q=N//P
        g=gcd(a,b)
        if gcd(P,a)==gcd(Q,b)==1 and (1+N*alpha_Ginv_alpha)%g==0:
            predicted[(a*b,b*P,a*Q)]+=g
    assert predicted==actual,(d,N,G,predicted,actual)
    heights=[h for h,u,v in actual.elements()]
    assert max(heights)==bound and all(bound%h==0 for h in heights)
    count+=len(heights)
    cases+=1
print(f"All {count} intermediate lattices for {cases} small inputs matched the full (h,u,v) distribution.")
def geometry(Y):
    D=[add(y,Y[0],-1) for y in Y[1:]]
    return gcd(*(det(T) for T in combinations(Y,2))),gcd(*(det(T) for T in combinations(D,2)))
for index,Y,w in [(10,[[1,0],[0,1],[-3,-6],[-2,-7]],[3,6,1,0]),
    (25,[[1,-19],[0,1],[-2,16],[3,-34]],[2,22,1,0]),
    (29,[[-7,6],[1,-1],[-4,7],[-2,-2]],[3,25,1,0])]:
    assert geometry(Y)==(1,index)
    assert mv(tr(Y),w)==[0,0] and det([x+[1] for x in Y[:3]])!=0
print("Spanning and interior triangles checked at indices 10, 25, 29.")
print("PASS")
