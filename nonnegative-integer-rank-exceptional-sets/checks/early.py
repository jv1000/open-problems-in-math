"""Exact, finite decision on the two eight-point examples. Run with assertions enabled."""
from pathlib import Path
from math import gcd
from itertools import combinations
from witnesses import *
Y,d=points(6,0,3)

def comp(n,k=6):
    if k==1:
        yield (n,)
        return
    for i in range(n+1):
        for r in comp(n-i,k-1):
            yield (i,)+r

def rows(s,p,q):
    g=[int(x) for x in fable(s).inv()*ones(5,1)]
    for v in comp(6*q):
        if v[0]-v[3]<-q:
            continue
        e=tuple(x-q for x in v[:5])
        if p*sum(x*y for x,y in zip(e,g))%6==1:
            yield e

def check_seeds(s):
    G=fable(s)
    vals=[]
    for line in Path(__file__).with_name('seeds.txt').read_text().splitlines():
        sign,p,q,*v=map(int,line.split())
        if sign!=s:
            continue
        A,B=Matrix(8,7,v[:56]),Matrix(7,8,v[56:])
        b=p-sum(A[6,:6])
        assert b>=1 and A[:,6]==d
        assert A*Matrix([1]*6+[b])==p*ones(8,1)
        assert ones(1,6)*B[:6,:]==6*q*ones(1,8)
        verify(A,B,G,Y,d,s,p*q)
        verify(A+ones(8,1)*Matrix([[2]*6+[0]]),
               B+3*Matrix([1]*6+[b])*ones(1,8),G,Y,d,s,(p+12)*(q+3))
        vals.append((p,q))
    assert len(vals)==8
    # No gap can occur at or above this product by taking p as the 6-coprime part.
    upper=max(p for p,q in vals)*max(q for p,q in vals)
    assert all((p,1) in vals for p in ([53,61] if s<0 else [37,41]))
    assert all(any(v==p for v,q in vals) for p in (5,7))
    out=[]
    for N in range(29 if s<0 else 16,upper+1):
        splits=[(p,N//p) for p in range(2,N+1) if N%p==0 and gcd(p,6)==1]
        if splits and not any(p>=a and p%6==a%6 and q>=b for p,q in splits for a,b in vals):
            out.append(N)
    return out

def det5(M):
    # Fraction-free elimination on integer lists.
    z=[list(v) for v in M]
    prev=1
    for j in range(4):
        for k in range(j,5):
            if z[k][j]:
                break
        else:
            return 0
        z[k],z[j]=z[j],z[k]
        for k in range(j+1,5):
            for h in range(j+1,5):
                u=z[j][j]*z[k][h]-z[k][j]*z[j][h]
                assert u%prev==0
                z[k][h]=u//prev
        prev=z[j][j]
    return abs(z[4][4])

def q_one(s,p):
    # Largest still uncovered p in this residue class. Nonexistence descends.
    L=list(rows(s,p,1))
    valid=set(L)
    G=fable(s)
    count=unit_count=0
    for a,b,c,e,f in combinations(L,5):
        g=tuple(-x-y-z-u-v for x,y,z,u,v in zip(a,b,c,e,f))
        if g<=f or g not in valid:
            continue
        count+=1
        if det5([a,b,c,e,f])!=1:
            continue
        unit_count+=1
        E=Matrix([a,b,c,e,f,g])
        R=(Y[:6,:]*G).row_join(p*ones(6,1))*E.row_join(ones(6,1)).inv()
        if min(R)<0 or any(not t.is_integer for t in R):
            continue
        x=Matrix([[max(0,t) for t in R[3,:]-R[0,:]]])
        b0=p-sum(x)
        last=b0*ones(1,8)+s*d.T-x*E*Y.T
        if b0>0 and min(last)>=0:
            raise AssertionError((s,p,E))
    print('Q=1, sign',s,'p',p,'candidate rows',len(L),'zero-sum sets',count,'bases',unit_count,'feasible 0')

def dot(x,y):
    return x[0]*y[0]+x[1]*y[1]+x[2]*y[2]+x[3]*y[3]+x[4]*y[4]

def pair_search(s,p,q):
    # Search for six pairs simultaneously. Only necessary conditions are used.
    G=fable(s)
    F=[[int(z) for z in r] for r in G.inv().tolist()]
    L=[]
    for v in comp(p):
        u=[6*z-p for z in v]
        normal=[dot(f,u) for f in F]
        L.append((v+(max(0,v[3]-v[0]),max(0,v[0]-v[3])),normal))
    L.sort(key=lambda t:-t[0][7])
    T=[e+( -sum(e),0,e[0]-e[3]) for e in rows(s,p,q)]
    X=[[int(z) for z in row] for row in (p*q*ones(8)+Y*G*Y.T+s*d*d.T).tolist()]
    count=[0]*7
    def rec(k,left,right,M):
        count[k]+=1
        if k==6:
            raise AssertionError('A candidate survived all pruning')
        for i in range(len(left)-(5-k)):
            u,y=left[i]
            if k==0 and u[7]==0:
                break
            off=[]
            diag=[]
            for v in right:
                val=dot(v,y)
                if val==-1:
                    off.append(v)
                if val==5:
                    diag.append(v)
            if len(off)<5-k:
                continue
            for v in diag:
                if any(z*(q+t)>h for z,row in zip(u,M) if z for t,h in zip(v,row)):
                    continue
                newleft=[(w,l) for w,l in left[i+1:] if dot(v,l)==-1]
                if len(newleft)<5-k:
                    continue
                newM=[[h-z*(q+t) for t,h in zip(v,row)] for z,row in zip(u,M)]
                rec(k+1,newleft,off,newM)
    rec(0,L,T,X)
    print('Q>1, sign',s,'p',p,'Q',q,'search nodes by depth',count)

if __name__=='__main__':
    for s in [-1,1]:
        left=check_seeds(s)
        print('Uncovered nonsmooth N after the eight products, sign',s,left)
        cases={(p,n//p) for n in left for p in range(2,n+1) if n%p==0 and gcd(p,6)==1}
        for u in (1,5):
            q_one(s,max(p for p,q in cases if q==1 and p%6==u))
        for p,q in sorted(cases):
            if q>1:
                pair_search(s,p,q)
        print('All remaining splits excluded for sign',s)

