"""Exact verification of the 84 products and their two lifts at order four.
Only the Python standard library is required. No search for a negative result.
"""

Y=[[-7,6],[1,-1],[-4,7],[-2,-2]]
v=(-7,-8)
D=[(-1,0,0,-1),(-1,-1,0,1),(-2,-1,-1,-1),(-1,-1,-1,0),
   (-1,1,0,-1),(-2,-1,1,0),(-1,0,0,1),(-3,-2,-2,-1),(-5,-3,2,1)]
def tr(A):return list(map(list,zip(*A)))
def dot(a,b):return sum(x*y for x,y in zip(a,b))
def mm(A,B):return [[dot(a,b) for b in zip(*B)] for a in A]
def det(R):
    (a,b,c),(d,e,f),(g,h,i)=R
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)
def solve(R,y):
    d=det(R)
    if d==0:return None
    result=[]
    for k in range(3):
        M=tr(R);M[k]=list(y)
        b=det(M)
        if b%d or b//d<0:return None
        result.append(b//d)
    return result
W=mm(Y,tr(Y))
def shift(n):return [[n+x for x in row] for row in W]
ids={1:[1, 9, 2, 8, 1, 2, 2, 3, 1, 2, 6, 3, 1, 2, 6, 3, 1, 4, 1, 3, 1, 4, 5, 3, 7, 4, 5, 2],
29:[2, 1, 5, 1, 23, 10, 6, 8, 23, 4, 1, 3, 3, 12, 2, 22, 23, 23, 20, 1, 19, 7, 4, 1, 24, 21, 28, 24],
841:[2, 1, 2, 1, 15, 15, 1, 2, 15, 2, 1, 1, 1, 1, 2, 2, 2, 15, 1, 1, 1, 5, 1, 1, 15, 1, 15, 1]}
def trial(p,q):
    index=ids[q][p%29-1]-1
    X=shift(p*q)
    if q==1:
        for ix in (index,):
            a,b,c,d=D[ix]
            L=[(a,b),(c,d),(-a-c,-b-d)]
            s=[p*dot(row,v)%29 for row in L]
            B=[[z+dot(row,y) for y in Y] for z,row in zip(s,L)]
            if min(s)<1 or sum(s)!=29 or min(map(min,B))<0:continue
            A=[solve(tr(B)[:3],r[:3]) for r in X]
            if all(A):return ix+1,A,B,s,[1,1,1]
    else:
        for ix in (index,):
            if ix<14: x,y=(-1,0,1),(ix,-1,1-ix)
            elif ix<28:x,y=(-1,1,0),(ix-14,13-ix,1)
            else:raise AssertionError(ix)
            t=[(3*g+25*h)*pow(p,-1,29)%29 for g,h in zip(x,y)]
            if min(t)<1 or sum(t)!=29:continue
            u=[(p*k-3*g-25*h)//29 for k,g,h in zip(t,x,y)]
            A=[[l+i*g+j*h for l,g,h in zip(u,x,y)] for i,j in [(1,0),(0,1),(0,0),(1,1)]]
            if min(map(min,A))<0:continue
            BT=[solve(A[:3],r[:3]) for r in tr(X)]
            if all(BT):return ix+1,A,tr(BT),[1,1,1],t
    raise AssertionError((p,q))
def check():
    if not __debug__:raise SystemExit('Run without -O')
    assert W==[[85,-13,70,2],[-13,2,-11,0],[70,-11,65,-6],[2,0,-6,8]]
    assert mm([[3,25,1]],Y[:3])==[[0,0]]
    assert det([[1]+y for y in Y[:3]])==29
    for start,q in [(699,1),(15,29),(2,841)]:
        choices=[]
        for i in range(1,29):
            p=start+(i-start)%29
            k,A,B,s,t=trial(p,q)
            choices.append(k)
            assert [dot(a,s) for a in A]==[p]*4 and [dot(t,b) for b in tr(B)]==[29*q]*4
            assert dot(t,s)==29 and min(s+t)>0 and min(map(min,A+B))>=0
            for j,l in [(0,0),(1,0),(0,1),(1,1),(29**30,29**27)]:
                Ap=[[a+j*b for a,b in zip(row,t)] for row in A]
                Bp=[[b+l*k for b in row] for k,row in zip(s,B)]
                assert mm(Ap,Bp)==shift((p+29*j)*(q+l))
        print(start,q,choices)
    print('84 products and all lift identities verified.')
if __name__=='__main__':check()
