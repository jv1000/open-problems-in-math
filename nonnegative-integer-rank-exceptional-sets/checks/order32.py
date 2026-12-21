"""Make or verify the complete order-32 inputs. No write occurs without --write."""
from witnesses import *
from test_witnesses import check_E
from pathlib import Path
import sys
dest=Path(__file__).resolve().parent/'matrices'
def save(name,M):
    body=''.join(','.join(map(str,row))+'\n' for row in M.tolist())
    file=dest/(name+'.csv')
    if '--write' in sys.argv:
        dest.mkdir(exist_ok=True)
        file.write_text(body)
    assert file.read_text()==body

def gram32(gamma):
    # A smaller unimodular realization than the generic Euclidean construction.
    v=Matrix([15,14,2]+[1]*24+[0,0])
    U=zeros(29)
    anchor=3
    U[anchor,14]=1
    for i,j in zip([i for i in range(1,29) if i!=14],[j for j in range(29) if j not in (anchor,4)]):
        U[j,i]=1
        U[anchor,i]=1-v[j]
    U[:,0]=v-U*gamma
    assert abs(U.det())==1 and U*gamma==v and U.T*v==ones(29,1)
    return U

def build(sign):
    m=30
    gamma,a,b,_=corrected(m,1,sign)
    Y,d=points(m,a,b)
    tag='gram' if sign==1 else 'negative'
    if sign>0:
        U=gram32(gamma)
        G=U.T*U
        V=(Y*U.T).row_join(d)
        save(tag+'_vectors',V)
    else:
        G=form(gamma)
    assert G*gamma==ones(29,1) and abs(G.det())==1
    W=Y*G*Y.T+sign*d*d.T
    if sign>0:
        assert W==V*V.T
    save(tag+'_G',G)
    save(tag+'_W',W)
    print(tag,'rho',sum(gamma)+sign,'min W',min(W),'max W',max(W))
    N0=max(2,1-min(W))
    for u in range(1,m):
        if gcd(m,u)>1:continue
        E=corrected(m,u,sign)[-1]
        check_E(E,Y,gamma,u)
        p=u if u>1 else 1+m
        A,B=large(G,Y,d,sign,E,p,1)
        assert all(t.is_integer for t in A)
        P=int(p+m*max(0,-min(A[:,:m])))
        A,B=large(G,Y,d,sign,E,P,1)
        verify(A,B,G,Y,d,sign,P)
        A,B0,L,Q=circ(G,a,b,p,Y,d,sign)
        verify(A,B0+Q*L,G,Y,d,sign,p*Q)
        print('residue',u,'P at least',P,'or Q at least',Q)
        N0=max(N0,(P-m)*(Q-1)+1)
    X=N0*ones(32)+W
    assert min(X)>0 and X.to_DM().rank()==31 and X==X.T
    save(tag+'_M',X)
    print('N0',N0,'min M',min(X),'rank',X.to_DM().rank())

def odd():
    count=0
    for m in (5,7,9,15,21,25,27):
        div=next((i for i in range(2,m) if m%i==0),None)
        for s in (-1,1):
            g=Matrix(range(1,m))
            if div:
                a,b=(0 if s==1 else m-2),div-1
                g[b]-=a+1
                assert (sum(g)+s)%m==0
            else:
                a,b=0,2
            G=form(g,s>0)
            assert G*g==ones(m-1,1) and abs(G.det())==1
            Y,d=points(m,a,b)
            H=max(sum(map(abs,v)) for v in (Y*G).tolist())
            for p in range(1,m):
                if gcd(p,m)>1:continue
                if div:
                    E=path(m,p)
                    E[:,a]+=E[:,b]
                else:E=odd_repair(m,p)
                check_E(E,Y,g,p)
                P=m*(1+4*H)+p
                A,B=large(G,Y,d,s,E,P,1)
                verify(A,B,G,Y,d,s,P)
                count+=1
    print('Odd-modulus exact-support products',count)

if __name__=='__main__':
    build(-1);build(1);odd()
