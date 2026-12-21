"""Cross-checks using only integer and rational arithmetic."""
from witnesses import *
from pathlib import Path
def check_E(E,Y,gamma,p):
    m=E.rows
    assert min(E*Y.T)>=-1
    assert ones(1,m)*E==zeros(1,m-1)
    assert abs(E[:-1,:].det())==1
    assert all((p*z-1)%m==0 for z in E*gamma)
def check_paths():
    n=0
    for m in [4,5,6,7,8,9,10,11,12,13,15,17,21,25,27,29,31]:
        gamma=Matrix(range(1,m))
        G=form(gamma)
        a,b=0,2
        Y,d=points(m,a,b)
        H=max(sum(map(abs,r)) for r in (Y*G).tolist())
        for p in range(1,m):
            if gcd(m,p)>1:continue
            E=odd_repair(m,p)
            check_E(E,Y,gamma,p)
            P=m*(4*H+1)+p
            A,B=large(G,Y,d,-1,E,P,1)
            verify(A,B,G,Y,d,-1,P)
            n+=1
    print('F16 and odd repair, full unit classes with Q=1:',n)
def check_chain():
    count=0; primes=set()
    for m in [4,5,6,7,8,9,10,12,14,15,18,21,30]:
        for gamma in (Matrix(range(1,m)),Matrix([1]*(m-1)),Matrix([1,1,2]+[1]*(m-4))):
            G=form(gamma)
            for a,b in [(0,1),(0,2),(2,0)]:
                Y,d=points(m,a,b)
                for s in [-1,1]:
                    for ell in [2,3,5,7]:
                        if m%ell or (sum(gamma)+s)%ell==0:continue
                        A,B,N=chain(G,a,b,Y,d,s,ell)
                        verify(A,B+13*ones(m+1,m+2),G,Y,d,s,N+ell*13)
                        count+=1;primes.add(ell)
    print('Chain certificates and their lifts:',count,'primes',sorted(primes))
def check_F17():
    R=[list(map(int,l.split())) for l in Path(__file__).with_name('power64.txt').read_text().splitlines()]
    A,B=Matrix(R[:8]),Matrix(R[8:])
    Y,d=points(6,0,1);Y[-1,:]=eye(5)[0,:];d[-1]=6
    G=form(Matrix(range(1,6)))
    assert min(Y*G*Y.T-d*d.T)==-29
    assert ones(1,7)*B==24*ones(1,8)
    for k in range(3,81):
        verify(A+((4**k-64)//24)*ones(8,7),B,G,Y,d,-1,4**k)
    print('Original height six, powers 4^k at k = 3..80 verified')
def check_fable():
    Y,d=points(6,0,3)
    for sign in [-1,1]:
        G=fable(sign);gamma=G.inv()*ones(5,1)
        rho=sum(gamma)+sign
        S=Y*G*Y.T+sign*d*d.T
        assert min(S)==(-28 if sign<0 else -15)
        assert rho==(12 if sign<0 else 18)
        print('F18' if sign<0 else 'F19','rho',rho,'min perturbation entry',min(S))
        for p in [5,7]:
            E=tree6(p,sign);check_E(E,Y,gamma,p)
            A0,B0=large(G,Y,d,sign,E,p,1)
            start=p+6*max(0,-min(A0[:,:6]))
            A,B=large(G,Y,d,sign,E,start,1)
            verify(A,B,G,Y,d,sign,start)
            C,L,R,q=circ(G,0,3,p,Y,d,sign)
            verify(C,L+q*R,G,Y,d,sign,p*q)
            print('unit',p%6,'tree sufficient from P =',start,'circulant Q =',q)
            for P in range(p,340,6):
                C,L,R,v=circ(G,0,3,P,Y,d,sign)
                assert v<=q
                verify(C,L+q*R,G,Y,d,sign,P*q)
def check_general():
    counts=[0,0]
    for m in [4,6,8,10,12,14,18,20,22,24,28,30]:
        for sign in [-1,1]:
            gamma,a,b,_=corrected(m,1,sign)
            Y,d=points(m,a,b)
            G=form(gamma,sign>0)
            assert abs(G.det())==1 and G*gamma==ones(m-1,1)
            assert (sum(gamma)+sign)%m==0
            H=max(sum(map(abs,r)) for r in (Y*G).tolist())
            P0=m*(2*H+1)
            Q0=0
            for u in range(1,m):
                if gcd(u,m)>1:continue
                E=corrected(m,u,sign)[-1]
                check_E(E,Y,gamma,u)
                for Q in (1,7):
                    A,B=large(G,Y,d,sign,E,P0+u,Q)
                    verify(A,B,G,Y,d,sign,(P0+u)*Q)
                    counts[0]+=1
                for p in [u if u>1 else 1+m,u+2*m]:
                    A,B,C,q=circ(G,a,b,p,Y,d,sign)
                    Q0=max(Q0,q)
                    verify(A,B+q*C,G,Y,d,sign,p*q)
                    counts[1]+=1
            if m==30:
                print('Order 32: sign',sign,'rho',sum(gamma)+sign,'H',H,'P0',P0,'Q0',Q0,'safe cutoff',P0*Q0)
    print('Corrected paths and circulants verified:',counts)
if __name__=='__main__':
    check_F17();check_fable();check_paths();check_chain();check_general()
