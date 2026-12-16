"""Exact test of marked endpoint recovery on the ellipse (3 cos u,2 sin u).

Work in the full finite-dimensional algebra of reduced impact lists over
F_p, without choosing or approximating roots. The terminal center is
computed by reflecting in each normal. A square-free full-degree polynomial
for one observable proves separation of the lists on this specialization.
"""
from operator import mul
from fractions import Fraction
import sympy as sp

P=1000003

def scalar(a):
    x=Fraction(a)
    return x.numerator*pow(x.denominator,-1,P)%P

def eye(n,a=1):
    a=scalar(a)
    return [[a if i==j else 0 for i in range(n)] for j in range(n)]

def combine(*xs):
    return [[sum(t)%P for t in zip(*rows)] for rows in zip(*xs)]

def scale(k,M):
    c=scalar(k)
    return [[c*x%P for x in row] for row in M]

def prod(A,B):
    Bt=list(zip(*B))
    return [[sum(map(mul,row,col))%P for col in Bt] for row in A]

def solve(A,B):
    # Solve A X = B in F_p, requiring a unit pivot at every stage.
    M=[x+y for x,y in zip(A,B)]
    n=len(M)
    for i in range(n):
        j=next(j for j in range(i,n) if M[j][i])
        M[i],M[j]=M[j],M[i]
        a=pow(M[i][i],-1,P)
        z=[a*x%P for x in M[i]]
        M[i]=z
        for j in range(n):
            if j!=i and M[j][i]:
                b=M[j][i]
                M[j]=[(x-b*y)%P for x,y in zip(M[j],z)]
    return [row[n:] for row in M]

def lift(A,d):
    n=len(A)
    return [[0]*(n*j)+row+[0]*(n*(d-1-j)) for j in range(d) for row in A]

def adjoin(coeffs):
    # Matrix for multiplication by T in the free module
    # previous_algebra[T] modulo the new monic polynomial.
    n=len(coeffs[0]);d=len(coeffs)-1
    T=eye(n*d,0)
    inv=solve(coeffs[-1],eye(n))
    for i in range((d-1)*n):
        T[i+n][i]=1
    for j,A in enumerate(coeffs[:-1]):
        col=scale(-1,prod(inv,A))
        for i,v in enumerate(col):
            T[j*n+i][-n:]=v
    return T

def separation(X):
    n=len(X)
    # 1, X, ..., X^{n-1} applied to the unit of the algebra
    u=[[int(i==0)] for i in range(n)]
    K=[]
    for j in range(n):
        K.append([a[0] for a in u])
        u=prod(X,u)
    M=[list(c) for c in zip(*K)]
    coeffs=solve(M,u)
    z=sp.Symbol('z')
    f=sp.Poly.from_list([1]+[-k[0] for k in reversed(coeffs)],z,modulus=P)
    assert f.degree()==n and f.gcd(f.diff()).degree()==0
    # Cross-check by direct modular Horner evaluation on the unit.
    v=[[int(i==0)] for i in range(n)]
    for c in f.all_coeffs()[1:]:
        v=prod(X,v);v[0][0]=(v[0][0]+int(c))%P
    assert all(k==[0] for k in v)

def trajectory(R,length):
    a,b=3,2
    # Rational starting center. R=1 is strong and R=6 weak.
    X,Y=eye(1,3+Fraction(R,3)),eye(1,Fraction(1,2))
    prev=None; rows=[]
    for level in range(1,length+1):
        n=len(X)
        Z=combine(prod(X,X),prod(Y,Y),eye(n,-R**2))
        A=combine(Z,scale(-2*a,X),eye(n,a*a))
        B=scale(-4*b,Y)
        C=combine(scale(2,Z),eye(n,4*b*b-2*a*a))
        E=combine(Z,scale(2*a,X),eye(n,a*a))
        co=[A,B,C,B,E]
        if prev is not None:
            # Remove only the immediately preceding root, at the shared center.
            out=[co[-1]]
            for H in reversed(co[1:-1]):
                out.append(combine(H,prod(prev,out[-1])))
            assert combine(A,prod(prev,out[-1]))==eye(n,0)
            co=out[::-1]
        d=len(co)-1
        T=adjoin(co)
        if prev is not None:
            solve(combine(T,scale(-1,lift(prev,d))),eye(n*d))
        X=lift(X,d);Y=lift(Y,d)
        n*=d; I=eye(n); t2=prod(T,T)
        inv=solve(combine(I,t2),I)
        per=combine(I,scale(-1,t2))
        x=scale(a,prod(inv,per))
        y=scale(2*b,prod(inv,T))
        dx=combine(X,scale(-1,x));dy=combine(Y,scale(-1,y))
        assert combine(prod(dx,dx),prod(dy,dy))==eye(n,R**2)
        U=scale(-2*a,T);V=scale(b,per)
        dot=combine(prod(dx,U),prod(dy,V))
        solve(dot,I)  # all intersections transverse
        norm=combine(prod(U,U),prod(V,V))
        change=scale(-2,solve(norm,dot))
        X=combine(X,prod(change,U));Y=combine(Y,prod(change,V))
        prev=T
        assert n==4*3**(level-1)
        separation(X)
        rows.append(n)
    print('radius %s: distinct terminal x coordinates over the algebraic closure at depths 1..%d: %s'%(R,length,rows))

if __name__=='__main__':
    assert sp.isprime(P)
    print('exact ellipse test over F_%d, including all algebraic choices after reduction'%P)
    for r in (1,2,6):
        trajectory(r,4)

