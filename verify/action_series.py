"""Exact local series from the velocity ODE and the radial-gauge action.
This derivation does not use either endpoint angle or an effective
curvature substitution in the action.  All variables are indeterminates.
"""
import sympy as s
from sympy.polys.rings import ring
from sympy.polys.domains import QQ

def velocity_series():
    R,q,h,u,v,r,w,a=ring("q,h,u,v,r,w,a",QQ)
    # t is distance in shape parameter. g = (log q)'.
    # W = q(t)/q(0), V = W^-2, X = q(0)^2 * position.
    order=6
    def zero():return [R.zero]*(order+1)
    def init(x):
        r=zero();r[0]=R(x)
        return r
    def term(A,B,n):
        return sum((A[j]*B[n-j] for j in range(n+1)),R.zero)
    def mul(A,B):
        return [term(A,B,k) for k in range(order+1)]
    g=[u,v,r/2,w/6,a/24,R.zero,R.zero]
    W,V=init(1),init(1)
    C,S=init(1),init(0)
    omega=zero()
    for i in range(order):
        k=i+1
        W[k]=term(g,W,i)/k
        V[k]=-2*term(g,V,i)/k
        omega[i]=q*W[i]+h*V[i]
        C[k]=-term(omega,S,i)/k
        S[k]=term(omega,C,i)/k
    Xp=mul(V,C); Yp=mul(V,S)
    def integrate(A):
        return [R.zero]+[A[n-1]/n for n in range(1,order+1)]
    X,Y,L=map(integrate,(Xp,Yp,V))
    K=integrate([term(X,Yp,i)-term(Y,Xp,i) for i in range(order+1)])
    # d^2 = X^2 + Y^2. Compute square root d with coefficient 1 at t.
    sq=[R.zero]*(order+2)
    for i in range(1,order+1):
        for j in range(1,order+2-i):
            sq[i+j]+=X[i]*X[j]+Y[i]*Y[j]
    d=zero(); d[1]=R.one
    for j in range(2,order+1):
        d[j]=(sq[j+1]-sum((d[i]*d[j+1-i] for i in range(2,j)),R.zero))/2
    # Arc derivative with respect to chord length is sqrt(1-h^2*d^2/4).
    dc=mul(mul(d,d),d)
    df=mul(mul(d,d),dc)
    act=[L[i]-d[i]+h**2*dc[i]/24+h**4*df[i]/640-h*K[i]/2 for i in range(order+1)]
    M=q**2+8*(v+u**2)-8*h**2-4*h*q
    Md=2*q**2*u+8*(r+2*u*v)+32*h**2*u+4*h*q*u
    assert act==[R.zero,R.zero,R.zero,q**2/24,R.zero,-q**2*M/1920,-q**2*Md/3840],act
    print('exact action through degree 6 from direct Frenet ODE: 1/24, 0, -W/1920, -Wprime/3840 passed')

def stationarity():
    t,dp,ddp,r,dc,cc=s.symbols('t dp ddp r dc cc')
    # Left and right node increments of s = y + t^2 V + t^4 V2+...
    # Derivative of V2 cancels in the difference at this order.
    l=t+dp*t**3-ddp*t**4/2
    b=t+dp*t**3+ddp*t**4/2
    # D(x,x+b) = b^3/24 + c(x)b^5 + c'(x)b^6/2 + ...
    # Compute at middle position, c(x-l) = cc - dc*l + ...
    left=l*l/8+5*(cc-dc*l)*l**4+3*dc*l**5
    right=dc*b**5-b*b/8-5*cc*b**4-3*dc*b**5
    residual=s.series(left+right,t,0,6).removeO()
    assert s.expand(residual-(-ddp/4-4*dc)*t**5)==0
    assert s.solve(residual.subs(dc,-r/1920),ddp)==[r/120]
    print('Euler-Lagrange coefficient of degree 5 gives 120 Vsecond = Wprime')

def kernel():
    # Differentiate the chord variance, arc correction and ordered area
    # terms before combining into an effective curvature.
    B,a,x,y,l=s.symbols('B a x y l')
    def ordered(f):
        return s.integrate(s.integrate(f,(x,0,y)),(y,0,1))
    def delta(m):
        z=(B+a)*(y-x)
        p=z**m
        outer=s.integrate(p.subs(x,l),(y,l,1))+s.integrate(p.subs(y,l),(x,0,l))
        angle=s.integrate(s.integrate(m*z**(m-1)*(B-a/2),(x,0,l)),(y,l,1))
        return s.expand(outer+angle)
    value=-(delta(2)-ordered(((B+a)*(y-x))**2))/2-B**2/8+B*delta(1)/2
    assert s.simplify(value-a*a*(-s.Rational(1,8)+s.Rational(3,4)*l*(1-l)))==0
    print('direct first-variation kernel, both signs, cancellation of all field terms passed')

if __name__=='__main__':
    velocity_series()
    stationarity()
    kernel()

