"""Exact independent tests of scalar expansions, the disk, and occupation constants."""
from fractions import Fraction as Q
from math import factorial
import sympy as s

def power(seq,m):
    # h=f^m, f h'= m h f', f(0)=h(0)=1
    assert seq[0]==1
    out=[Q(1)]
    for i in range(1,len(seq)):
        out.append(sum(((m+1)*j-i)*seq[j]*out[i-j] for j in range(1,i+1))/i)
    return out

def product(a,b):
    return [sum(a[i]*b[n-i] for i in range(n+1)) for n in range(len(a))]

def scalar():
    N=52
    sine=[Q((-1)**j,factorial(2*j+1)) for j in range(N)]
    ge=[Q(3*(-1)**j*(2*j+2),factorial(2*j+3)) for j in range(N)]
    go=[Q(3,(2*j+1)*(2*j+3)) for j in range(N)]
    assert all(x<0 for x in power(go,Q(-1))[1:])
    first=product(power(ge,Q(2,3)),power(sine,Q(-1)))
    second=power(go,Q(2,3))
    assert first[1]==Q(1,10) and second[1]==Q(2,15)
    for f in (first,second):
        assert all(x>0 for x in f)
    # w(v)=2v exp(sum ((1/P)_{j}/(2j))v^{2j}); Lagrange inversion.
    for f in (first,second):
        h=power(f,Q(-1))
        for n in (1,2,3,6,12,24,48,51):
            k=2*n+1
            a=[Q(1)]
            for i in range(1,n+1):
                a.append(sum(Q(-k,2)*h[j]*a[i-j] for j in range(1,i+1))/i)
            assert a[n]/(k*2**k)>0
    print('positive scalar coefficients through degree 102 and selected inverse coefficients through degree 103 passed')

def disk():
    # Normalize x to be the normal angle.  R=(1-eta)^-2, F=eta/R.
    t,E=s.symbols('t E', real=True,nonzero=True)
    R=1/(1-E)**2
    F=E/R
    mid=R*s.cos(t/2)-s.sqrt(1-E**2*s.sin(t/2)**2)/F
    A=s.simplify(F*mid*s.diff(mid,t))
    assert s.factor(s.diff(A,t).subs(t,0))==s.Rational(1,4)
    # In the disk s=y and the area identity reduces to beta*w^2=A.
    a,b,h=s.symbols('a b h')
    value=s.cancel(F*(R*b-h/F)*(-R*a/2+E**2*a*b/(2*F*h)))
    # sin(t/2)=a, cos(t/2)=b, cos(tau/2)=h.
    wronskian=F*(a*h-E*b*a)**2*R**2/(2*E*a*h)
    assert s.cancel(value-wronskian)==0
    print('normalized disk area coefficient and exact center Wronskian passed')

def green():
    # a=log|q(x+iy)|=Re cos(mx+imy) is a nonzero periodic test mode.
    # The horizontal variance is cosh(my)^2/2. The squared gradient
    # averaged over x is m^2 cosh(2my)/2. Test both sides of the strip.
    y,m,H=s.symbols('y m H', positive=True)
    clock=s.integrate((H-y)*m*m*s.cosh(2*m*y),(y,0,H))
    assert s.simplify(s.expand_trig(clock)-(s.cosh(m*H)**2-1)/2)==0
    # The lower half-disk comparison is exactly the odd image difference.
    R,z,c=s.symbols('R z c',positive=True)
    lower=(R*R-z*z)/(R*R+z*z-2*R*z*c)
    upper=(R*R-z*z)/(R*R+z*z+2*R*z*c)
    target=4*R*z*c*(R*R-z*z)/((R*R+z*z)**2-4*R**2*z*z*c*c)
    assert s.cancel(lower-upper-target)==0
    # Optimization (10.6) for the full range of positive envelope slopes.
    a=s.Symbol('a',positive=True);g=1/(1+a)
    b=4/(4-g);p=4*(2-g)/(4-g)
    assert s.cancel(b*(2-g)-p)==s.cancel(4-2*b-p)==0
    assert s.cancel(2-p-2/(3+4*a))==0
    print('Green density for general Fourier modes, image kernel, and envelope optimization passed')

if __name__=='__main__':
    scalar()
    disk()
    green()

