"""Local center, cubic obstruction, and interval tests. OMP_NUM_THREADS=1."""
from math import sin,cos,sqrt,asin,copysign,atan2
from probes import curves,polar,dot,cross
import sympy as sy

def symbolic():
    z,p,c,a,F,q,h=sy.symbols("z p c a F q h", real=True)
    v=sy.Matrix([a+z*p,z*c])
    # use the branch r(a e_1)=a even if a < 0
    r=a*sy.sqrt(1+2*z*p/a+z*z*(p*p+c*c)/(a*a))
    coeff=lambda j: sy.Matrix([sy.simplify(sy.series(w,z,0,4).removeO().coeff(z,j)) for w in r*v])
    assert coeff(1)==sy.Matrix([2*a*p,a*c])
    assert coeff(3)==sy.Matrix([0,c**3/(2*a)])
    J=sy.Matrix([[0,-1],[1,0]])
    V=sy.Matrix([p,c])
    assert sy.simplify(((F*J*coeff(1)).subs(a,q/(2*F))-(q+h)*J*V)
                         -sy.Matrix([(q/2+h)*c,-h*p]))==sy.zeros(2,1)
    assert sy.simplify(sy.Matrix.hstack(V,F*J*coeff(3)).det()-F*c**4/(2*a))==0
    # disk dispersion check, from the exact trigonometric kick
    k,dl=sy.symbols("k dl")
    tau=F*dl-F*(k*k-F*F)*dl**3/24
    angle=(k*dl-tau)/2
    P=F*(k+F)/2
    err=sy.cos(tau)-sy.sin(tau)*sy.tan(angle/2)-sy.cos(sy.sqrt(P)*dl)
    assert sy.simplify(48*sy.series(err,dl,0,5).removeO().coeff(dl,4)-F*(k-F)*(k+F)*(k+5*F)/4)==0
    print("Exact rotating-frame linearization, cubic Wronskian and disk dispersion passed")

def qval(curve,F,x):
    rho=1/curve.rad(x)-F
    return copysign(abs(rho)**(1/3),rho)

def chain(curve,F,start,t,n):
    x=start; T=1j*polar(x)
    C=curve.point(x)+1j*T*polar(qval(curve,F,x)*t/2)/F
    frames=[]
    for j in range(n+1):
        pred=t/(curve.rad(x)*qval(curve,F,x)**2)
        # locate the other signed-flight incidence by bisection
        def dist(u):
            return abs(curve.point(u)-C)-1/abs(F)
        l=x+.4*pred; r=x+1.65*pred
        s=dist(l)
        assert s*dist(r)<0
        for _ in range(36):
            mid=(l+r)/2
            if dist(mid)*s>0:l=mid
            else:r=mid
        x=(l+r)/2; T=1j*polar(x)
        point=curve.point(x); D=point+1j*T/F
        velocity=-1j*F*(C-point)
        d=atan2(-cross(T,velocity),dot(T,velocity))
        A=C-D; newC=point+1j*T*polar(d)/F
        assert abs(newC-(D-polar(d)*A))<1e-11
        frames.append((x,A,d))
        C=newC
    return frames

def propagate(frames,F,t,b):
    sign=1
    for x,A,d in frames:
        v=A+t*b
        a=2*asin(F*copysign(abs(v),d/F)/2)
        b=(-polar(a)*v+polar(d)*A)/t
        sign=-sign
    return sign*b

def continuum(curve,F,start,end,b):
    def rhs(x,v):
        q=qval(curve,F,x); a=q/(2*F); T=1j*polar(x); A=a*T
        f=lambda p:copysign(abs(p),a)*p
        return curve.rad(x)*q*q*1j*F/2*(f(A+v)-f(A-v))
    dx=(end-start)/480
    for j in range(480):
        x=start+j*dx; k=rhs(x,b)
        m=rhs(x+dx/2,b+dx*k/2); p=rhs(x+dx/2,b+dx*m/2)
        r=rhs(x+dx,b+dx*p)
        b+=dx*(k+2*m+2*p+r)/6
    return b

def test():
    symbolic()
    for curve in curves:
        errs=[]
        for F in (.35,-.35,2.1,-2.1):
            x=.67; T=1j*polar(x)
            amplitude=qval(curve,F,x)/(2*F)
            b=.13*amplitude*T
            err=[]
            for n in (48,96,192):
                t=.38/n
                frames=chain(curve,F,x,t,n)
                direct=propagate(frames[:-1],F,t,b)
                ode=continuum(curve,F,x,frames[-1][0],b)
                err.append(abs(direct-ode)/abs(b))
                for m in (1,3,5):
                    d0=qval(curve,F,x)*t/2
                    v=T*(1+1j*sin(d0)/cos(d0))
                    eps=1e-5*abs(amplitude)
                    change=(propagate(frames[:m],F,t,v*eps)-propagate(frames[:m],F,t,-v*eps))/(2*eps)
                    end,A,d=frames[m]; direction=-polar(end-d)
                    approx=dot(direction,change)/((m+1)*t)
                    exact=-F/qval(curve,F,x)**2
                    assert abs(approx/exact-1)<.11,(curve.name,F,m,approx,exact)
            assert err[-1]<.48*err[0]+3e-6 and err[-1]<.02,(curve.name,F,err)
            errs.append('%.3g'%err[-1])
        print(curve.name,"relative errors at 192 steps",*errs)
if __name__=='__main__':test()
