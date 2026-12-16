"""Positive-end tests at equality, including nontrivial contact arcs.

The curvature radius r is pi-periodic, making the integrated ovals closed.
One oval at each sign has r=1 on a whole interval and is C-infinity there.
"""
from math import pi,cos,sin,exp,atan2,tan
from probes import dot,polar,fourier,bisect_zero,step

def gauss(n):
    # Gauss-Legendre rule on [0,1] computed by Newton at asymptotic guesses
    for i in range(1,n+1):
        t=cos(pi*(i-.25)/(n+.5))
        for _ in range(10):
            p,q=1,t
            for j in range(2,n+1):
                p,q=q,((2*j-1)*t*q-(j-1)*p)/j
            d=n*(t*q-p)/(t*t-1.)
            tnew=t-q/d
            if abs(tnew-t)<3e-16:break
            t=tnew
        yield (1+t)/2,1/((1-t*t)*d*d)

def offset_test(sgn,cut,n):
    rule=list(gauss(n))
    def excess(v):
        if cut==0:return .31*sin(v)**2
        d=sin(v)**2-sin(cut)**2
        return 0 if d<=0 else .31*exp(-.21/d)
    def offset(u):
        t=abs(u); b=min(pi-cut,t)
        if b<=cut:return 0j
        terms=[(cut+a*(b-cut),w) for a,w in rule]
        u1=sgn*(b-cut)*sum(w*excess(v)*1j*polar(v) for v,w in terms)
        return u1 if u>=0 else u1.conjugate()
    def P(u):
        return offset(u)+polar(u)
    normals=[(P(u),polar(u)) for u in [pi*j/90 for j in range(-90,91)]]
    samples=[]
    for d in (.01,.0001,.000001,.00000001):
        C=1-polar(d)
        def f(t):
            u=-sgn*t
            b=offset(u)-C
            return 2*dot(polar(u),b)+abs(b)**2
        t=bisect_zero(f,1.e-6,pi-1.e-6)
        u=-sgn*t
        z=(P(u)-C)*polar(-d)
        tau=atan2(z.imag,z.real)%(2*pi)
        small=min(tau,2*pi-tau)
        H=sin(d)*(2*(cos(d)-1)+2*sin(d)/tan(tau))
        assert sgn*H<0 and 0<small<pi/2 and (tau>pi)==(sgn>0),(sgn,cut,d,t,tau,H)
        assert t>cut and abs(abs(P(u)-C)-1)<2e-13
        for j in range(1,12):
            X=C+polar(d+tau*j/12)
            assert max(dot(X-Y,v) for Y,v in normals)<1e-10
        samples.append((t,small))
    assert all(cut<samples[i+1][0]<samples[i][0] for i in range(3))
    assert abs(samples[-1][1]-cut)<.047
    return samples

def crossing():
    # r=1+0.27 cos(2u). At u=0 the inward tangent circle starts inside,
    # then leaves through a genuinely transverse crossing.
    curve=fourier('crossing',[(2,-.09,0)])
    P=curve.point; C=P(0)-1
    f=lambda u:abs(P(u)-C)-1
    u=bisect_zero(f,.0001,pi)
    z=P(u)-C
    angle=u-atan2(z.imag,z.real)
    assert .15<angle<pi-.15
    # Locate the next crossing independently instead of relying on a
    # two-intersection assumption in this sign-changing regime.
    for d in (1e-3,1e-5,1e-7):
        A=P(0)-polar(d)
        g=lambda v:abs(P(v)-A)-1
        v=bisect_zero(g,u-.1,u+.1)
        Z=P(v)-A
        next_angle=v-atan2(Z.imag,Z.real)
        assert abs(next_angle-angle)<8*d and next_angle>.15
        assert min(g(v*i/250) for i in range(1,250))>0
    print('sign-changing r-1: limiting hit angle %.8f radians'%angle)

def disk():
    circle=fourier('disk',[])
    for d in (.001,.24,.7,1.21,2.91,pi-.001):
        _,next_angle,arc=step(circle,.86,d,1)
        assert abs(next_angle-d)<2e-11 and 0<arc<2*pi
    print('critical disk: horizontal leaves checked away from the degenerate tangent')

if __name__=='__main__':
    disk()
    crossing()
    for sgn in (-1,1):
        for cut in (0,.48):
            a=offset_test(sgn,cut,64)
            b=offset_test(sgn,cut,112)
            err=max(abs(u[0]-v[0]) for u,v in zip(a,b))
            assert err<1e-6,(err,a,b)
            print('r-1 sign %+d, contact halfwidth %.2f: short angles %s; quadrature check %.2g'%(sgn,cut,', '.join('%.6f'%j[1] for j in b),err))
