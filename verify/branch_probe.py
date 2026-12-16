"""Independent analytic checks for the normalized actions and their two continuations.

The scalar bypasses start on the real interval, without using an assumed
critical radius. These experiments supplement the analytic proof.
"""
from mpmath import exp, sin, cos, log, sinh, cosh, tanh, sqrt, pi
import mpmath as mp
import sympy as sp

def symbolic():
    a,b,v,T,z,J=sp.symbols('a b v T z J',positive=True)
    # Constant density. The normalized terminal angle, with A tending to zero.
    x=b*J/2
    # Differentiate on a patch 0 < b J < pi.
    angle=(a+b)*J/2-sp.asin(b/(a+b)*sp.sin((a+b)*J/2))
    da=sp.diff(angle,a).subs(a,0)
    da=sp.trigsimp(da).subs(sp.Abs(sp.cos(x)),sp.cos(x))
    da=sp.simplify(da.subs(sp.sqrt(1-sp.sin(x)**2),sp.cos(x)))
    assert sp.trigsimp(da-sp.tan(x)/b)==0,da
    # Exponential-density variance, including its normalization.
    d=(sp.exp(a*z)-1)/a
    moments=[sp.integrate(sp.exp(-2*a*z)*d**j,(z,0,J)) for j in range(3)]
    var=(moments[2]-moments[1]**2/moments[0])/2
    osc=J/(2*a*a)-sp.tanh(a*J/2)/a**3
    assert sp.simplify((var-osc).rewrite(sp.exp))==0
    assert sp.simplify(osc.subs(a,sp.I*b)-(sp.tan(x)/b**3-J/(2*b*b)))==0
    p=J/a**2-2*sp.sin(a*J/2)/a**3
    for f,m,t in ((p,480,sp.sin(z)),(osc,60,sp.tanh(z)/sp.cosh(z)**2)):
        E=sp.expand(J*sp.diff(f,J)-f)
        assert sp.simplify(sp.diff(f,J,2).subs(J,2*z/a)-t/(2*a))==0
        assert sp.simplify(sp.series(E,a,0,4).removeO()-(J**3/12-a**2*J**5/m))==0
    R=12*(sp.sinh(z)*sp.cosh(z)-z)-a**3*sp.cosh(z)**2
    from_energy=12*(sp.sinh(z)*sp.cosh(z)-z)/sp.cosh(z)**2
    assert sp.simplify(sp.diff(R,z).subs(a**3,from_energy)-24*z*sp.tanh(z))==0
    # Fourier row at the frozen coefficient, plus its zero mean.
    k=-sp.Rational(1,8)+sp.Rational(3,4)*v*(1-v)
    assert sp.integrate(k,(v,0,1))==0
    for sign in (-1,1):
        d=sp.integrate(k*sp.exp(2*sign*sp.I*sp.pi*v),(v,0,1))
        assert sp.simplify(d+3/(8*sp.pi**2))==0
    print('symbolic: terminal derivative, exponential variance, both twists, energies, exceptional set, Fourier multiplier passed')

def actual_division():
    # Use complex nonconstant analytic densities. Numerical integrals use
    # quadrature, independent of the endpoint differentiation argument.
    mp.mp.dps=56
    nodes,weights=mp.gauss_quadrature(40,'legendre')
    rule=[((nodes[i]+1)/2,weights[i]/2) for i in range(len(nodes))]
    def quad(f,x):
        return x*mp.fsum(w*f(t*x) for t,w in rule)
    def raw(A,B,J,r):
        # w=e^(r z) gives *exact* primitive of A w + B w^-2.
        def phi(z):
            if r==0:return (A+B)*z
            return (A*mp.expm1(r*z)-B*mp.expm1(-2*r*z)/2)/r
        f=lambda z: mp.exp(-2*r*z)
        a=quad(f,J)
        u=quad(lambda z:f(z)*mp.exp(1j*phi(z)),J)
        v=quad(lambda z:f(z)*mp.exp(-1j*phi(z)),J)
        # Signed root near J and antisymmetric ordered area.
        d=J*mp.sqrt(u*v/J**2)
        K=quad(lambda y:f(y)*quad(lambda z:f(z)*mp.sin(phi(y)-phi(z)),y),J)
        return a-(mp.asin(B*d/2)/B if B else d/2)-d/2*mp.sqrt(1-(B*d/2)**2)-B*K/2
    J=mp.mpc('1.08','-0.08')
    step=mp.mpf('1e-11')
    for r,B in [(mp.mpc('.44','.37'),mp.mpc('-.81','.25')),(mp.mpc('-.63','.27'),mp.mpc('.73','-.06')),(0,mp.mpc('.81','.39')),(mp.mpc('.44','.37'),0)]:
        base=raw(0,B,J,r)
        plus=raw(step,B,J,r)
        minus=raw(-step,B,J,r)
        assert abs(base)<mp.mpf('1e-47'),base
        assert abs((plus-minus)/(2*step))<mp.mpf('1e-21')
        div=(plus+minus-2*base)/(2*step**2)
        if r==0: assert abs(div-mp.tan(B*J/2)/B**3+J/(2*B**2))<mp.mpf('1e-21')
        if B==0: assert abs(div-J/(2*r**2)+mp.tanh(r*J/2)/r**3)<mp.mpf('1e-21')
    print('quadrature: analytic A^2 division and both oscillator limits checked through 21 decimals')

def bypass(kind,h,steps=512):
    # Write w/R = 1 - rho exp(i theta), starting on the real interval.
    # Compute rho by integration from the critical point. Integrate the
    # independent unknowns v, lambda by their first-order equations.
    mp.mp.dps=45
    if kind=='E':
        vc=mp.pi
        def P(v):return v*(3*(mp.sin(v)-v*mp.cos(v))/v**3)**(mp.mpf(2)/3)/mp.sin(v)
    else:
        vc=mp.mpf(1)
        def P(v):
            if v==1:return mp.mpf('1.5')**(mp.mpf(2)/3)
            return (mp.mpf('1.5')*(v-(1-v*v)*mp.atanh(v))/v**3)**(mp.mpf(2)/3)
    start=vc-h
    rho=-mp.expm1(-mp.quad(lambda v:1/(v*P(v)),[start,vc]))
    def values(v,t):
        if kind=='E':
            z=v
            g=3*(sin(v)-v*cos(v))/v**3
            P=v*g**(mp.mpf(2)/3)/sin(v)
        else:
            # Analytic continuation around v=1. This chart avoids the
            # principal-log discontinuity throughout the lifted loop.
            logm=log((1-v)*exp(-1j*t))+1j*t
            z=(log(1+v)-logm)/2
            g=1.5*(v-(1-v*v)*z)/v**3
            P=g**(mp.mpf(2)/3)
        lam=2*v*g**(mp.mpf(1)/3)
        return z,lam,P
    def f(t,v):
        z,lam,P=values(v,t)
        r=rho*exp(1j*t)
        a=-1j*r/(1-r)
        return a*v*P,2*a*z
    v=start
    initial=values(v,0)[1]
    lam=initial
    dt=2*pi/steps; min_kernel=1e9; err=0
    for j in range(steps):
        t=dt*j
        a,a1=f(t,v)
        b,b1=f(t+dt/2,v+dt*a/2)
        c,c1=f(t+dt/2,v+dt*b/2)
        d,d1=f(t+dt,v+dt*c)
        v+=dt*(a+2*b+2*c+d)/6
        lam+=dt*(a1+2*b1+2*c1+d1)/6
        z,check,P=values(v,t+dt)
        err=max(err,abs(lam-check))
        if kind=='E': ker=[sin(z),z,lam]
        else: ker=[sinh(z),cosh(z),z,lam,tanh(z)/cosh(z)**2]
        min_kernel=min(min_kernel,min(map(abs,ker)))
    assert err<2e-10,(err,h)
    gap=abs(lam-initial)
    expect=4*sqrt(2)*(24*pi)**(mp.mpf(1)/3)/3*rho**1.5 if kind=='E' else 2*pi*rho
    assert gap>1e-12 and min_kernel>1e-7
    return rho,gap/expect,err

def monodromy():
    for kind in ('E','O'):
        rows=[bypass(kind,h) for h in (.03,.01,.003,.001,.0003)]
        print(kind,'(relative bypass radius, jump / leading term):',[(mp.nstr(a,4),mp.nstr(b,11)) for a,b,_ in rows])
        assert abs(rows[-1][1]-1)<.01 and abs(rows[-1][1]-1)<abs(rows[0][1]-1)
    print('tracking both differential equations on the continued sheet passed')

if __name__=='__main__':
    symbolic()
    actual_division()
    monodromy()
