"""High-precision physical first-hit comparisons near both curvature bounds.

Here the relative change of field is eps, and the incident angle from
grazing is eps^2/2. For the positive grazing end, the weak-field flight
has small turning while the strong-field flight nearly completes a circle.
At the opposite end the physical flight is short in both regimes.
"""
import mpmath as m

def unit(u):
    return m.exp(m.j*u)

def profile(index):
    if index==0:
        return 'disk', lambda u:(unit(u),m.mpf(1)),0,0
    if index==1:
        a=m.mpf('.9');b=m.mpf('1.2')
        def ellipse(u):
            x,y=m.cos(u),m.sin(u)
            h=m.sqrt((a*x)**2+(b*y)**2)
            return (a*a*x+m.j*b*b*y)/h,(a*b)**2/h**3
        return 'ellipse',ellipse,0,m.pi/2
    mult=3 if index==2 else 6
    A=m.mpf('.37')/(1-mult**2)
    def fourier(u):
        h=1+A*m.cos(mult*u);v=-A*mult*m.sin(mult*u)
        return (h+m.j*v)*unit(u),h-A*mult**2*m.cos(mult*u)
    return ('width' if mult==3 else 'Fourier'),fourier,0,m.pi/mult

def hit(geom,u,eps,sign,end):
    P,r=geom(u);kap=1/r
    B=kap*(1+sign*eps);R=1/B
    a=eps*eps/2
    d=a if end==0 else m.pi-a
    pred=2*a/(1-B*r) if end==0 else -2*a/(1+B*r)
    center=P-R*unit(u+d)
    # No inverse map used. Solve the intersection for the forward center.
    def error(t):
        return abs(geom(u+t*pred)[0]-center)**2-R**2
    lo=m.mpf('.5');hi=m.mpf('1.5')
    s=m.sign(error(lo))
    assert s and m.sign(error(hi))==-s
    for i in range(146):
        mid=(lo+hi)/2
        if m.sign(error(mid))==s:lo=mid
        else:hi=mid
    t=(lo+hi)/2
    v=u+t*pred
    pos=geom(v)[0]
    ray=pos-center
    next_d=-m.arg(ray/unit(v))
    tau=m.arg(ray/unit(u+d))
    if tau<0:tau+=2*m.pi
    assert 0<next_d<m.pi and 0<tau<2*m.pi
    major=(end==0 and sign>0)
    assert (tau>m.pi)==major
    assert abs(error(t))<100*(m.mpf('1e-42')*abs(error(m.mpf('.5')))+m.mpf('1e-100'))
    assert abs(t-1)<32*eps
    assert abs(next_d-d)/a<64*eps
    # Symmetry about u gives the incoming flight the same turning
    # at the chosen vertex. Check the leading diagonal asymptotic.
    if end==0:
        H=m.sin(d)*(2*(B*m.cos(d)-kap)+2*B*m.sin(d)*m.cot(tau))
        ratio=H/(sign*kap*eps*a)
        assert abs(ratio-1)<64*eps,(ratio,eps)
    small=min(tau,2*m.pi-tau)
    assert abs(small/(B*r*abs(pred))-1)<64*eps
    return max(abs(t-1),abs(next_d-d)/a)

def tests():
    m.mp.dps=110
    for idx in range(4):
        name,geom,weak,strong=profile(idx)
        errors=[]
        for power in (3,7,11,15):
            eps=m.mpf(10)**(-power)
            cases=[hit(geom,weak if sign<0 else strong,eps,sign,end)
                   for sign in (-1,1) for end in (0,1)]
            errors.append(m.nstr(max(cases),5))
        print('%s, both ends and fields, max relative direction/angle discrepancy at gaps 1e-3, 1e-7, 1e-11, 1e-15: %s'%(name,', '.join(errors)))

if __name__=='__main__':tests()

