"""Small direct falsification tests. Use OMP_NUM_THREADS=1 python3 probes.py."""
from math import sin,cos,pi,sqrt,atan2,asin,acos,exp
from cmath import exp as cexp
from dataclasses import dataclass
def J(z):return 1j*z
def dot(z,w):return (z.conjugate()*w).real
def cross(z,w):return (z.conjugate()*w).imag
def polar(a):return cexp(1j*a)
@dataclass
class Curve:
    name:str
    h:object
    low:float # radius of curvature, conservative
    high:float
    def point(self,a):
        h,d,r=self.h(a)
        return (h+1j*d)*polar(a)
    def rad(self,a):return self.h(a)[2]

def ellipse(a,b):
    def data(u):
        h=abs(a*cos(u)+1j*b*sin(u))
        return h,(b*b-a*a)*cos(u)*sin(u)/h,(a*b)**2/h**3
    return Curve('ellipse',data,b*b/a,a*a/b)
def fourier(name,terms):
    def data(u):
        h,d,r=1.,0.,1.
        for n,c,p in terms:
            h+=c*cos(n*u+p); d-=c*n*sin(n*u+p);r+=c*(1-n*n)*cos(n*u+p)
        return h,d,r
    m=sum(abs(c)*(n*n-1) for n,c,_ in terms)
    return Curve(name,data,1-m,1+m)
curves=(fourier('circle',[]),ellipse(1.18,.89),
        fourier('constant_width',[(3,.036,.1),(5,.002,.8)]),
        fourier('mixed',[(2,.047,1),(3,.017,-.5),(6,-.002,.6)]))
def bisect_zero(f,x,y):
    s=f(x)
    assert s*f(y)<=0
    for _ in range(48):
        z=(x+y)/2
        if s*f(z)>0:x=z
        else:y=z
    return (x+y)/2
def step(c,a,delta,B):
    # Return second intersection in the two-intersection regimes.
    R=1/B; p=c.point(a); C=p-R*polar(a+delta)
    # for either radius extreme the squared distance increases
    # at a. unique second root in a + (0,2pi).
    d=lambda t:abs(c.point(a+t)-C)-R
    t=bisect_zero(d,1e-7,2*pi-1e-7)
    b=a+t; w=c.point(b)-C; v=w*1j/R
    theta=atan2(-cross(1j*polar(b),v),dot(1j*polar(b),v))
    arc=(atan2(w.imag,w.real)-a-delta)%(2*pi)
    return t,theta,arc
def signed_action(c,x,y,B):
    # Angle coordinates. No gauge subtraction.
    a,b=c.point(x),c.point(y); d=abs(b-a)*(1 if y>x else -1)
    return asin(B*d/2)/B+d*sqrt(1-(B*d/2)**2)/2-B*cross(a,b)/2
def test():
    for c in curves:
        for B in (.35,2.1):
            assert B<1/c.high or B>1/c.low
            for a in (.18,1.67,2.99,4.81):
                for delta in (.001,pi-.001):
                    t,theta,arc=step(c,a,delta,B)
                    pos=delta<pi/2
                    if t>pi:t-=2*pi
                    k=1/c.rad(a)
                    local=2*(delta if pos else delta-pi)/(1-(B if pos else -B)/k)
                    assert abs(t/local-1)<.014,(c,a,t,theta,local)
                    assert (arc>pi)==(B>k and pos)
                    assert abs(theta-delta)<1e-5
                    # the signed local generating function is stationary
                    # also on the major-arc and reverse branches.
                    F=B if pos else -B
                    u=a+t
                    t2,delta2,arc2=step(c,u,theta,B)
                    if t2>pi:t2-=2*pi
                    f=lambda z:signed_action(c,a,z,F)+signed_action(c,z,u+t2,F)
                    h=1.e-6
                    assert abs(f(u+h)-f(u-h))/(2*h)<3.e-8
                if B<1/c.high and c.name in ('constant_width','circle'):
                    t,theta,arc=step(c,a,acos(B),B)
                    assert abs(t-pi)<1.e-10 and abs(theta-acos(B))<1.e-10
            print(c.name,B,'signed action and grazing directions passed')
if __name__=='__main__':test()
