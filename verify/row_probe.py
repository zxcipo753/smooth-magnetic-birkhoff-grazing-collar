"""Local quadrature for a first variation over one normalized cell."""
from probes import *
def normprofile(c,a,F,parts=512,step=.024):
    # Unscaled Lazutkin coordinate x, |k-F|^(2/3) ds=dx
    sg=1 if 1/c.rad(a)>F else -1
    d=step/parts
    def vel(a):
        return abs(1/c.rad(a)-F)**(-2/3)
    vals=[]
    for j in range(parts):
        mid=a+d*.5*vel(a)/c.rad(a)
        vals.append(vel(mid))
        a+=d*vel(mid)/c.rad(mid)
    return sg,vals
def action(F,sg,vals,eps,phi,step):
    n=len(vals); dx=step/n; pos=0j; angle=0.; area2=L=0.
    for j,v in enumerate(vals):
        v*=exp(eps*cos(2*pi*(j+.5)/n+phi))
        da=dx*(F*v+sg/sqrt(v))
        dz=polar(angle+da*.5)*v*dx
        area2+=cross(pos,dz)
        L+=v*dx; angle+=da; pos+=dz
    d=abs(pos)
    return asin(F*d/2)/F+.5*d*sqrt(1-(F*d/2)**2)-L+.5*F*area2
def test_derivative():
    for c in curves:
        for F in (.35,-.35,2.1,-2.1):
            mx=0.;step=.022
            for a in (0.,.84,2.33):
                sg,v=normprofile(c,a,F,step=step)
                for phi in (0.,pi/2):
                    e=.0005
                    res=(action(F,sg,v,e,phi,step)-action(F,sg,v,-e,phi,step))/(2*e*step**3)
                    mx=max(mx,abs(res+3*cos(phi)/(8*pi**2)))
            print(c.name,F,'max Fourier discrepancy',round(mx,7))
            assert mx<.003
if __name__=='__main__':test_derivative()
