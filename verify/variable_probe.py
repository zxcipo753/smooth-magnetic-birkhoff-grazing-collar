"""Mixed endpoint derivatives on nonuniform periodic polygons.

Shoot a real stationary half-period between two symmetry axes, then reflect
the half-orbit in reverse order. No integrability of these ovals is assumed.
Differentiate *circle incidences* on the internal circular mirrors, then
compare with the action Hessian and the fixed-parameter correction.
"""
from math import sin,cos,tan,asin,atan2,pi,sqrt,copysign
from probes import ellipse,fourier,polar,dot,cross

profiles=(ellipse(1.08,.96),fourier('width',[(3,.03,0)]),
          fourier('Fourier',[(2,.036,0),(3,-.012,0),(6,.002,0)]))

def q(c,u,F):
    k=1/c.rad(u)-F
    return copysign(abs(k)**(1./3),k)

def shoot(c,F,n):
    assert n%2==0 and (F<1/c.high or F>1/c.low)
    e=2*pi/512
    t=e*sum(c.rad(e*j)*q(c,e*j,F)**2 for j in range(512))/n
    def half(p):
        u=0.;d=p*t*q(c,u,F)/2; nodes=[u]
        for j in range(n//2):
            x=c.point(u); a=polar(u+d)
            # Solve |P(v)-X+a/F|^2=1/F^2. Work with chord differences.
            v=u+2*d/(1-F*c.rad(u))
            for _ in range(16):
                chord=c.point(v)-x
                velocity=1j*polar(v)*c.rad(v)
                error=F*dot(chord,chord)/2+dot(chord,a)
                inc=error/dot(velocity,a+F*chord)
                v-=inc
                if abs(inc)<2e-13:break
            assert .001<v-u<.5,(c.name,F,n,p,u,v-u)
            z=(a+F*(c.point(v)-x))/polar(v)
            assert abs(abs(z)-1)<5.e-13,(c.name,F,n,z)
            d=-atan2(z.imag,z.real)
            nodes.append(v);u=v
        return nodes
    lo,hi=.92,1.08
    assert half(lo)[-1]<pi<half(hi)[-1]
    for _ in range(36):
        mid=(lo+hi)/2
        if half(mid)[-1]<pi:lo=mid
        else:hi=mid
    path=min((half(a) for a in (lo,mid,hi)),key=lambda p:abs(p[-1]-pi))
    assert abs(path[-1]-pi)<1e-9,(c.name,F,n,path[-1])
    path[-1]=pi
    return t,path+[2*pi-a for a in reversed(path[1:-1])]

class Polygon:
    def __init__(self,c,F,n):
        self.F=F; self.n=n
        t,Y=shoot(c,F,n); self.t=t
        X=[c.point(u) for u in Y]
        T=[1j*polar(u) for u in Y]
        k=[1/c.rad(u) for u in Y]
        d=[]; arrivals=[]; tau=[]; C=[]
        for i in range(n):
            j=(i+1)%n
            h=X[j]-X[i]
            turn=2*asin(F*abs(h)/2)
            dep=atan2(cross(T[i],h),dot(T[i],h))-turn/2
            arr=atan2(cross(h,T[j]),dot(h,T[j]))-turn/2
            tau.append(turn);d.append(dep);arrivals.append(arr)
            C.append(X[i]+1j*T[i]*polar(dep)/F)
        self.res=max(abs(arrivals[i-1]-d[i]) for i in range(n))
        assert self.res<3e-9,(c.name,F,n,self.res)
        self.X=X*3;self.T=T*3;self.k=k*3;self.d=d*3;self.C=C*3;self.tau=tau*3

    def schur(self,i,L,circular):
        # Ordered 2 by 2 endpoint response after eliminating internal sites.
        F=self.F;t=self.t
        def edge(j):
            turn=self.tau[j]
            def end(l):
                a=self.d[l]
                k=self.k[l] if l in (i,i+L) or not circular else F
                return sin(a)*(F*cos(a)-k+F*sin(a)/tan(turn))/t
            b=sin(self.d[j])*sin(self.d[j+1])*F/sin(turn)/t
            return end(j),b,end(j+1)
        a,b,d=edge(i)
        for j in range(i+1,i+L):
            u,v,w=edge(j)
            pivot=d+u
            assert (pivot>0)==circular,(i,L,j,circular,pivot)
            a,b,d=a-b*b/pivot,-b*v/pivot,w-v*v/pivot
        return [[a,b],[b,d]]

    def response(self,i,L,close):
        j=i+L; F=self.F; t=self.t
        T=self.T;X=self.X;k=self.k;C=self.C;d=self.d
        left=C[i]-X[i];right=C[j-1]-X[j]
        def propagate(dc):
            for l in range(i+1,j):
                rad=C[l-1]-X[l]
                dl=dot(rad,dc)/dot(rad,T[l])
                dT=1j*F*T[l]*dl
                dc-=2*((dot(dc,T[l])-dl+dot(rad,dT))*T[l]+dot(rad,T[l])*dT)
            return dc
        p=-1j*tan(d[i])*T[i]
        a=T[i]-p
        pp=propagate(p); aa=propagate(a)
        assert abs(dot(left,a))<1e-11
        result=[[],[]]
        for u,v in ((1,0),(0,1)):
            l=dot(right,v*T[j]-u*pp)/dot(right,aa) if close else 0
            dl=u*p+l*a;dr=u*pp+l*aa
            s0=-F*(dot(dl,T[i])-u+dot(left,1j*T[i])*u*k[i])
            s1=F*(dot(dr,T[j])-v+dot(right,1j*T[j])*v*k[j])
            result[0].append(tan(d[i])*s0/t)
            result[1].append(-tan(d[j])*s1/t)
        return result

    def unit(self,i):
        return abs(self.k[i]-self.F)**(4./3)/4

    def checks(self):
        n=self.n
        short=0.;long=0.
        for i in (0,n//7,n//3,2*n//3):
            for h in (2,3,4):
                a=self.response(i,h,True)
                b=self.schur(i,h,True)
                short=max(short,max(abs(a[l][m]-b[l][m])/self.unit(i+l*h)
                       for l in (0,1) for m in (0,1)))
            for h in (n//4,n//2,n-1,n):
                y=self.response(i,h,False)
                for l in (0,1):
                    j=i+l*h
                    r=self.tau[j-l]
                    a=self.d[j]
                    k=self.k[j];F=self.F
                    truth=sin(a)*(F*cos(a)-k+F*sin(a)/tan(r))/self.t
                    prediction=truth-(k-F)*sin(a)/(2*self.t)
                    long=max(long,(abs(y[l][l]-prediction)+abs(y[l][1-l]))/self.unit(j))
        assert short<2.e-6,(self.n,self.F,short)
        # Assemble cyclic mixed partitions and check a scaled row gap.
        # This is a numerical test. The general proof uses the quadratic form.
        gap=1e9
        for first in (0,n//8,n//3):
            for parts in (
                [('long',n)],
                [('long',n//2),('true',n//4),('short',2),('true',n-n//2-n//4-2)],
                [('short',3),('true',n-3)],
                [('short',2),('true',2)]*(n//4),
                [('long',n//4)]*4):
                ids=[];rows=[{} for _ in parts]
                start=first
                for j,(kind,h) in enumerate(parts):
                    ids.append(start)
                    A=(self.response(start,h,kind=='short') if kind!='true'
                       else self.schur(start,h,False))
                    for l in (0,1):
                        for m in (0,1):
                            u=(j+l)%len(rows);v=(j+m)%len(rows)
                            rows[u][v]=rows[u].get(v,0)+A[l][m]
                    start+=h
                assert start==first+n
                weights=[abs(self.k[i]-self.F)**(-2./3) for i in ids]
                for j,row in enumerate(rows):
                    off=sum(abs(row[l])*weights[l]/weights[j] for l in row if l!=j)
                    gap=min(gap,(-row[j]-off)/self.unit(ids[j]))
        return self.res,short,long,gap

if __name__=='__main__':
    for c in profiles:
        for F in (.31,-.31,2.3,-2.3):
            checks=[Polygon(c,F,n).checks() for n in (96,192,384)]
            print('%s F=%+.2f stationarity %.3g short %.3g long %s min gap %.4g' %
                (c.name,F,max(row[0] for row in checks),max(row[1] for row in checks),
                 ','.join('%.4g'%row[2] for row in checks),min(row[3] for row in checks)))
            assert checks[-1][2]<.56*checks[0][2] and checks[-1][2]<.35
            assert min(row[3] for row in checks)>.4

