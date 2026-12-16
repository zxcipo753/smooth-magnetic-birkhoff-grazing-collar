"""Independent checks of endpoint elimination in Section 13.

The disk is normalized so that its normal angle is exactly x. Work with
the original two circle intersections and ordinary real rotations. Compare
endpoint derivatives to a Schur complement formed from the action.
"""
import mpmath as mp
from random import Random

def rotate(x):
    return mp.exp(mp.j*x)

def dot(a,b):
    return (a.conjugate()*b).real

def geometry(n,ratio):
    t=2*mp.pi/n
    eta=mp.mpf(ratio)
    q=1-eta
    F=eta*q**2
    radius=1/q**2
    tau=2*mp.asin(eta*mp.sin(t/2))
    d=(t-tau)/2
    beta=F/mp.sin(tau)
    unit=beta*mp.sin(d)**2/t
    diag=2*F*(mp.cot(tau)-mp.tan(d/2))*mp.sin(d)**2/t
    assert unit>0
    return t,q,F,radius,tau,d,unit,diag

def direct(n,ratio,k):
    # k edges, k-1 frozen internal sites. Move both true endpoints.
    t,q,F,radius,tau,d,unit,diag=geometry(n,ratio)
    C=radius-rotate(d)/F
    mirrors=[(radius-1/F)*rotate(t*j) for j in range(1,k)]
    def data(u,v,lam):
        # lambda specifies tangential displacement in the original frame.
        x0=radius*rotate(u*t/radius)
        x1=radius*rotate(k*t+v*t/radius)
        y=C.imag+lam*t
        c=x0.real-mp.sqrt(1-F**2*(y-x0.imag)**2)/F+mp.j*y
        a=-F*dot(c-x0,mp.j*x0/radius)
        for D in mirrors:
            # Reconstruct the common impact as a circle intersection.
            w=c-D
            r=abs(w)
            half=mp.sqrt(1/F**2-r*r/4)
            # Of the two roots, choose the one on the specified branch.
            # The unit vector w/r is approx sign(q/F) times the tangent.
            p=(c+D)/2-mp.sign(q)*mp.j*w/r*half
            # Reflect the incident center about the normal p-D.
            normal=F*(p-D)
            c=p+2*dot(c-p,normal)*normal-(c-p)
        b=F*dot(c-x1,mp.j*x1/radius)
        return (-mp.sqrt(1-a*a)/t**2,
                mp.sqrt(1-b*b)/t**2,
                (-1)**(k-1)*F/(2*t)*(abs(c-x1)**2-F**(-2)))
    zero=data(0,0,0)
    assert max(abs(zero[0]+zero[1]),abs(zero[2]))<mp.mpf('1e-48')
    h=mp.mpf('1e-18')
    jac=mp.matrix(3)
    for j in range(3):
        a=[0]*3; a[j]=h
        b=[0]*3; b[j]=-h
        for i,(x,y) in enumerate(zip(data(*a),data(*b))):
            jac[i,j]=(x-y)/(2*h)
    return jac

def schur(k,unit,diag):
    # Schur complement of the circular block by eliminating in order.
    if k==1:
        return mp.matrix([[-unit,unit],[unit,-unit]])
    a=-unit; c=unit; b=diag
    for i in range(1,k):
        assert b>0
        a,c,b=(a-c*c/b,-c*unit/b,
               (diag if i+1<k else -unit)-unit*unit/b)
    return mp.matrix([[a,c],[c,b]])

def tests(ratio):
    errs=[]
    nr=0
    for n in (90,180,360):
        t,q,F,radius,tau,d,c,diag=geometry(n,ratio)
        for k in (1,2,3,4,6):
            mat=direct(n,ratio,k)
            assert mat[2,2]!=0
            response=mat[:2,:2]-mat[:2,2]*mat[2,:2]/mat[2,2]
            exact=schur(k,c,diag)
            assert mp.norm(response-exact)<mp.mpf('1e-26'),(n,ratio,k,response,exact)
            assert exact[0,0]+abs(exact[0,1])<=-c+mp.mpf('1e-48') or k==1
            nr+=1
        # Check the correction at fixed lambda even when endpoints coincide.
        e=[]
        for k in (n//5,n//3,n//2,n-1,n):
            mat=direct(n,ratio,k)
            target=-c-q**3*mp.sin(d)/(2*t)
            assert target<-c
            e.append(float(mp.norm(mat[:2,:2]-mp.eye(2)*target)/c))
        errs.append(max(e))
    assert errs[-1]<.44*errs[0] and errs[-1]<.25,(ratio,errs)
    print('F/kappa %s, %d short responses, worst long error / edge unit '%(ratio,nr)+
          ', '.join('%.4g'%x for x in errs))

def mixed(ratio):
    # Independent cyclic assembly at n=180.  A kept true site must be
    # incident to a circular string.  The other ends may equally be fixed.
    n=180
    t,q,F,R,tau,d,c,diag=geometry(n,ratio)
    rng=Random(60012)
    long={k: direct(n,ratio,k)[:2,:2] for k in (30,60,90,180)}
    smallest=mp.inf; count=0
    for pattern in range(64):
        seq=[]; remaining=n
        if pattern<4:
            k=(30,60,90,180)[pattern]
            seq.append(('long',k))
            remaining-=k
        while remaining:
            kinds=[('true',rng.randint(1,min(20,remaining)))]
            if remaining>=2:
                kinds+=[('short',rng.randint(2,min(6,remaining)))]*2
            if remaining>=30:
                kinds+=[('long',rng.choice([k for k in long if k<=remaining]))]
            seq.append(rng.choice(kinds))
            remaining-=seq[-1][1]
        keep=[(seq[j-1][0]!='true' or seq[j][0]!='true') and
              (pattern<=3 or rng.random()>.30) for j in range(len(seq))]
        rows=[{} for j in seq]
        for j,(kind,k) in enumerate(seq):
            A=long[k] if kind=='long' else (schur(k,c,diag) if kind=='short'
               else mp.matrix([[-c/k,c/k],[c/k,-c/k]]))
            for p in (0,1):
                for b in (0,1):
                    i=(j+p)%len(seq); l=(j+b)%len(seq)
                    if keep[i] and keep[l]:
                        rows[i][l]=rows[i].get(l,0)+A[p,b]
        for i,row in enumerate(rows):
            if keep[i]:
                margin=(-row[i]-sum(abs(row[j]) for j in row if j!=i))/c
                assert margin>mp.mpf('.7'),(seq,i,margin)
                smallest=min(smallest,margin)
                count+=1
    print('64 mixed disk cycles, %d retained rows, minimum diagonal gap / edge unit %.5g'%(count,smallest))

if __name__=='__main__':
    mp.mp.dps=62
    for ratio in ('.35','-.35','2.1','-2.1'):
        tests(ratio)
        mixed(ratio)

