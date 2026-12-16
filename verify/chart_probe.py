"""Independent exact checks of the joint chart equations in Section 3.

The two adjacent action germs have unrelated symbolic two-jets.  Cancellations
at a solution use only the residual and its phase derivative.  All finite
shift and compatibility calculations use exact arithmetic.
"""
import sympy as s

def variational():
    t,r=s.symbols('t r',nonzero=True)
    um,u,up,du,wm,w,wp,dw=s.symbols('m u p du wm w wp dw',nonzero=True)
    am,ap,bm,bp,cm,cp=s.symbols('am ap bm bp cm cp')
    xm,x,xp=s.symbols('xm x xp')
    # Independent Taylor polynomials at (left,middle) and (middle,right).
    left=am*x+bm*x*x/2+cm*xm*x
    right=ap*x+bp*x*x/2+cp*x*xp
    force=s.diff(left+right,x)
    def residual(phase,velocity,step):
        return velocity*force.subs(dict(zip((xm,x,xp),phase)))/step**3
    def linear(phase,velocity,step):
        return s.diff(residual(tuple(r*v for v in phase),u+r*velocity,t+r*step),r).subs(r,0)
    value=residual((0,0,0),u,t)
    tangent=linear((um,u,up),du,0)
    raw=linear((um*wm,u*w,up*wp),du*w+u*dw,0)
    aleft=um*u*cm/t
    aright=u*up*cp/t
    predicted=(aright*(wp-w)-aleft*(w-wm))/t**2 + tangent*w+value*dw
    assert s.cancel(raw-predicted)==0
    # t-variation adds the two opposite shift velocities and the normalization.
    rawt=linear((um*(wm-1),u*w,up*(wp+1)),du*w+u*dw,1)
    assert s.cancel(rawt-predicted-(aright-aleft)/t**2+3*value/t)==0
    # At an exact solution, impose E=0 and E_y=0 by eliminating action jets.
    exact={ap:-am,bp:-bm-(cm*um+cp*up)/u}
    total=((aright*((wp-w)/t+1/t)-aleft*((w-wm)/t+1/t))/t)
    assert s.cancel((rawt-total).subs(exact))==0
    # For fixed preconditioner U'_j in the Dirichlet mesh variation.
    fixed=linear((um*wm,u*w,up*wp),0,0)
    diag=(tangent-du*value/u)*w
    assert s.cancel(fixed-diag-(aright*(wp-w)-aleft*(w-wm))/t**2)==0
    print('independent two-jet action variation, parameter shifts, exact first jet and fixed Dirichlet diagonal passed')

def at_zero():
    t,u,v,r,w,c,d=s.symbols('t u v r w c d')
    # Opposite displacements from a vertex. General fourth-order residual term.
    b=lambda t:u*t+v*t**2/2+r*t**3/6+w*t**4/24
    D1=lambda b:b*b/8+c*b**4+d*b**5
    E=s.cancel(u*(D1(b(t))-D1(b(-t)))/t**3)
    assert s.simplify(E.subs(t,0)-u*u*v/4)==0
    assert s.expand(E-E.subs(t,-t))==0
    tmid=b(t/2)-b(-t/2)
    D12=s.diff(D1(w),w).subs(w,tmid)
    U1=s.diff(b(t),t)
    flux=s.cancel(D12*U1.subs(t,t/2)*U1.subs(t,-t/2)/t)
    assert s.simplify(flux.subs(t,0)-u**3/4)==0
    print('removable action and flux values at zero, including signed t, passed')

def cyclic():
    for n in (3,4,5,7,8,11,16,23,32):
        # (T-1)R = 1-Pi on a cycle with T the forward phase shift.
        from fractions import Fraction as Q
        z=[Q((j+4)**3-17*j,(j%5)+1) for j in range(n)]
        mean=sum(z)/n
        R=[sum(j*z[(i+j)%n] for j in range(n))/n for i in range(n)]
        assert all(R[(i+1)%n]-R[i]==z[i]-mean for i in range(n))
        # Solve the full rational first-jet equation by weighted increments.
        # In this normalization the step is 2/n.  It cancels in the solution.
        a=[Q(23+(i*i%7),100) for i in range(n)]
        constant=n/sum(1/u for u in a)
        increments=[constant/u-1 for u in a]
        assert sum(increments)==0
        Z=[sum(increments[:i]) for i in range(n)]
        flux=[a[i]*(Z[(i+1)%n]-Z[i]+1) for i in range(n)]
        assert len(set(flux))==1
    # A retained Fourier multiplier has simple zeros away from zero.
    t=s.symbols('t')
    for p in (-9,-4,1,2,7):
        D=2*s.I*s.sin(p*t/2)/t
        assert s.limit(D,t,0)==s.I*p
        roots=[2*s.pi*j/p for j in (-2,-1,1,2)]
        for j,x in zip((-2,-1,1,2),roots):
            slope=s.diff(D,t).subs(t,x)
            assert D.subs(t,x)==0
            assert s.simplify(slope-s.I*p*s.Integer(-1)**j/x)==0
            sinc=s.sin(p*(t-x)/2)/(p*(t-x)/2)
            assert s.limit(sinc,t,x)==1
            assert all(sinc.subs(t,y)==0 for y in roots if x!=y)
    print('cyclic inverse and first-jet compatibility for 9 cycles, signed Fourier divisors and root interpolation passed')

if __name__=='__main__':
    variational()
    at_zero()
    cyclic()
