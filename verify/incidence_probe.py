"""Symbolic checks for actual center derivatives, symmetry and ramification.

The final part verifies the three- and four-fold discriminant computations
of Peng--Wu Section 7.2 used in their assertion (I). It does not check their
geometric existence lemma or their general Galois argument.
"""
import sympy as s

def centers():
    k,C,S,F=s.symbols('k C S F', nonzero=True)
    # Work in the frame T=(1,0), N=(0,1) with T_l=kN, N_l=-kT.
    def reduce(g):
        return s.factor(s.rem(s.together(g).as_numer_denom()[0],S*S+C*C-1,S))
    def jac(sign):
        return s.Matrix([[1-k*C/F, sign*C/F],[sign*k*S/F,-S/F]])
    assert [reduce(jac(sig).det()+S/F) for sig in (-1,1)]==[0,0]
    # Opposite point of intersection has position X+2N cos(d)/F.
    original=s.Matrix([[1,0],[0,0]])
    other=jac(1)+jac(-1)-original
    assert s.simplify(other.det()+2*(1-2*k*C/F)*S/F)==0
    assert s.simplify((jac(-1)*jac(1).inv()).det())==1
    # The two normal projections of neighboring centers give their Wronskian.
    w,x,v,y,b,a=s.symbols('w x v y b a')
    projection=s.Matrix([[-w,-v],[x,y]])
    assert s.expand(-b*projection.det()-b*(w*y-v*x))==0
    print('both center Jacobians, opposite impact rank and area sign passed')

def symmetries():
    q,D,F,Q=s.symbols('q D F Q',nonzero=True)
    # GCD over rational functions in a generic q,F, so no numerical points.
    base=s.QQ.frac_field(q,F)
    D=q+F/q**2
    A=s.Poly(Q**4-q**4,Q,domain=base)
    B=s.Poly(Q**3-D*Q**2+F,Q,domain=base)
    assert s.expand(A.gcd(B).monic().as_expr()-Q+q)==0
    # Eliminate the reflected q-value from the derivative relation.
    t=s.symbols('t')
    res=s.resultant(Q**3+q**3+2*F,t*q**2+Q**2,Q)
    assert s.simplify(res-(q**6*t**3+(q**3+2*F)**2))==0
    # The remaining rational ramification case n=1.
    z=s.symbols('z')
    G=lambda u:u+1
    ratio=lambda w:(w+2)/w
    assert s.cancel(G(ratio(z+1))*G(1/ratio(z))-4)==0
    assert s.together(2/(ratio(z+1)-1)-2/(ratio(z)-1)-1)==0
    print('generic shape GCD, reversal polynomial, and residual rational branch passed')

def discriminants():
    x,t,p,q,a=s.symbols('x t p q a')
    for k in (3,4):
        original=x**k+a*x-t**k-a*t
        reflected=x**k+(-a-2*k*t**(k-1))*x+t*(a+(2*k-1)*t**(k-1))
        assert s.expand(original.subs(x,t))==s.expand(reflected.subs(x,t))==0
        # Compute the discriminant from the defining polynomial itself.
        disc=s.discriminant(reflected,x)
        factor=(4*a+21*t**2) if k==3 else -(27*a**2+392*a*t**3+1424*t**6)
        assert s.expand(disc-(a+k*t**(k-1))**2*factor)==0
        aa=-sum(p**i*q**(k-1-i) for i in range(k))
        pair=original.subs({a:aa,t:p})
        residual=s.cancel(pair/((x-p)*(x-q)))
        total=s.factor(s.discriminant(residual,x)*factor.subs({t:p,a:aa})*factor.subs({t:q,a:aa}))
        H=s.Poly(total.subs(q,1),p,domain=s.QQ)
        assert H.degree()==(4 if k==3 else 14)
        assert H.gcd(H.diff()).degree()==0
        print('contact order %d: residual discriminant product has square-free degree %d over Q'%(k,H.degree()))

if __name__=='__main__':
    centers()
    symmetries()
    discriminants()

