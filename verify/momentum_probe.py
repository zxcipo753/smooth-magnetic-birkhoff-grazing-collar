import sympy as s
q,h,u,v,w,b=s.symbols('q h u v w b')
# u'=v, u''=w
x=s.Symbol('x')
g=s.series(s.exp(-2*u*x-v*x**2-w*x**3/3),x,0,4).removeO()
phi=(q+h)*x+u*(q-2*h)*x**2/2 + ((q-2*h)*v+(q+4*h)*u**2)*x**3/6
P=s.Poly(s.expand(g*(1+s.I*phi-phi**2/2-s.I*phi**3/6)),x)
a,c,d=[P.nth(j)/(j+1) for j in (1,2,3)]
def im(z):return s.expand(z).coeff(s.I)
def re(z):return s.expand(z).subs(s.I,0)
chrd=(b*im(a)+b**2*im(c-a*a/2)+b**3*im(d-a*c+a**3/3))
dist=b*(1+b*re(a)+b*b*(re(c)+im(a)**2/2))
ang=s.collect(s.expand(chrd-h*dist/2-(h*b/2)**3/6),b)
print('angle',ang)
a1=s.expand(ang).coeff(b,1);a3=s.expand(ang).coeff(b,3)
D5=s.factor((a1*a3-a1**4/24)/q**2/5)
print('D5',D5,'W',s.expand(-1920*D5))
assert s.simplify(a1-q/2)==0
assert s.simplify(ang-b*q/2-b**3*q*(2*h**2+h*q-2*u**2-2*v)/48)==0
assert s.simplify(1920*D5+q**2+8*(u**2+v)-8*h**2-4*h*q)==0
