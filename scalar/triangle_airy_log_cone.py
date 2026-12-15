"""Exact rational arithmetic for the fixed-aperture logarithmic cone note.
Python 3 + SymPy. No discretization of shape space.
"""
import sympy as s
from math import comb
from fractions import Fraction as F
R=s.Rational
x,u,v=s.symbols("x u v")
def series(j=0,k=8):
 z=t=x**j
 for i in range(1,k+1):
  t*= -x**3/((3*i+j)*(3*i+j-1))
  z+=t
 return z
U=[s.Poly(series(0)+a*series(1),x) for a in [R('.728'),R('.730')]]
V=[z.diff() for z in U]
D=v*v+x*u*u
def dx(p):return s.expand(s.diff(p,x)+v*s.diff(p,u)-x*u*s.diff(p,v))
q=-u*v
for i in range(1,3):q=s.expand(D*dx(q)-i*u*u*q)
def poly(k,b):
 c=[s.Poly(0,x)]*7
 for (i,j),p in s.Poly(b*(q+k*D**3),u,v).terms():
  for a in range(i+1):
   for d in range(j+1):
    c[a+d]+=s.Poly(p,x)*U[0]**(i-a)*U[1]**a*V[0]**(j-d)*V[1]**d*comb(i,a)*comb(j,d)
 return c
def test(k,b,l,h):
 pols=poly(R(k),b);M=max(p.degree() for p in pols)
 def check(p,l,h):
  xx=s.Poly(R(l)+(R(h)-R(l))*x,x)
  c=p.compose(xx).all_coeffs()[::-1]
  q=s.ilcm(*[j.q*comb(M,i) for i,j in enumerate(c)])
  a=[int(q*j/comb(M,i)) for i,j in enumerate(c)]
  z=min(sum(a[i]*comb(j,i) for i in range(min(j+1,len(a)))) for j in range(M+1))
  return F(z,int(q))
 m=min(check(p,l,h)/comb(6,j) for j,p in enumerate(pols))
 print(k,b,l,h,M,float(m)); assert m>{'.25':F('.002'),'2.2':F('.275'),'.55':F('.045')}[k]
test('.25',-1,'0','1.8')
test('2.2',1,'0','1.8')
test('.55',-1,'.57','1.7')
def integ(p): return sum(c*s.factorial(i)/2**(i+1) for (i,),c in s.Poly(p,x).terms())
M=s.Matrix(8,8,lambda i,j:integ(s.expand((s.diff(x**i,x)-x**i)*(s.diff(x**j,x)-x**j)+x**(i+j+1))))
z=M.inv()[:,0];z=z/z[0]
p=sum(c*x**i for i,c in enumerate(z))
E=(z.T*M*z)[0];res=integ(s.expand((-s.diff(p,x,2)+2*s.diff(p,x)+(x-1)*p)**2))
assert E<R('.729012') and E-R(6,13)*res>R('.729007')
from fractions import Fraction as F
class I:
 def __init__(self,x,y=None):
  if isinstance(x,I):self.a=x.a;self.b=x.b;return
  self.a=F(x);self.b=F(x if y==None else y)
 def __add__(self,y):
  y=I(y);return I(self.a+y.a,self.b+y.b)
 __radd__=__add__
 def __neg__(self):return I(-self.b,-self.a)
 def __sub__(self,y):return self+-I(y)
 def __rsub__(self,y):return -self+y
 def __mul__(self,y):
  y=I(y);q=[x*z for x in [self.a,self.b] for z in [y.a,y.b]]
  return I(min(q),max(q))
 __rmul__=__mul__
 def __truediv__(self,y):
  y=I(y);assert y.a>0
  return self*I(1/y.b,1/y.a)
 def __repr__(self):return str((round(float(self.a),8),round(float(self.b),8)))
def bounds(y):
 y=I(y);assert 0<y.a<=y.b<F('4.81')
 h=I('.729007','.729012')
 u=v=I(0)
 for j in [0,1]:
  t=I(1) if not j else y
  U=t;V=I(j)
  for n in range(1,20):
   t=-t*y*y*y/((3*n+j)*(3*n+j-1));U+=t;V+=(3*n+j)*t/y
  assert max(abs(t.a),abs(t.b))<F('1e-10')
  eps=I('-1e-10','1e-10')
  u+=(1 if not j else h)*(U+eps);v+=(1 if not j else h)*(V+eps)
 return u,v
def gg(y):
 u,v=bounds(y)
 return -u*v/(v*v+y*u*u)
for t,L in [(95,[373,755,1067]),(150,[489,1021,1452]),(200,[579,1239,1767]),(250,[661,1444,2058]),(300,[738,1639]),(305,[746,1658]),(350,[811,1827])]:
 a=F(1000-t,t)
 x=int(float(a)**(1/3)*10**11)
 assert F(x,10**11)**3<=a<=F(x+1,10**11)**3
 k=I(F(x,10**11),F(x+1,10**11))
 for idx,l in enumerate(L):
  for r in [0,1]:
   X=F(l+r,1000)
   u,v=bounds(X);p,q=bounds(k*k*X)
   f=(-1)**(idx+r)*(k*p*v+u*q)
   assert f.a>0,(t,l,f)
 if len(L)==3:
  x,y,z=[F(l,1000) for l in L]
  s=(gg(y)-gg(x))/(y-x)
  h=(gg(z)-gg(x))/(z-x)
  upper=(s+F('1.68')*h)/F('2.68');print(t,upper);assert upper.b<F({95:'1.271',150:'1.081',200:'.877',250:'.647'}[t])
  y,z=[F(l+1,1000) for l in L[1:]];x+=F(1,1000)
  if t==200: assert ((gg(z)-gg(x))/(z-x)).a>F('.75')
assert gg(F('1.6')).a>F('.37')
print('Scalar replay passed')
