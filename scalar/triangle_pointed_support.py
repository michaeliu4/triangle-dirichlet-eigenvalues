"""Exact rational scalar bounds for the three-window outer support. Python standard library."""
from fractions import Fraction as F

def flo(x): return x.numerator//x.denominator
M=10**32
def dn(x): return flo(M*x)
def up(x): return -dn(-x)
def rr(x):
 y=M
 a=x*M*M
 while y**3<a: y*=2
 while True:
  z=(2*y+a//(y*y))//3
  if z>=y:return y
  y=z
class I:
 def __init__(s,a,b=None):
  if b==None:b=a
  s.l=dn(F(str(a)));s.h=up(F(str(b)))
  assert s.l<=s.h
 @classmethod
 def w(cls,l,h):
  a=cls.__new__(cls); a.l=l;a.h=h;return a
 def __add__(s,b):
  b=ii(b);return I.w(s.l+b.l,s.h+b.h)
 __radd__=__add__
 def __neg__(s):return I.w(-s.h,-s.l)
 def __sub__(s,b):return s+-b
 def __rsub__(s,b):return b+-s
 def __mul__(s,b):
  b=ii(b);v=s.l*b.l,s.l*b.h,s.h*b.l,s.h*b.h;return I.w(min(v)//M,-(-max(v)//M))
 __rmul__=__mul__
 def inv(s):
  assert s.h*s.l>0
  return I.w(M*M//s.h,-(-M*M//s.l))
 def __truediv__(s,b):return s*ii(b).inv()
 def __rtruediv__(s,b):return b*s.inv()
 def __pow__(s,n):
  if n<0:return s.inv()**(-n)
  return I(1) if n==0 else s*(s**(n-1))
 def cb(s):return I.w(rr(s.l),rr(s.h)+1)
 def __repr__(s):return '(%+.6f,%+.6f)'%(s.l/M,s.h/M)
def ii(a):return a if isinstance(a,I) else I(a)
def hull(a,b):return I.w(min(a.l,b.l),max(a.h,b.h))
def l(a):return I.w(a.l,a.l)
def h(a):return I.w(a.h,a.h)
def cut(a,b):
 assert max(a.l,b.l)<=min(a.h,b.h)
 return I.w(max(a.l,b.l),min(a.h,b.h))
kap=I(0,'.02')
class T:
 # constant + k*first + k²*rest
 def __init__(s,a,b=0,c=0):s.a=ii(a);s.b=ii(b);s.c=ii(c)
 def val(s):return s.a+kap*(s.b+kap*s.c)
 def __add__(s,b):
  b=tt(b);return T(s.a+b.a,s.b+b.b,s.c+b.c)
 __radd__=__add__
 def __neg__(s):return T(-s.a,-s.b,-s.c)
 def __sub__(s,b):return s+-b
 def __rsub__(s,b):return b+-s
 def __mul__(s,b):
  b=tt(b);return T(s.a*b.a,s.b*b.a+s.a*b.b,s.c*b.val()+s.a*b.c+s.b*(b.b+kap*b.c))
 __rmul__=__mul__
 def __pow__(s,n):return s*s**(n-1) if n>0 else T(1)
 def __truediv__(s,b):return s*ii(b).inv()
 def __repr__(s):return f'[{s.a},{s.b},{s.c}]'
def tt(a):return a if isinstance(a,T) else T(a)
def A(x):
 # normalized Airy value and derivative
 u=I(0);v=I(0)
 assert 0<x.l<=x.h<=F(543,100)*M
 for j,h0 in enumerate([I(1),I('.729007','.729012')]):
  t=x**j*h0
  for n in range(24):
   u+=t;v+=t*(3*n+j)/x
   t=-t*x**3/((3*n+j+3)*(3*n+j+2))
 e=I('-1e-11','1e-11')
 return u+e,v+e
def airy(x):
 u,v=A(x);return v/u
def vline(x):
 return hull(airy(l(x)),airy(h(x)))
PI2=I('9.86960','9.86961')
ell=I(1)/3+1/(4*PI2)
def nh(d,q):
 # d=m*angle, q=Q corresponding, log I moments
 k=T(0,1);s=2*q.val()
 a=d**2/6
 C=q*I(2)/3-k*q*q*4/5+T(0,0,I('.25')*s**3*I('.96',1)*I(4)/7+I(0,1)*a)
 D=T(I(-1)/3)+k*q*2/15+T(0,0,I('-.02858','-.027')*s**2+I(-1,1)*a*kap)
 E=T(I(1)/15,I(-2,2)*s/50)
 return C,D,E
def core(c,q):
 s=1-c
 # Delta=beta*m, d0=s ; D1=Delta^{-1}
 d=I.w(s.l-dn(F(53,10**6)),s.h)
 K2=2*PI2*kap
 d1=T(1/s,0,K2*I('.333','0.334')/(d*s))
 dm=T(1,0,-K2*I('.9998',1))
 ln0=I('-.191','-.188')
 logT=I('.376','.402')
 logC=I('.001','.004')
 # log L_eff = mu² ln0
 qq=T(q,0,2*PI2*(1+2*kap*q)*ln0*I('.9999',1))
 X=q/s.cb()**2
 q2=qq* T(1/s.cb()**2,0,K2*I('.222','.223')/d.cb()**5)
 sc=2*qq.val()
 p=T(1,q*2/5,I('-.071','-.051')*sc**2+kap*qq.c*I(2)/5)
 xi=q2*T(1,-q*4/5,I('.230','.253')*sc**2-kap*qq.c*I(4)/5)
 # A=m k R_s normalized
 L=T(X,xi.b,xi.c-I(0,1)*d.cb()**4/4)
 rad=vline(hull(L.val(),X))
 A0=vline(X)
 diff=L.b+kap*L.c
 param=hull(X,L.val())
 a0p=-X-A0**2
 W=T(A0,a0p*L.b,a0p*L.c+(-I(1)/2+rad*(param+rad**2))*diff**2)
 dthird=T(s.cb(),0,-K2*I('.111','.112')/d.cb()**2)
 twod=2*T(s.cb()**2,0,-K2*I('.222','.223')/d.cb())
 psi=T(I('.1'),-I(0,'.021')*sc)
 ar=dthird*p*(W-T(0,1)*twod*psi)
 C,Ip,Ipp=nh(c,T(q))
 U,J,K=nh(d,qq)
 P=ar**2+qq
 k=T(0,1);z=ar+k/2
 D=z**2+q
 B=D+P*d1*c
 L0=(J*2+1)*ar+U*P*d1-k*K*d*2
 Mm=-L0*dm*d1-P*d1*T(0,0,2*PI2*logT)-k/2
 Ch=-L0*d1*c-P*d1*T(0,0,2*PI2*logC)
 G=C*D-(Ip*2+1)*z*c-k*Ipp*2*c**2+Ch*c
 lam=I('.38')/s
 Y=(Mm*(1-c*lam)+G*lam)*3*s.cb()
 Tz=Mm+z/3;Cz=Ch;Qz=-P.val()/(d*(1+2*kap*q))
 T1=Tz-ar/3
 # compare Y/B - (g(X) - 1.24 X) - k*W1
 V= -A0/(X+A0**2)-I('1.24')*X
 S=X+A0**2
 f1=(16*X**2*(X+2*A0**2)*S+8*X*A0*(X+2*A0**2)-9*X-3*A0**2)/(10*S**2)
 h1=-6*X**2/5+3*c/(10*s*S)
 W1=s.cb()**2*(f1+I('.76')*h1)
 J2=(Y.c-V*B.c-W1*(B.b+kap*B.c))/B.val()
 return [X,V,W1,J2,B.val(),G.val()/B.val(),ar.val(),T1.val(),Ch.val(),Qz,z.val()]

def inside(x,a,b):assert x.l>ii(a).h and x.h<ii(b).l,(x,a,b)
def allrows():
 c=I('.09','.10');s=1-c
 # columns X, W1, J2, B, G, lower and upper for V
 specs=[
 (32,38,.34,.408,-.492,-.368,-14.6,-5.4,.635,.691,.153,.212,-1.276,-1.262),
 (67,76,.713,.816,-.457,-.229,-15.4,-4.7,.804,.896,.367,.46,-1.234,-1.229),
 (95,99,1.011,1.063,-.209,0,-15.5,-5.7,1.043,1.103,.545,.602,-1.275,-1.2615),
 (99,108,1.054,1.159,-.190,.245,-17.8,-4.4,1.086,1.225,.563,.67,-1.308,-1.2724)]
 slopes={32:(1.47,1.60,.11,.25),38:(1.75,1.90,-.43,-.10),
         67:(3.07,3.34,.12,.55),76:(3.48,3.79,-1.18,-.17),
         95:(4.34,4.74,.19,1.7),108:(4.92,5.38,-3.36,-.34)}
 for row,(lo,hi,*spec) in enumerate(specs):
  N=8
  r=[core(c,I(F(lo*N+(hi-lo)*j,100*N),F(lo*N+(hi-lo)*(j+1),100*N)))for j in range(N)]
  X,V,W1,J2,B,G,U,T1,Ch,Qz,Z=[I.w(min(v[i].l for v in r),max(v[i].h for v in r)) for i in range(len(r[0]))]
  for i,t in enumerate([X,W1,J2,B,G]):inside(t,*spec[2*i:2*i+2])
  inside(U,-.149,.517);inside(T1,-.95,-.330);inside(Ch,-.095,-.029)
  inside(Qz,-1.225,-.625);inside(Z,-.149,.527)
  # True V bounds via concavity and endpoint derivatives, not raw interval V.
  def value(r):
   t=airy(r);d=r+t*t
   return -t/d-I('1.24')*r,1+t/d**2-2*t*t/d-I('1.24')
  v1,g1=value(l(X));v2,g2=value(h(X))
  lower=min(v1.l,v2.l)
  upper=max(v1.h,v2.h)
  if row==0: assert g2.l>0
  if row>=2: assert g1.h<0
  if row==1:
   v,g=value(I('.72'))
   upper=(v+g*(X-I('.72'))).h
  J=I.w(lower,upper)
  # The middle interval uses the sharper lower bound −1.2333 in text.
  if row==1:assert lower>ii('-1.2333').h
  inside(J,*spec[-2:])
  shifted=J+kap*(W1+I('.36'))+kap**2*(J2+10)
  if row==1:inside(shifted,-1.238,-1.20)
  else:inside(shifted,-1.35,-1.252)
  print((lo,hi),X,J,W1,J2,B,G,shifted)
  for n in [lo,hi]:
   if n not in slopes:continue
   q=I(F(n,100))
   xlog=q/c.cb()**2*(1-kap*q*I('.8'))-I(0,1)*kap**2*c.cb()**4/4
   gl=(vline(xlog)-I(0,'.2')*kap*c.cb()**2)*c.cb()*(1+I(0,'.4')*kap*q)+core(c,q)[-1]
   inside(xlog,*slopes[n][:2]);inside(gl,*slopes[n][2:])
   print(' cut',n,xlog,gl)
allrows()
