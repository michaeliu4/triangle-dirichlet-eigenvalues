"""Uniform scalar bounds for the frozen short-sector curvature argument.
Python standard library only. No PDE solve, eigenvalue sampling or fitted data.
"""
from fractions import Fraction as F
from math import isqrt
from functools import lru_cache
from itertools import product
B=1<<76
D=5
@lru_cache(None)
def ids(d):
 return [(i,j,k)for i in range(d+1) for j in range(d-i+1)for k in range(d-i-j+1) if i+j+k==d]
def table():
 global I,U,J,N,E0
 I=sum((ids(d)for d in range(D+1)),[])
 U={v:i for i,v in enumerate(I)}
 N=len(I);E0=[0]*N
 J=[[(j,U[r])for j,b in enumerate(I) if sum(r:=tuple(x+y for x,y in zip(a,b)))<=D] for a in I]
table()
def up(x,y):return -(-x//y)
def rat(x):return F(str(x))
def rd(x):return up(B*x.numerator,x.denominator)
def pp(x):return x if isinstance(x,P) else P(x)
class P:
 # Centered degree-five polynomial in three normalized variables;
 # every higher-degree term and roundoff is charged to uniform radius e.
 __slots__=('u','e','a')
 def __init__(s,c=0,e=0):
  c=rat(c);e=rat(e)
  x=rd(c); s.u=abs(x);s.e=rd(e)+(int(c*B!=x));s.a=E0.copy();s.a[0]=x
 @staticmethod
 def new(a,e):
  x=P.__new__(P);x.a=a;x.e=e;x.u=sum(map(abs,a));return x
 def bounds(s):
  a=s.a[0];t=s.u-abs(a)+s.e
  return F(a-t,B),F(a+t,B)
 def rad(s,e):return P.new(s.a,s.e+rd(rat(e)))
 def __repr__(s):
  l,h=s.bounds();return f'[{float(l):.5g},{float(h):.5g};e={s.e/B:.2g}]'
 def __add__(s,r):
  r=pp(r);return P.new([a+b for a,b in zip(s.a,r.a)],s.e+r.e)
 __radd__=__add__
 def __neg__(s):return P.new([-a for a in s.a],s.e)
 def __sub__(s,r):return s+-r
 def __rsub__(s,r):return r+-s
 def __mul__(s,r):
  r=pp(r);t=E0.copy();e=(s.u+s.e)*(r.u+r.e)
  for x,G in zip(s.a,J):
   if x:
    m=0
    for j,k in G:
     y=r.a[j];t[k]+=x*y;m+=abs(y)
    e-=abs(x)*m
  return P.new([a//B for a in t],up(e,B)+N)
 __rmul__=__mul__
 def __pow__(s,n):
  return P(1) if not n else s*s**(n-1) if n>0 else s.inv()**(-n)
 def inv(s):
  a=s.a[0];m=2*abs(a)-s.u-s.e
  assert m>0,(s,m)
  t=E0.copy();t[0]=B*B
  for i,G in enumerate(J):
   x=t[i]//a;t[i]=x
   for j,k in G[1:]: t[k]-=x*s.a[j]
  p=P.new(t,0);z=p*s-1
  return P.new(t,up((z.u+z.e)*B,m))
 def __truediv__(s,r):return s* (r.inv() if isinstance(r,P)else P(1/rat(r)))
 def __rtruediv__(s,r):return s.inv()*r
def xlin(a,b,i):
 a=rat(a);b=rat(b);x=P((a+b)/2);y=rd((b-a)/2)
 x.a[U[tuple(int(i==t) for t in range(3))]]=y
 x.e+=1;x.u+=abs(y)
 return x
def poly(x,p):
 y=P(0)
 for z in reversed(p):y=x*y+z
 return y
def mag(x):return F(x.u+x.e,B)
def pthird(z,a):
 x=z-1;assert mag(x)<F(11,100)
 v=[F(1)]
 for n in range(13): v.append(v[-1]*(a-n)/(n+1))
 return poly(x,v).rad('5e-14')
def airy(u):
 x=[P(1),P('.7290095','.0000025'),P(0)]
 for i in range(3,27):x.append(-x[-3]/(i*(i-1)))
 assert mag(u)<F(3,2)
 return poly(u,[i*t for i,t in enumerate(x)][1:]).rad('1e-11')/poly(u,x).rad('1e-11')
def cv(a,b):
 return [sum(a[k]*b[i-k] for k in range(i+1)) for i in range(3)]
def tp(x,a):return [x*z for z in a]
def plus(*args):return [sum(el)for el in zip(*args)]
def radial(c,k,q):
 # A, (T-1/3)A, LA jets obtained through Riccati identities.
 w=1+2*k*q
 pi2=P('9.86960440109','1e-11')
 ell=F(1,3)+1/(4*pi2);v=2*pi2*k**3;im=(1+v).inv()
 d=1-c+v*(-F(1,3)+v/F(5)-v*v/7+v**3/9).rad('1e-11')
 ln=((d*d-c*c)/6+v*(d**4-c**4)/180-d*ell).rad('3e-9')
 t1=(ell*(d+im)-d*im*(F(1,3)+v*d*d/45)).rad('6e-9')
 l1=(c*(ell-(d+c)/3-v*(d**3+c**3)/45)).rad('1e-9')
 z=2*v*ln
 qs=q+2*pi2*k*k*ln*w*(1+z/2+z*z/6+z**3/24).rad('1e-14')
 u=2*k*qs
 assert mag(u)<F(11,100),u
 H=poly(u,[F((-1)**i*3,2*i+5)for i in range(14)]).rad('4e-14')
 phi=1-u*H
 d3=pthird(d,F(1,3));p=pthird(phi,F(-1,3))
 xi=qs/(d3*p)**2
 sh=k*k*d3**4*P('.125','.125')
 eta=(1-H/phi)/(4*p)
 Ar=d3*p*(airy(xi-sh)-2*k*d3*d3*eta)
 iw=w.inv()
 P0=Ar*Ar+qs
 A1=-P0*iw/d;P1=2*Ar*A1+(1+u)*iw
 A2=-(P1/d+2*k*A1)*iw/2;P2=2*Ar*A2+A1*A1
 A3=-(P2/d+4*k*A2)*iw/3
 A=[Ar,A1,A2,A3]
 PP=[P0,P1,P2]
 fc=nh(c,k,q,w)
 fd=nh(d,k,qs,w)
 J=plus(cv(fd[0],tp(d.inv(),PP)),cv(plus([P(1),0,0],tp(2,fd[1])),A),tp(-2*d*k,fd[2]))
 T=plus(tp(-im/d,J),tp(-2*pi2*k*k*t1/d,PP))
 L=plus(tp(-c/d,J),tp(-2*pi2*k*k*l1/d,PP))
 return A,T,L,fc
def nh(d,k,q,w):
 # Jets of (1-I)/k, I', I''; primes denote log-argument derivatives.
 u=2*k*q
 assert mag(u)<F(11,100),u
 polyI=[F((-1)**i,2*i+1) for i in range(17)]
 C=-2*q*poly(u,polyI[1:])
 V=[]
 for i in range(4):
  polyI=[j*polyI[j]+(j+1)*polyI[j+1] for j in range(len(polyI)-1)]
  V.append(poly(u,polyI).rad('1e-8'))
 C=(C-d*d*k*k*(V[0]*4+V[1]*12+V[2]*8)/12).rad('1e-7')
 V=[v.rad(err) for v,err in zip(V,['.000003','.000007','.000019','.000064'])]
 a=2/w;b=a*k
 return [[C,-a*V[0],-b*V[1]/w+b*V[0]/w]]+[[v,b*V[i+1],b*b*(V[i+2]-V[i+1])/2]for i,v in enumerate(V[:2])]
def check(c,k,q,A,T,L,fc,err):
 C,J,K=fc
 Z=[(a+(k/2 if i==0 else 0)).rad(err[0][i])for i,a in enumerate(A)]
 M=[(a-(k/2 if i==0 else 0)).rad(err[1][i])for i,a in enumerate(T)]
 L=[a.rad(err[1][i])for i,a in enumerate(L)]
 P0=plus(cv(Z,Z),[q,1,0])
 B0=plus(P0,tp(-c,cv([1+2*k*q,2*k,0],[Z[1],2*Z[2],3*Z[3]])))
 G=plus(cv(C,P0),tp(c,plus(L,cv(plus([-1,0,0],tp(-2,J)),Z),tp(-2*c*k,K))))
 a,b,e=B0;d,f,g=G;l,m,n=M
 R=a*f-b*d; H=b*g-e*f;V=e*d-a*g
 D=-(R*n+H*l+V*m)
 if not any(err[0]):return R,D
 # Variation about the nominal determinant: enclose its gradient along the entire straight segment.
 def cross(x,y):
  return [x[(i+1)%3]*y[(i+2)%3]-x[(i+2)%3]*y[(i+1)%3] for i in range(3)]
 db=cross(G,M);dg=cross(M,B0);dm=cross(B0,G)
 Jp=plus([1,0,0],tp(2,J));v=plus(tp(2,cv(C,Z)),tp(-c,Jp))
 er=0
 for j,eps in enumerate(err[0]):
  sj=P()
  for i in range(j,3):sj+=2*Z[i-j]*db[i]+v[i-j]*dg[i]
  if j:sj-=c*j*(1+2*k*q)*db[j-1]
  if j<3:sj-=2*c*j*k*db[j]
  er+=mag(sj)*eps
 er+=sum((mag(dm[i])+mag(c*dg[i]))*err[1][i] for i in range(3))
 return R,er
class H:
 # Nonnegative coefficientwise jet majorant: value row and one shape row.
 def __init__(s,a=0,b=0):
  def row(q):return list(map(rat,(q+[0]*4)[:4] if type(q)==list else [q,0,0,0]))
  s.z=[row(a),row(b)]
 def get(s,i,j):return s.z[j][i]
 def __add__(s,t):
  t=hh(t)
  return he(lambda i,j:s.get(i,j)+t.get(i,j))
 __radd__=__add__
 def __mul__(s,t):
  t=hh(t)
  return he(lambda i,j:sum(s.get(k,l)*t.get(i-k,j-l) for l in range(j+1) for k in range(i+1)))
 __rmul__=__mul__
 def __pow__(s,n):return s*s**(n-1) if n>0 else H(1)
 def inv(s):
  out=H();d=1-s.get(0,0);assert d>0
  for j in range(2):
   for i in range(4):
    r=(s*out).get(i,j)+int(i+j==0)
    out.z[j][i]=trim(r/d)
  return out
 def t(s):return H(s.z[1])
 def v(s):return H(s.z[0])
 def __repr__(s):return str([[round(float(x),6)for x in q]for q in s.z])
def hh(t):return t if type(t)==H else H(t)
def he(fn):return H(*[[fn(i,j)for i in range(4)]for j in range(2)])
def trim(a,b=10**10):return F(rd2(a,b),b)
def rd2(x,b):return up(x.numerator*b,x.denominator)
def sqrtup(a):return F(isqrt(rd2(a,10**20))+1,10**10)
def sprod(a,b):return he(lambda i,j:sqrtup(a.get(i,j)*b.get(i,j)))
def bound(q,a0,a1,verbose=False):
 mu=H('.03555','.03555');vv=H('.001265','.00253')
 p=F(1,2)
 a=H(a0,a1)
 j=H('.361','.004')
 f=H('.095','.004')
 K=H([trim(F('.79')*q+F('.017')),'.80'],['.038','.0026'])
 Kp=H(['.78','.058'],['.80','.059'])
 R=(1+a*mu*j)*(p*K*(j*mu)**2).inv()
 rx=a*j+p*mu*j**2*K*R
 ry=K*R*j
 r0=f*(a+p*mu*j*K*R)
 C0=vv*(a*mu*H('.8','3.6')+p*f**2*K*R+H('.60','.08')*R)
 C=C0.inv()
 X1=a*(H('.057','.02')+H('.68','.10')*(mu*rx+vv*H('.60','1.2')*R))
 X2=mu*H('.94','3.7')*(K+a*a)+H('.005','.0006')*(Kp*R+K*mu*(ry+a*rx))
 X3=mu*H('5.6',16)*R+H('1.883')*r0
 N=X1+X2+X3
 g=mu*H('.60','.08')*R+vv*H('.8','3.6')*a+p*mu*f*j*K*R
 gy=mu*H('1.004','.008')*ry+a*vv*H('2.3','7.5')+mu*H('4.1','.50')*R+H('3.142')*(a*vv*H('.8','3.6')+p*mu*j*j*K*R)
 F0=H('.24')*a+sprod(g,gy)
 H0=H('.74')+H('.43')*(mu*H('1.30','.15')*a+f*H('1.002','.005')*K*R+vv*H('5.1','14.5')+mu*H('1.96','.019')*rx)
 z=(F0+H0)*p
 co=p*(F0*F0+H0*H0)
 S=H(['.08','.028'],['.08','.001'])*z*z
 dual=H(['.20','.05'],['.25','.002'])*z
 res=dual.v()*(H([0,1/(F('2.15')-q)])).inv()
 er=dual.v()*res
 er=er+H(0,1)*(2*dual.t()*res+H([5,'.55'])*res*res)
 alls=N*C+(co+S+er)*C*C
 out=H('.001423','.002846')*alls
 if verbose:
  for x in 'a rx ry C0 X1 X2 X3 F0 H0 co S dual er out'.split():print(x,locals()[x])
 return out.z
def prove(nx=2,ny=2,nz=12):
 a0=['.70','1.40','1.10','1.20']
 a1=['1.05',2,'3.3']
 err=bound(rat('1.15'),a0,a1,True)
 guard=[[rat('.0015')]*4,[rat('.007')]*3]
 assert all(x<y for v,w in zip(err,guard) for x,y in zip(v,w)),err
 xx=[F(0)]*4;yy=[F(0)]*3
 dz=[];nz1=[];rw=[]
 for i,j,l in product(range(nx),range(ny),range(nz)):
  c=xlin(F(i,10*nx),F(i+1,10*nx),0)
  k=xlin(F(j,25*ny),F(j+1,25*ny),1)
  q=xlin(F(l*115,100*nz),F((l+1)*115,100*nz),2)
  A,T,L,fc=radial(c,k,q)
  for n,x in enumerate(A):xx[n]=max(xx[n],mag(x)*rat('.889'))
  for n,x in enumerate(T):yy[n]=max(yy[n],max(mag(x),mag(L[n]))*rat('.889'))
  _,p=check(c,k,q,A,T,L,fc,[[0]*4,[0]*3])
  h,e=check(c,k,q,A,T,L,fc,guard)
  rw.append(h.bounds()[0]);dz.append(p.bounds()[0]);nz1.append(e)
 print([float(x)for x in xx],[float(x)for x in yy])
 print('B²G_Q, D nominal, D true',float(min(rw)),float(min(dz)),float(min(u-v for u,v in zip(dz,nz1))))
 assert all(x<rat(y)for x,y in zip(xx+yy,a0+a1))
 assert min(rw)>rat('.18')
 assert min(u-v for u,v in zip(dz,nz1))>rat('.0016')
prove()
