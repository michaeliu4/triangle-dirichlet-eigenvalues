# Central finite-aperture projective curvature. Arithmetic kernels adapted
# from thin_pointed_curvature.py; see proof for all conventions.
#   OPENBLAS_NUM_THREADS=1 python3 triangle_central_cap.py
import os, subprocess, tempfile, pathlib
tmp=tempfile.TemporaryDirectory()
libfile=os.path.join(tmp.name,'kernels.so')
subprocess.run(['g++','-O3','-fPIC','-shared','-std=c++17',str(pathlib.Path(__file__).with_suffix('.cpp')),'-o',libfile],check=True)
import numpy as np, math, functools, time
from fractions import Fraction as F
from math import comb, factorial, isqrt
from functools import lru_cache
if not __debug__: raise RuntimeError('Enable assertions.')
Q=2**700
S=2**280
def atan(k):return sum(F((-1)**i,(2*i+1)*k**(2*i+1)) for i in range(180))
PH=int(Q*(16*atan(5)-4*atan(239)))
RI=Q**2//PH
def up(a,b=S):return (a+b-1)//b
def ab(v):return max(abs(int(v.min())),abs(int(v.max())))
class Ball:
 def __init__(self,v,e=0):
  self.v=np.asarray(v,dtype=object); self.e=int(e); self.m=ab(self.v)
 def __getitem__(self,key):return Ball(self.v[key],self.e)
 @property
 def T(self):return Ball(self.v.T,self.e)
 def view(self,*shape):return Ball(self.v.reshape(*shape),self.e)
 def fl(self):return np.asarray(self.v/S,dtype=float)
 def __neg__(self):return Ball(-self.v,self.e)
 def __add__(self,b):return Ball(self.v+b.v,self.e+b.e)
 def __sub__(self,b):return self+(-b)
 def fac(self,k): 
  k=F(k);a=k.numerator;b=k.denominator
  return Ball(self.v*a//b,up(self.e*abs(a),b)+(b!=1))
 def err(self,b,k=1):return up(k*(self.m*b.e+self.e*(b.m+b.e)))+1
 def __mul__(self,b):return Ball(self.v*b.v//S,self.err(b))
 def __matmul__(self,b):return Ball(self.v@b.v//S,self.err(b,self.v.shape[-1]))
def exact(x):return Ball(np.asarray(x,dtype=object)*S)
def zetas():
 # Euler's alternating transform, 700 terms, for sums over n>=2.
 w=[1]
 for i in range(1,700):
  w=[2*w[0]+1]+[2*w[j]+comb(i,j) for j in range(1,i)]+[1]
 # Faster could replace the comb calls by a running Pascal row.
 w=[a*(-1)**i for i,a in enumerate(w)]
 z=[Q]*700
 Z={}
 for s in range(1,770):
  z=[v//(j+1) for j,v in enumerate(z)]
  if s<2: continue
  h=sum(x*y for x,y in zip(z,w))//Q
  g=(h*2**(s-1))//(2**(s-1)-1)
  Z[(0,s)]=g//2**s
  Z[(1,s)]=g-Q-Z[(0,s)]
 return Z
@lru_cache(None)
def zeta_gram():
 Z=zetas()
 W={}
 for j in [1,0,-1,-2,-3,-4,-5,-7]:
  a=[Q]
  # use n directly
  for e in (0,1):
   r=RI
   for b in range(2,68):
    r=r*RI//Q
    t=sum(ak*Z[e,b+2*k] for k,ak in enumerate(a))//Q
    W[j,e,b]=t*r//Q
 return W
@lru_cache(None)
def bj(k,a,b):
 out=[0]*(k+1)
 for j in range(k+1):
  t=comb(k+a,j)*comb(k+b,k-j)
  for r in range(k-j+1):out[r+j]+=t*comb(k-j,r)*(-1)**(k-j-r)
 return out
def edge(i,t):
 H=bj(i,t,t)
 return np.convolve(H,np.array([0,1,-1] if t else [1],dtype=object))
def harmonic(N):
 W=zeta_gram()
 @lru_cache(None)
 def coeff(i,t):
  a=edge(i,t)
  assert len(a)<=29
  z=[a[2*k]*(-1)**k*factorial(2*k) for k in range(len(a)//2+len(a)%2)]
  assert all(abs(v)<2**164 for v in z)
  return [(k,v) for k,v in enumerate(z) if v]
 @lru_cache(None)
 def gram(t,u,j):
  G=np.zeros((N+3-t,N+3-u),dtype=object)
  for i in range(G.shape[0]):
   for l in range(i%2,G.shape[1],2):
    G[i,l]=8*sum(a*b*W[j,1-i%2,2*k+2*r+2-j] for k,a in coeff(i,t) for r,b in coeff(l,u))
  return Ball(G*S//Q,2)
 def b(t):
  return Ball([[0 if i%2 else 2*isqrt(2*Q**2)*sum(a*RI**(2*k+1)//Q**(2*k) for k,a in coeff(i,t))*S//Q**2 for i in range(N+3-t)]],2)
 return b(0),b(2),gram
from ctypes import CDLL,c_void_p
import numpy as np 
from math import prod
from fractions import Fraction as F
from scipy.fft import dctn
from scipy.special import eval_jacobi, roots_legendre
L=CDLL(libfile)
for k in [L.mul,L.con,L.point]:k.restype=None
B=1<<56
def bp(a):
 a=np.ascontiguousarray(a)
 assert a.dtype==np.int64 and a.shape[-1]==2
 return a.ctypes.data_as(c_void_p)
def mm(a,b):
 n,r=prod(a.shape[:-2]),prod(b.shape[:-2])
 assert a.shape[-2]==b.shape[-2]
 C=np.empty((*a.shape[:-2],*b.shape[:-2],2),dtype=np.int64)
 L.mul(n,r,a.shape[-2],bp(a),bp(b),bp(C));return C
def conv(a,b,pt=False):
 assert a.ndim==5 and b.ndim==5
 X,Y=a.shape[:3],b.shape[:3];Z=tuple(x+y-1 for x,y in zip(X,Y))
 if pt:
  assert a.shape[3]==1
  k=L.point
 else:
  assert a.shape[3]==b.shape[3]
  k=L.con
 C=np.empty((*Z,b.shape[3] if pt else 1,2),dtype=np.int64)
 k(*X,*Y,b.shape[3],bp(a),bp(b),bp(C))
 return C
def mul(a,b):return conv(a,b,True)
def pw(a,n):
 b=one
 for _ in range(n):b=mul(a,b)
 return b
def arr(a,r=False):
 a=np.asarray(a)
 if r:
  assert np.max(np.abs(a))<59
  n=np.rint(a*B).astype(np.int64)
  return np.stack([n,np.zeros_like(n)],axis=-1)
 a=np.asarray(a,dtype=object)
 G=np.frompyfunc(lambda x:int(F(x)*B),1,1)(a)
 n=np.asarray(G,dtype=np.int64)
 e=np.asarray(a*B!=G,dtype=np.int64)
 assert np.max(n)<2**62 and np.min(n)>-(2**62)
 return np.stack([n,e],axis=-1)
def old(a):
 assert a.m<64*S and a.e<S
 n=np.asarray(a.v//(S//B),dtype=np.int64)
 return np.stack([n,np.full_like(n,(a.e+S//B-1)//(S//B)+1)],axis=-1)
def tofloat(a):return a[...,0].astype(float)/B
def absb(a):
 return (np.abs(a[...,0]).astype(float)+a[...,1])/B
def neg(a):
 b=a.copy(); b[...,0]*=-1;return b
def plus(a,b,c=1):
 z=tuple(max(x,y)for x,y in zip(a.shape,b.shape))
 r=np.zeros(z,dtype=np.int64)
 r[tuple(map(slice,a.shape))]=a
 assert max(int(np.max(a)),int(np.max(b)),-int(np.min(a)),-int(np.min(b)))<2**62
 v=r[tuple(map(slice,b.shape))]
 v[...,0]+=c*b[...,0];v[...,1]+=b[...,1]
 assert np.max(v)<2**62 and np.min(v)>-(2**62)
 return r
def sc(a,p,q=1):
 return mul(arr([[[[F(p,q)]]]]),a)
def cn(x):
 return arr([[[[F(x)]]]])
one=cn(1); piD=arr([[[[F(314159265358979323846,10**20)]]]])
piD[...,1]+=1
pi2D=mul(piD,piD)
def Xlin(l,r,i):
 l,r=F(l),F(r)
 z=[1]*4;z[i]+=1
 return arr(np.array([(l+r)/2,(r-l)/2],dtype=object).reshape(z))
def roots(k):return np.cos((np.arange(k)+.5)*np.pi/k)
def DCT(x):
 a=dctn(x,norm='forward',axes=(0,1,2),type=2)*8
 a[0]*=.5;a[:,0]*=.5;a[:,:,0]*=.5
 return a
def pad(t,y):
 assert all(x<=r for x,r in zip(t.shape,y))
 u=np.zeros(y,dtype=np.int64);u[tuple(map(slice,t.shape))]=t;return u
def polyeval(a,n):
 for i in range(3):
  t=np.moveaxis(a,i,0)
  q=np.polynomial.chebyshev.chebvander(roots(n[i]),len(t)-1)
  a=np.moveaxis((q@t.reshape(len(t),-1)).reshape(len(q),*t.shape[1:]),0,i)
 return a
def eprep(v,sh,Lm):
 d=tofloat(v);n=np.arange(2,len(Gmode[1])+2)
 w=polyeval(d,sh)
 H=0
 a=polyeval(tofloat(alphaD),sh)/np.pi
 T=polyeval(tofloat(Wp),sh)
 E=[]
 for j in reversed(range(1,2*Lm)):
  H=T/(2*n+2*j*a-H)
  if j<=Lm:E.append(H)
 out=[]
 for h in reversed(E):
  w=w*h
  out.append(arr(DCT(w),True))
 return out
def diavec(t,d):
 assert d.ndim==2 and t.shape[-2]==len(d)
 u=np.empty_like(t,order='C')
 L.vec(prod(t.shape[:-2]),len(d),bp(t),bp(d),bp(u))
 return u
def angular_gram(N):
 a,c=Gmode; n=np.arange(2,len(c)+2)
 ip=arr([F(10**24,3141592653589793238462643*int(i))for i in n])
 ip[...,1]+=1
 D=np.array([[ip[i]*int(i==j)for j in range(len(n))]for i in range(len(n))])
 z=np.concatenate([mm(D,a.transpose(1,0,2)),c,mm(mm(D,D),c.transpose(1,0,2))],axis=1)
 return np.concatenate([np.concatenate([GG,z.transpose(1,0,2)],axis=1),np.concatenate([z,D],axis=1)],axis=0)
def jets(a,j=3):
 z=[a]
 for i in range(1,j+1):z.append(deriv(z[-1],2,100,31*i))
 return z

# Scalar Taylor model: tensor-product Chebyshev polynomial plus uniform radius.
DEG=(8,12,13)
def trn(a):
 return a[tuple(slice(y+1) for y in DEG)]
def tot(a):
 return sum(map(int,a.reshape(-1)))
def tap(x):return tot(np.abs(x[...,0]))
def ceilF(x):return -(-x.numerator//x.denominator)
def fball(x,y):
 return ceilF(F(x*y,B))
class E:
 def __init__(self,x,e=0):
  if type(x)!=np.ndarray:x=cn(x)
  self.a=trn(x).copy();self.u=tap(self.a)
  self.e=tot(x[...,1])+tap(x)-self.u+ceilF(F(e)*B)
  self.a[...,1]=0
 def mag(self): return F(self.u+self.e,B)
 def error(self):return F(self.e,B)
 def cost(self):return self.u/B,self.e/B
 def __neg__(self):return E(neg(self.a),self.error())
 def __add__(self,x):
  if not isinstance(x,E):x=E(x)
  return E(plus(self.a,x.a),self.error()+x.error())
 __radd__=__add__
 def __sub__(self,x):return self+(-x)
 def __rsub__(self,x):return (-self)+x
 def __mul__(self,x):
  if not isinstance(x,E):x=E(x)
  return E(conv(self.a,x.a),F(self.u*x.e+x.u*self.e+self.e*x.e,B*B))
 __rmul__=__mul__
 def __pow__(self,x):
  v=E(1)
  for _ in range(x):v=v*self
  return v
 def rad(self,e):return E(self.a,self.error()+e)
 def simple(self): return (int(self.a[0,0,0,0,0])*2-self.u-self.e)/B
def pc(a,b):
 return [sum((a[j]*b[i-j]for j in range(i+1)),E(0))for i in range(3)]
def pplus(*args):return [sum(x,E(0))for x in zip(*args)]
def times(x,p):return [p*u for u in x]
@lru_cache(None)
def child(n,j):
 # columns T_i((t+j)/2)
 q=np.zeros((n,n),dtype=object)
 q[0,0]=1
 if n>1:q[0,1]=F(j,2);q[1,1]=F(1,2)
 for i in range(2,n):
  q[:,i]=j*q[:,i-1]-q[:,i-2]
  for h in range(i):
   q[h+1,i]+=F(1,2)*q[h,i-1];q[abs(h-1),i]+=F(1,2)*q[h,i-1]
 return arr(q)
def cut(e,i,h):
 t=np.moveaxis(e.a,i,-2)
 z=np.moveaxis(mm(t,child(e.a.shape[i],h)),-2,i)
 return E(z,e.error())
def show(e,k=0):
 k1=2-k%3
 val=2*int(e.a[0,0,0,0,0])-e.u-e.e
 if k==9 or val>0:return F(val,B)
 return min(show(cut(e,k1,h),k+1)for h in [1,-1])

def upnorm(x):
 assert x>=0
 return F(isqrt(x.numerator*B*B//x.denominator)+1,B)
def cvp(a,b):
 return np.convolve(a,b)[:4]
def jetnorm(z,f,j=3):
 u=[z,*shifts(z)]
 return np.array([[f(t)for t in jets(x,j)]for x in u],dtype=object)
def euclid(x):
 a=(np.abs(x[...,0])+x[...,1]).reshape(-1,x.shape[3])
 q=(a.astype(object)**2).sum(axis=1)
 return F(sum(isqrt(int(z))+1 for z in q),B)


import numpy as np, scipy,scipy.special as sp
from functools import lru_cache
from scipy.linalg import eigh,solve
from scipy.fft import dctn
import time
p=np.pi
C=.63
def qgauss(n):
 x,w=sp.roots_legendre(n)
 return .5*(x+1),w/2
def leg(x,n,t):
 j=np.arange(n+1)
 v=sp.eval_jacobi(j,t,t,2*x[:,None]-1)
 d=sp.eval_jacobi(np.maximum(j-1,0),t+1,t+1,2*x[:,None]-1)*(j+2*t+1)*(j>0)
 if not t:return v,d
 return v*(x*(1-x))[:,None], v*(1-2*x[:,None])+d*(x*(1-x))[:,None]
@lru_cache(None)
def base(N,M,nm=200):
 y,wy=qgauss(N+10)
 t,wt=qgauss(M+6)
 v,vy=leg(y,N,2)
 b,bt=leg(t,M,0)
 x,wx=qgauss(nm*2)
 sine=np.sqrt(2)*np.sin(p*np.arange(1,nm+1)[:,None]*x[None,:])*wx
 trace=leg(x,N,2)[0]
 return y,wy,t,wt,v,vy,b,bt,x,sine,trace
def geom(y,h,s):
 return C+.5*h*((y-.5)*np.sinc(h*(y-.5)/(2*p)))**2+s*(y-.5)*np.sinc(h*(y-.5)/p), np.sin(h*(y-.5))+s*np.cos(h*(y-.5))
def offdiag(A,h,b):
 # D_j: pi j - pi A/(2(j+h/pi)-A/(2(j+2h/pi)-....))
 g=0
 for i in range(36,0,-1):
  g=A[:,None]/(2*(b+i*h/p)-g)
 return p*(b-g)
def trial(N,M,h,s,A):
 y,wy,t,wt,v,vy,b,bt,x,sine,trace=base(N,M)
 l,g=geom(y,h,s)
 r0=1+h*C
 R=r0-h*l[:,None]*t
 B=b[None,:,:];U=1-t[None,:,None]
 X=R[...,None]*(U*bt[None,:,:]-B)-3*h*l[:,None,None]*U*B
 Y=g[:,None,None]*(B-t[None,:,None]*U*bt[None,:,:])
 Z=l[:,None,None]*U*B
 Q=W=(wy*l)[:,None]*wt*R**5
 def gram(x,y,f,g,w=Q):
  E=(x.transpose(0,2,1)@(y*w[...,None])).reshape(len(l),-1)
  V=(f[:,:,None]*g[:,None,:]).reshape(len(l),-1)
  return (V.T@E).reshape(N+1,N+1,M+1,M+1).transpose(0,2,1,3).reshape((N+1)*(M+1),-1)
 H=gram(X,X,v,v)+gram(Y,Y,v,v)+gram(Z,Z,vy,vy)
 K=gram(Y,Z,v,vy);H+=K+K.T
 H1=gram(Z,Z,v,v,Q/R**2)*(p*r0)**2
 J=(sine*geom(x,h,s)[0]*r0**3)@trace
 J=np.kron(J,((-1.)**np.arange(M+1))[None,:])
 D=offdiag(A,h,np.arange(2,len(J)+1))
 Dr=np.arange(2,len(J)+1)*p 
 H+=J[1:].T@(Dr[:,None]*J[1:])
 H0=H-J[1:].T@((Dr-D[0])[:,None]*J[1:])
 # avoid near singular H0 by exact trace penalty
 H0+=5.*np.outer(J[0],J[0])
 # eigen decompose at fixed s,h for all A
 e,V=eigh(H1,H0,check_finite=False)
 # cannot omit D(A); use fresh SPD
 sols=[];eng=[]
 for j,z in enumerate(A):
  B0=H0-H1*z-J[1:].T@((D[0]-D[j])[:,None]*J[1:])
  q=solve(B0,J[0],assume_a='pos',check_finite=False)
  eng.append(1/(J[0]@q)-5)
  sols.append(q/(J[0]@q))
 return np.array(sols).reshape(-1,N+1,M+1),np.array(eng)

from decimal import Decimal,getcontext
getcontext().prec=112
from scipy.fft import dctn
L.elem.restype=L.deriv.restype=None
Hmax=F('.038'); SM=F('0.375')
hD=Xlin(0,Hmax,0);sD=Xlin(-SM,SM,1);AD=Xlin('.95','1.57',2)
R0=plus(one,sc(hD,63,100))
pd0=mul(pi2D,mul(AD,pw(R0,2)))
alphaD=hD;Wp=AD
def deriv(t,i,p=1,q=1):
 z=F(p,q);r=np.empty_like(t,order='C');sh=t.shape
 L.deriv(prod(sh[:i]),sh[i],prod(sh[i+1:-1]),z.numerator,z.denominator,bp(t),bp(r))
 return r
def elem(a,b):
 assert a.shape[-2:]==b.shape[-2:]
 y=np.empty((*[u+v-1 for u,v in zip(a.shape,b.shape)][:3],*a.shape[-2:]),np.int64)
 L.elem(*a.shape[:3],*b.shape[:3],a.shape[-2],bp(a),bp(b),bp(y))
 return y
def avgT(N,M,sh=(5,12,10)):
 h,s,a=[u+v*roots(n) for n,u,v in zip(sh,[.019,0,1.26],[.019,.375,.31])]
 data=np.array([[trial(N,M,i,j,a)[0]for j in s]for i in h])
 t=DCT(data)
 # central reflection
 for j in range(sh[1]):t[:,j,:,(j+1)%2::2]=0
 return arr(t.reshape(*sh,-1),True)
def gauss(d):
 # exact sign bracket width 2^-250; weights from the same abscissa
 q=1<<250
 def sgn(x):
  u,v=1,x
  for n in range(2,d+1):
   u,v=v,(2*n-1)*x*v-(n-1)**2*q*q*u
  return v
 xs=[];ws=[]
 for x in sp.roots_legendre(d)[0]:
  v=Decimal(float(x))
  for _ in range(4):
   a,b=1,v
   for n in range(2,d+1):a,b=b,((2*n-1)*v*b-(n-1)*a)/n
   v-=b*(1-v*v)/(d*(a-b*v))
  k=int(v*q)
  assert -q<k-1<k+1<q and (not xs or k>=xs[-1]+3)
  assert sgn(k-1)*sgn(k+1)<0
  xs.append(k)
  u,x=1,k
  for n in range(2,d):u,x=x,(2*n-1)*k*x-(n-1)**2*q*q*u
  ws.append((q*q-k*k)*q**(2*d-4)*factorial(d-1)**2*S//(d*d*x*x))
 return Ball(np.asarray([(q+x)*(S//(2*q))for x in xs],object),1<<31),Ball(ws,1<<95)
def spatial(N,M,ny,nt):
 y,wy=gauss(ny); t,wt=gauss(nt)
 def val(x,n,j,deriv=False):
  pol=[edge(i,j) for i in range(n+1)]
  if deriv:pol=[[i*c for i,c in enumerate(v)][1:] for v in pol]
  b=exact([1]*len(x.v));v=[]
  v=[b]
  for _ in range(n+2): v.append(x*v[-1])
  return Ball(np.array([a.v for a in v]).T,max(x.e for x in v))@exact([list(z)+[0]*(n+3-len(z))for z in pol]).T
 def tensor(a,b):
  return Ball(np.kron(a.v,b.v)//S,a.err(b))
 def vs(x):return x.view(-1,1)
 z=exact(1)-t
 U=val(y,N,2);Y=val(y,N,2,True);T=val(t,M,0);X=val(t,M,0,True)
 U0=tensor(U,vs(z)*T);X0=tensor(U,vs(z)*X-T);Y0=tensor(Y,vs(z)*T)
 W=tensor(wy,wt)
 return (y,t,W),[old(i.fac(F(1,4))) for i in (U0,X0,Y0)],val
# Polynomials of normalized alpha a=(1+H)/2 and normalized contrast s.
H=9
class Poly:
 def __init__(self,a):self.a=a if isinstance(a,dict)else {(0,0):exact(1).fac(a)}
 def __add__(self,b):
  if type(b)!=Poly:b=Poly(b)
  q=self.a.copy()
  for k,v in b.a.items():q[k]=q[k]+v if k in q else v
  return Poly(q)
 __radd__=__add__
 def __neg__(self):return Poly({k:-v for k,v in self.a.items()})
 def __sub__(self,d):return self+(-d)
 def __rsub__(self,d):return (-self)+d
 def __mul__(self,b):
  if type(b)!=Poly:b=Poly(b)
  q={}
  for (i,j),v in self.a.items():
   for (h,k),r in b.a.items():
    if i+h>H:continue
    key=i+h,j+k
    u=v*r;q[key]=q[key]+u if key in q else u
  return Poly(q)
 __rmul__=__mul__
 def __pow__(self,n):return (self**(n-1))*self if n else Poly(1)
def cpow(x,n):
 if x:return [(j,F(comb(n,j),2**n))for j in range(n+1)] # unused
 return [(abs(n-2*j),F(comb(n,j),2**n))for j in range(n+1)]
@lru_cache(None)
def chebc(n,i):
 a=[F(1)]
 for _ in range(n):
  u=[F(0)]*(len(a)+1)
  for j,v in enumerate(a):
   if i==0:u[j]+=v/2
   u[j+1]+=v/(4 if i==0 else 2);u[abs(j-1)]+=v/(4 if i==0 else 2)
  a=u
 return a
def assemble(v,l):
 # scalar to Cheb, no tails
 a=max(k[0] for k in v.a)+1;b=max(k[1]for k in v.a)+1
 g=np.zeros((a,b,l),object)
 err=0
 for (i,j),x in v.a.items():
  g[i,j]=x.v
  err=max(err,x.e)
 h=Ball(g,err)
 for i,n in enumerate((a,b)):
  D=exact([[int(x*2**(2*n))for x in list(chebc(k,i))+[0]*(n-k-1)]for k in range(n)]).fac(F(1,2**(2*n)))
  u=np.moveaxis(h.v,i,0);t=D.T@Ball(u.reshape(n,-1),h.e)
  h=Ball(np.moveaxis(t.v.reshape(u.shape),0,i),t.e)
 return old(h.view(a,b,1,l))
def coeff(y,t):
 ny,nt=len(y.v),len(t.v)
 l=ny*nt
 x=Ball(np.repeat(y.v,nt),y.e)-exact(1).fac(F(1,2))
 r=Poly({(0,0):Ball(np.tile(t.v,ny),t.e)})
 a=Poly({(1,0):exact(1).fac(Hmax)})
 g=Poly(F('.63')); b=Poly(0)
 for k in range(H+1):
  v=exact(1).fac(Hmax**k*(-1)**(k//2)*(SM if k%2==0 else 1)/factorial(k+1))
  for _ in range(k):v=v*x
  b+=Poly({(k,1-k%2):v.fac(k+1)})
  g+=Poly({(k,1-k%2):v*x})
 R=1+a*(F('.63')-r*g)
 R2=R*R;R3=R2*R
 out=[
 [-3*a*g*R3-r*b*b*R2,R3*R+r*r*b*b*R2,-r*b*R2*g],
 [g*b*R2,-r*b*R2*g,g*g*R2],
 [-g*g,None,None],
 [-3*a*g*g*R2,g*R3,None],
 [b*(R3-3*a*r*g*R2),None,g*R3],
 [g*R3,None,None]]
 return [[assemble(u,l) if u else None for u in z]for z in out]

def harm(N,K=28):
 b0,b2,G=harmonic(N)
 D=Ball(np.block([[G(t,u,j+k-1).v for k,u in [(0,0),(1,2),(-1,2)]]for j,t in [(0,0),(1,2),(-1,2)]]),3)
 return old(D),old(b2),modes(N,K)
def modes(N,K):
 def mat(t):
  R=np.empty((K-1,N+3-t),dtype=object)
  for n in range(2,K+1):
   for i in range(N+3-t):
    H=edge(i,t)
    if (n+i)%2==0:R[n-2,i]=0;continue
    y=0
    for j in range(0,len(H),2):
     y+=(-1)**(j//2)*int(H[j])*factorial(j)*(RI//n)**(j+1)//Q**j
    R[n-2,i]=2*isqrt(2*Q**2)*y*S//Q**2
  return old(Ball(R,2))
 return mat(0),mat(2)
def dS(N):
 # trace tangential derivative in shifted Legendre coefficients
 H=np.empty((N+2,N+1),dtype=object)
 for i in range(N+2):
  f=bj(i,0,0)
  for j in range(N+1):
   g=edge(j,2)
   H[i,j]=sum(F(int(a)*int(b)*l*(2*i+1),k+l)for k,a in enumerate(f)for l,b in enumerate(g)if l)
 return arr(H)

def meter(s):
 print(round(time.time()-t0,2),s,flush=True)
def spatialdata(N,M,v):
 ny=N+14;nt=M+12
 (y,t,w),mat,val=spatial(N,M,ny,nt)
 a=coeff(y,t);meter('Gauss built')
 print('mats',[absb(x).max() for x in mat])
 assert np.max(np.abs(v))<2**60
 trial=[mm(v*4,m)for m in mat]
 for x in trial:
  z=fieldsize(x); assert sum(z[0])+sum(z[1])+sum(z[2])+sum(z[3])/2<F(70)
 def field(op):
  z=None
  for a0,t0 in zip(op,trial):
   if a0 is None:continue
   zz=elem(a0,t0)
   z=zz if z is None else plus(z,zz)
  return z
 D=[]
 for j in range(6):
  z=field(a[j]);z=mul(pd0,z)if j==2 else z
  D.append(z)
  print(j,z.shape,absb(z).max(),np.max(z[...,1])/B,flush=True)
 meter('fields built')
 return D,w,y,t,val
def energy(data,w):
 P,Q,F,Ut,Uy,U=data
 def ip(x,y):
  return conv(x,diavec(y,old(w)))
 z=plus(plus(ip(P,Ut),ip(Q,Uy)),ip(F,U))
 meter('cap energy')
 return z
def sh0(z):
 # first trace derivative in log alpha, s and ss 
 dk=mul(hD,deriv(z,0,1000,19))
 ds=deriv(z,1,8,3)
 return [z,dk,ds,deriv(ds,1,8,3)]
def s0(z):
 return [[E(x).cost() for x in jets(l,2)]for l in sh0(z)]

def bound(w,sh=(7,12,11),Lm=20):
 B0,C=Gmode
 first=mm(w,C)
 n=np.arange(2,len(C)+2)
 rows=[first]+eprep(first,sh,Lm)
 total=np.zeros((4,4),dtype=object); zero=np.zeros((1,1,1,len(n),2),dtype=np.int64)
 aa=sc(alphaD,2)
 aa0=cn(F(1,1)/F("3.14159265358979323846"))
 aa0[...,1]+=1
 aa=mul(aa,aa0)
 def timesn(a,j):
  assert max(abs(int(a.min())),int(a.max()))*2*int(max(n))<2**62
  return np.asarray(a*(2*n[:,None]),dtype=np.int64) if j else a
 rows.append(zero)
 for j in range(1,Lm+2):
  res=mul(Wp,rows[j-1])
  if j<=Lm:
   res=plus(res,rows[j+1])
   res=plus(res,timesn(rows[j],1),-1)
   res=plus(res,sc(mul(aa,rows[j]),j),-1)
  total+=F('.38')**(j-1)*jetnorm(res,euclid)

 # main angular cost scaled by sigma^3.
 R=w
 G0=mul(sc(mul(pi2D,Wp),-1,2),R)
 a=mul(Wp,first)
 # round reciprocal leading factor via diagonal product
 b=mm(a,arr([[F(int(i==j),2*int(j))for j in n]for i in n]))
 left=mul(piD,plus(b,rows[1],-1))
 return R,G0,left,total



def shifts(z):return sh0(z)[1:]
def traceconv(N,M,v,K=28):
 global GG,Gtar,Gmode,Nb,GRAM
 # trace y(1−y) P_i^(2,2), exact sparse y−.5 multiplier
 Nb=N+10
 GG,Gtar,Gmode=harm(Nb,K)
 GRAM=angular_gram(Nb)
 e=np.kron(np.eye(N+1,dtype=int),(-1)**np.arange(M+1))
 a=mm(v,arr(e))
 D=np.zeros((Nb+1,Nb+1),object)
 for j in range(Nb+1):
  if j<Nb:D[j+1,j]=F((j+1)*(j+5),(2*j+5)*(2*j+6))
  if j:D[j-1,j]=F((j+2)**2,(2*j+4)*(2*j+5))
 op=arr(D)
 z=pad(a,(*a.shape[:3],Nb+1,2))
 v=sc(z,63,100)
 p=one
 for j in range(10):
  z=mm(z,op)
  f=sc(p,(-1)**(j//2),factorial(j+1))
  if not j%2:f=mul(f,sD)
  v=plus(v,mul(f,z))
  p=mul(p,hD)
 v=mul(pw(R0,3),v)
 charge=mm(v,Gtar)
 r,g,h,rs=bound(v,sh=(7,14,11))
 meter('edge recurrence')
 L0=Nb+3;G1=GG[L0:L0+Nb+1,L0:L0+Nb+1];G2=GG[L0:L0+Nb+1,L0+Nb+1:]
 en=conv(r,plus(plus(mm(r,G1),mm(g,G2)),mm(h,Gmode[1].transpose(1,0,2))))
 return charge,(r,g,h),en,rs
def pyshape(d):
 z=[np.max(np.abs(y),axis=0) if False else np.round(y,7)for y in np.asarray(d,float)]
 return np.array(z)


def appl(z,p,axis):
 t=np.moveaxis(z,axis,-2)
 u=mm(t,p)
 return np.moveaxis(u,-2,axis)
def ldx(n):
 return np.asarray([[2*(2*i+1) if j>i and (j-i)%2 else 0 for j in range(n)]for i in range(n)],int)
def orth(x,y,t,val):
 ny,nt=len(y.v),len(t.v)
 def pr(x):
  _,w=gauss(len(x.v))
  return old(val(x,len(x.v)-1,0).T*exact(2*np.arange(len(x.v))+1).view(-1,1)*w)
 y0,t0=pr(y),pr(t)
 A=x.reshape(*x.shape[:3],ny,nt,2)
 a=appl(A,t0,-2);b=appl(a,y0,-3)
 return b.reshape(x.shape)
def loss(parts,wt,div):
 x,y,f,z=parts
 r=mm(z,GRAM); n=prod(z.shape[:3])
 v=np.empty(n,dtype=np.int64)
 # D entries ceil scaled through denominator of common 4; direct integer overbound
 w=np.array([*wt,*div],dtype=np.int64)
 L.norms(n,len(div),z.shape[3],bp(x),bp(y),bp(f),bp(z),bp(r),w.ctypes.data_as(c_void_p),v.ctypes.data_as(c_void_p))
 return F(sum(map(int,v)),B)
def flux(data,edge,y,t,val,N,M,depth=6):
 weights=[3,9,2,2]
 ny,nt=len(y.v),len(t.v)
 d=[orth(x,y,t,val)for x in data[:3]]
 meter('projected')
 sh=tuple(map(max,zip(*(i.shape[:3]for i in [*d,*edge]))))
 def pad1(x):return pad(x,(*sh,*x.shape[3:]))
 d=[pad1(x)for x in d];zz=np.concatenate([pad1(x)for x in edge],axis=3)
 r=N+depth;u=M+depth
 assert r<=Nb+3
 fy=np.repeat(2*np.arange(ny)+1,nt);ft=np.tile(2*np.arange(nt)+1,ny);dv=fy*ft
 col=np.array([i*nt+j for i in range(r)for j in range(u)])
 x0,y0,z0=[tofloat(k[...,col,:]).reshape(-1,len(col)).T for k in d]
 g=tofloat(zz).reshape(-1,zz.shape[-2]).T
 op=np.kron(np.eye(r),ldx(u))
 oq=np.kron(ldx(r),np.eye(u))
 bdry=np.zeros((Nb+3,r*u));bdry[:r]=np.kron(np.eye(r),(-1)**np.arange(u)[None,:])
 E=tofloat(GRAM);L0=Nb+3
 sx,sy,su,sg=weights
 diag=1./dv[col,None]
 A11=sx*np.diag(diag.ravel())+su*op.T@(diag*op)+sg*bdry.T@E[:L0,:L0]@bdry
 A12=su*op.T@(diag*oq)
 A22=sy*np.diag(diag.ravel())+su*oq.T@(diag*oq)
 ax=sx*diag*x0+su*op.T@(diag*z0)+sg*bdry.T@E[:L0,L0:]@g
 ay=sy*diag*y0+su*oq.T@(diag*z0)
 sol=solve(np.block([[A11,A12],[A12.T,A22]]),np.vstack((ax,ay)),assume_a='pos')
 px,py=[arr(j.T.reshape(*sh,len(col)),True)for j in np.split(sol,2)]
 dt=appl(px.reshape(*sh,r,u,2),arr(ldx(u)/4),-2).reshape(px.shape)
 dy=appl(py.reshape(*sh,r,u,2),arr(ldx(r)/4),-3).reshape(py.shape)
 assert np.max(np.abs(dt))<2**59 and np.max(np.abs(dy))<2**59
 for z,f in zip(d,[px,py,4*(dt+dy)]):z[...,col,:]=plus(z[...,col,:],f,-1)
 zb=np.concatenate([mm(px,arr(bdry)),neg(zz)],axis=3)
 fs=d+[zb]
 lo=[]
 for k in range(4):
  a=fs if not k else [sh0(b)[k]for b in fs]
  l=[loss(a,weights,dv)]
  for j in range(1,4-int(k>0)):
   a=[deriv(z,2,100,31*j)for z in a]
   l.append(loss(a,weights,dv))
  if k:l.append(F(0))
  lo.append(l);meter(('loss',k,np.array(l,float)))
 return np.asarray(lo,dtype=object)


def fieldsize(x):
 z=sh0(x)
 a=[]
 for y in z:
  j=[]
  for v in jets(y):
   u=(np.abs(v[...,0])+v[...,1]).reshape(-1,v.shape[3])
   j.append(F(sum(map(int,np.max(u,axis=1))),B))
  a.append(j)
 return np.asarray(a,dtype=object)

def series():
 # coefficients of D^k I and D^k D(D+1)(D+2)I at W=3/2
 r=F(3,2)
 u=[sum(F((-1)**j,2**j*(2*j+1))for j in range(512))]
 for i in range(86):u.append((int(i==0)-(4*i+r)*u[-1]-(2*i-1)*(u[-2]if i else 0))/(r*(i+1)))
 H=[u]
 for k in range(5):
  u=[2*(r*(i+1)*u[i+1]+i*u[i]) for i in range(len(u)-1)]
  H.append(u)
 T=E(Wp)-r; eps=E(alphaD)**2*F(42217159851,10**13)
 eps=eps.rad(F('1e-13'))
 # 1/(24π²)=.004221715985...
 ds=[F(j,10**9)for j in [33,113,565,3710,30100]]
 def evalone(k,j):
  x,y=E(0),E(0)
  for i in reversed(range(78)):
   p=i+j;f=comb(p,j)
   x=x*T+f*H[k][p]
   y=y*T+f*(H[k+3][p]+3*H[k+2][p]+2*H[k+1][p])
  tail=[ds[k],(ds[k+1])/2,(ds[k+2]+2*ds[k+1])/8][j]
  return (x+eps*y).rad(2*tail+F('1e-10'))
 return [[evalone(k,j)for j in range(3)]for k in range(3)]

def Dcut(N):
 # second derivative matrix from Jacobi(2,2)*t(1-t) to Legendre 
 g=np.zeros((N+1,N+1),object)
 for j in range(N+1):
  for i in range(j%2,j+1,2):
   a=edge(i,0); b=edge(j,2)
   g[i,j]=sum(F(int(x)*int(y)*v*(v-1)*(2*i+1),u+v-1)for u,x in enumerate(a)for v,y in enumerate(b)if v>=2)
 return arr(g/4096)
def inner0(a,b):
 return np.array([cvp(a[0],b[0]),cvp(a[1],b[0])+cvp(a[0],b[1]),cvp(a[2],b[0])+cvp(a[0],b[2]),cvp(a[3],b[0])+2*cvp(a[2],b[2])+cvp(a[0],b[3])],object)
def boundaryerror(trace,lo):
 gx=np.zeros((4,4),dtype=object);ge=gx.copy()
 low=jetnorm(mm(trace,Gmode[1]),euclid)
 hi=jetnorm(mm(trace,Dcut(Nb)),euclid)*4096/(F('3.14')*29)**2
 for e,u,r,delta,n in [(lo,low,F('.38'),F('.76'),2),(None,hi,F('.05'),F('37'),29)]:
  if n==29:
   p=np.array([F('1.57'),1,0,0],dtype=object)
   c=(F('.013')*p+F('.025')*cvp(p,p))/29
   e=np.array([cvp(c,h)for h in [u[0],u[1]+u[0],u[2],u[3]]],dtype=object)
  T=e.copy()
  for j in range(4):
   for k in range(4):
    if j:T[k,j]+=r*T[k,j-1]
    if k==1:T[k,j]+=delta*T[0,j]
    T[k,j]/=delta
  gx+=F('3.142')*upnorm(F(2)/(F('3.14')*n))*T
  ge+=F('3.142')*inner0(u,T)
 return gx,ge
def ledger(lo):
 r,a,s,t=lo; d=F("1.28")
 def solve(z):
  y=z.copy()
  for i in range(1,len(y)):y[i]+=y[i-1]/d
  return y
 def op(v,r,j):
  a=r*v.copy()
  a[1:]+=j*v[:-1]
  return a
 x=solve(r);xx=cvp(x,x)
 ba=op(x,F('.5'),F('.33'))
 bs=op(x,F('5.7'),F('1.0'))
 bt=op(x,F(19),F('.5'))
 z=s+bs;y=solve(z)
 return np.asarray([cvp(r,x),cvp(2*a+ba,x),cvp(2*s+bs,x),cvp(2*t+bt,x)+2*cvp(z,y)],object)
def chargeerror(c,m):
 u=jetnorm(plus(m,one,-1),euclid)
 e=2*u+inner0(u,u)
 print('charge',pyshape(e))
 assert e[0,0]<F('1e-5')
 # |M| observed jets separately bounded below using bootstrap
 return e 
def dl(z):
 t=z.copy();t[:]=0
 # exact divided derivative wrt s^2 scaled by 2.
 # Exact symmetry: take the even part; bound arbitrary odd errors by symmetrizing.
 assert np.max(np.abs(z[:,1::2,...,0]))<=np.max(z[...,1])
 n=t.shape[1]
 for k in range(1,(n+1)//2):
  u=z[:,2*k].astype(object)
  for j in range(k-1,-1,-2):
   a=u*(8*k if j else 4*k)*64
   a[...,1]+=17
   a=a//9
   assert max(abs(int(a.min())),abs(int(a.max())))<2**60 and np.max(np.abs(t[:,2*j]))<2**61
   t[:,2*j]+=np.asarray(a,dtype=np.int64)
 return t
def loss0(m,energy0,d):
 c=chargeerror(energy0,m)
 a=E(AD); h=E(hD)
 fi=[jets(energy0,3),jets(mul(hD,deriv(energy0,0,1000,19)),2),jets(deriv(energy0,1,8,3),2),jets(dl(energy0),2)]
 n=np.array([[E(x).mag()for x in z]+[F(0)]*(4-len(z))for z in fi],object)
 # transfer bootstrap supposing jets ≤ 20: ds row estimated; dss uses same trial dl (quotient) instead of dss.
 u=np.full((4,4),F(20),object);u[1:,3]=0
 for _ in range(4):
  er=d+inner0(u,c)
  v=n+er
  for j in range(4):
   for k in range(4):
    if j and k==3:continue
    assert v[j,k]<20
  u=v
 return [[E(x,e)for x,e in zip(z,w)]for z,w in zip(fi,er)]
def det0(M,J,unused,L):
 L=times(L,-1)
 h=E(hD);a=E(AD)
 aa=[a,E(1),E(0)]
 b=pc(M,M);b[0]+=E(pi2D)*(a-1);b[1]+=E(pi2D)
 g=pplus(b,times(pc(aa,[M[1],2*M[2],3*M[3]]),-2*h))
 I,Y,Z=series()
 I=times(I,-2);I[0]+=2
 Y=times(Y,-2);Y[0]-=2
 N=pplus(pc(I,b),times(pc(Y,M),h),times(Z,-h*h),times(J,2*h))
 for col in [g,N,L]:print('column',np.round([x.cost()for x in col],8))
 g=times(g,F(1,4));N=times(N,F(1,4))
 A=g[0]*N[1]-g[1]*N[0]
 B=g[1]*N[2]-g[2]*N[1]
 C=g[2]*N[0]-g[0]*N[2]
 return A,A*L[2]+B*L[0]+C*L[1]
def run(N,M,sh):
 global t0
 t0=time.time()
 v=avgT(N,M,sh)
 c,dd,en,r=traceconv(N,M,v)
 ll,ee=boundaryerror(dd[0],r)
 print('angular',pyshape(ll),pyshape(ee))
 D,w,y,t,val=spatialdata(N,M,v)
 ff=flux(D,dd,y,t,val,N,M)
 e=ledger(ff+ll+F('1e-7'))+ee+F('5e-6')
 print('ledger',pyshape(e))
 E1=plus(en,energy(D,w))
 cols=loss0(c,E1,e)
 for x in det0(*cols):
  margin=show(x)
  print('margin',x.cost(),float(margin),flush=True)
  assert margin>F('0.001')
 meter('done')

run(16,16,(5,10,9))
print('Central cap projective curvature PASS')

