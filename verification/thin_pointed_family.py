# 3-parameter finite-aperture response certificate for pointed triangles.
# Adapted from the phase-jet polynomial energy and flux verifier.
# From a fresh directory containing both files:
#   OPENBLAS_NUM_THREADS=1 python3 thin_pointed_family.py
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
def basis(N):
 deg=N+2
 ex=[(i,j)for i in range(deg+1)for j in range(deg+1-i)]
 pos={z:k for k,z in enumerate(ex)}
 n=len(ex)
 D=math.lcm(*range(1,2*deg+3))**2
 B=np.array([[D//((a+c+1)*(a+b+c+d+2))for c,d in ex]for a,b in ex],dtype=object)
 def raw(t):
  ids=[(i,j)for i,j in ex if i+j<=deg-t]
  C=np.zeros((n,len(ids)),dtype=object)
  Z=np.zeros((deg+1-t,len(ids)),dtype=object)
  for col,(i,j) in enumerate(ids):
   verts=edge(i,t)
   Z[i,col]=(-1)**j
   for k,u in enumerate(verts):
    if not u:continue
    d=i+t-k
    coeff=np.convolve(np.array([comb(d,q)*(-1)**q for q in range(d+1)],dtype=object),bj(j,2*i+2*t+1,0))
    for b in range(k+1):
     w=u*comb(k,b)*(-1)**(k-b)
     for a,v in enumerate(coeff):
      C[pos[a+k-b,b],col]+=w*v
  X=np.zeros_like(C);Y=np.zeros_like(C)
  for l,(a,b) in enumerate(ex):
   if a:X[pos[a-1,b]]=a*C[l]
   if b:Y[pos[a,b-1]]=b*C[l]
  return C,X,Y,exact(Z)
 G,P,T,Z=raw(0);U,X,Y,W=raw(2)
 inv=np.array([(2*i+1)*(2*i+2*j+2)for i,j in ex],dtype=object)
 R=(G.T@B)*inv[:,None]
 def project(A):
  # Project to F by diagonal mass.
  H=np.zeros_like(A)
  for k,(i,j) in enumerate(ex):
   use=np.flatnonzero(R[k,:])
   H[k]=R[k,use]@A[use]
  return Ball(H*S//D,1)
 return Ball((S//inv).reshape(-1,1),1),project(P),project(T),Z,project(U),project(X),project(Y),W



from ctypes import CDLL,c_void_p
import numpy as np 
from math import prod
from fractions import Fraction as F
from scipy.fft import dctn
from scipy.special import eval_jacobi, roots_legendre
L=CDLL(libfile)
for k in [L.mul,L.con,L.point]:k.restype=None
B=1<<54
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
  assert np.max(np.abs(a))<100
  n=np.rint(a*B).astype(np.int64)
  return np.stack([n,np.zeros_like(n)],axis=-1)
 a=np.asarray(a,dtype=object)
 G=np.frompyfunc(lambda x:int(F(x)*B),1,1)(a)
 n=np.asarray(G,dtype=np.int64)
 e=np.asarray(a*B!=G,dtype=np.int64)
 assert np.max(n)<2**62 and np.min(n)>-(2**62)
 return np.stack([n,e],axis=-1)
def old(a):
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
k0=cn('0.3700184841536781');k0[...,1]+=11
def Xlin(l,r,i):
 l,r=F(l),F(r)
 z=[1]*4;z[i]+=1
 return arr(np.array([(l+r)/2,(r-l)/2],dtype=object).reshape(z))
colc=Xlin(0,'0.1',1);Qq=None
def init(a,b,N):
 global phi,alphaD,vis,Wp,S3,S6,plist,Vw,M,P,T,Z,U,X,Y,W,GG,Gtar,Gmode,Wstar,CC,JN,D0,DK,DT,Rk
 t0=Xlin(a,b,0);phi=t0;S3=pw(t0,3);S6=pw(t0,6)
 alphaD=mul(S3,colc);vis=mul(k0,pw(t0,2))
 Wp=plus(one,sc(mul(vis,Qq),2))
 M,P,T,Z,U,X,Y,W=field(N)
 GG,Gtar,Gmode=harm(N)
 Rk=mulspace(N)
def field(N):
 return tuple(old(a)for a in basis(N))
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
def shape(N):
 return [(i,j)for i in range(N+3)for j in range(N+3-i)]
def mulspace(N):
 ids=shape(N)
 R=np.empty((len(ids),len(ids)),dtype=object);R[:]=0
 pos={z:h for h,z in enumerate(ids)}
 for h,(i,j) in enumerate(ids):
  A=2*i+1;r=2*j+A
  R[h,h]=(1-F(A*A,r*(r+2)))/2
  if i+j<N+2:R[pos[i,j+1],h]=F((j+1)*(j+A+1),(r+1)*(r+2))
  if j:R[pos[i,j-1],h]=F(j*(j+A),r*(r+1))
 return arr(R)
def roots(k):return np.cos((np.arange(k)+.5)*np.pi/k)
def DCT(x):
 a=dctn(x,norm='forward',axes=(0,1,2),type=2)*8
 a[0]*=.5;a[:,0]*=.5;a[:,:,0]*=.5
 return a
def trial(a,b,N,sh=(7,5,11)):
 # unconstrained floating point proposal only
 M0,P0,T0,Z0,U0,X0,Y0,H,GG0,R=map(tofloat,[M,P,T,Z,U,X,Y,W,GG,Rk])
 gt=tofloat(Gtar)@H
 C=tofloat(Gmode[1])@H
 di=np.sqrt(M0)
 r,R1=np.linalg.eigh(di*R/di.T)
 U1,X1,Y1=[R1.T@(di*t) for t in (U0,X0,Y0)]
 A0=H.T@GG0[N+3:2*N+4,N+3:2*N+4]@H
 A1=H.T@GG0[N+3:2*N+4,2*N+4:]@H
 ns=np.arange(2,len(C)+2); d=np.pi*ns
 u=(float(Qcap)/2)*(1+roots(sh[2]))
 def proposal(t,c):
  k=.370018484153678*t*t;al=c*t**3;J=(1+t**3*np.tan(al*r))/(1-np.tan(al*r)/t**3)
  p=(np.cos(al*r)-np.sin(al*r)/t**3)**(-2)
  v=1+2*k*u
  e=0
  for j in reversed(range(45)):e=np.pi**2*v[:,None]/(2*(d+(j+1)*al)-e)
  G0=t**6*X1.T@(X1/J[:,None])+Y1.T@(J[:,None]*Y1)+t**3*A0
  G1=np.pi**2*U1.T@((J*p)[:,None]*U1)+t**3*np.pi**2*A1/2
  eps=e-np.pi**2*v[:,None]/(2*d)
  H0=G0-G1*v[:,None,None]-t**3*C.T@(eps[...,None]*C)
  z=np.linalg.solve(H0,np.tile(gt.T,(len(u),1,1)))[...,0]
  return z/(z@gt.T)
 nodes=((a+b)/2+(b-a)/2*roots(sh[0]),.05*(1+roots(sh[1])))
 vp=arr(DCT(np.array([[proposal(t,c) for c in nodes[1]]for t in nodes[0]])),True)
 # force first coefficient by exact projection to trace; choose first trial basis vector.
 gt=mm(Gtar,W.transpose(1,0,2))
 q=plus(one,mm(vp,gt),-1)
 v0=int(gt[0,0,0]);v1=int(gt[0,0,1])
 assert v0>0
 for i in np.ndindex(*sh):
  r=int(q[i+(0,0)]); e=int(q[i+(0,1)])
  m=r*B//v0; rad=(abs(r*B-m*v0)+e*B+abs(m)*v1+v0-v1-1)//(v0-v1)
  assert v0>v1 and max(abs(m),rad)<2**60
  vp[i+(0,0)]+=m;vp[i+(0,1)]+=rad
 return vp

def cutfreq(a,i,m):
 return a[tuple(slice(0,m if k==i else None)for k in range(a.ndim))]
def nextR(R):
 order=np.argsort(np.abs(R[...,0]),axis=1)[:,-3:]
 # all lower entries vanish except zero-centered balls from arr on exact zeros
 assert np.min(np.take_along_axis(np.abs(R[...,0]),order,axis=1))>=0
 h=np.arange(len(R))
 mask=np.ones(R.shape[:2],bool);mask[h[:,None],order]=False
 assert np.max(np.abs(R[mask]))==0
 return np.concatenate([order[...,None],R[h[:,None],order]],axis=-1)
def rmult(z,R):
 t=np.empty_like(z,order='C')
 L.shift(prod(z.shape[:-2]),len(R),bp(z),R.ctypes.data_as(c_void_p),bp(t))
 return t
def chebpower(x,j):
 p=[F(1)];r,s=(x[0]+x[1])/2,(x[1]-x[0])/2
 for _ in range(j):
  v=[F(0)]*(len(p)+1)
  for h,a in enumerate(p):
   v[h]+=r*a;v[abs(h-1)]+=s*a/2;v[h+1]+=s*a/2
  p=v
 return p
def kernels(a,b,Jm,dx):
 # jth Taylor coefficient in chi*r with eta = sigma^6. 
 # J'=J^2+eta; P=J'/(1+eta), JP=P'/2.
 a,b=F(a),F(b)
 H=[[F(1)]]
 for n in range(Jm+2):
  v=[F(0)]*(n+2)
  for i in range(n+1):
   for j,r in enumerate(H[i]):
    for k,s in enumerate(H[n-i]):v[j+k]+=r*s
  if n==0:v[1]+=1
  H.append([r/(n+1)for r in v])
 powers=[chebpower((a,b),6*i) for i in range(Jm+3)]
 def Frob(z,n):
  z=np.asarray(z,dtype=object)
  v=[F(0)]*len(powers[len(z)-1])
  for i,t in enumerate(z):
   for j,u in enumerate(powers[i]):v[j]+=t*u
  # uniform omitted coefficient error incl either log-shape derivative and identity
  eps=sum((n+1+2*b*i*i/(3*(b-a)))*abs(x) for i,x in enumerate(v) if i>dx)/10**n
  return eps,arr([t/5**n for t in v[:dx+1]]).reshape(-1,1,1,1,2)
 out=[];errs=np.zeros(3,dtype=object)
 for n in range(Jm+1):
  G=H[n+2].copy()
  for i in range(1,len(G)):G[i]-=G[i-1]
  assert not G[-1]
  J0=[F(0)]+[(-1)**n*u for u in reversed(H[n])]
  J1=H[n]
  J2=[z*(n+2)*(n+1)/2 for z in G[:-1]]
  z=[Frob(j,n)for j in [J0,J1,J2]]
  errs+=np.array([x[0] for x in z])
  out.append([x[1] for x in z])
 assert max(errs)<F("1e-11")
 return out
def bulk(v,a,b,N,Jm=10,dx=10):
 D=shape(N+Jm)
 pos={h:i for i,h in enumerate(D)}
 col=[pos[h]for h in shape(N)]
 R=nextR(mulspace(N+Jm))
 K=kernels(a,b,Jm,dx)
 out=[]
 for k,G in enumerate([X,Y,U]):
  Z=np.zeros((*v.shape[:3],len(D),2),dtype=np.int64);Z[...,col,:]=mm(v,G)
  Zp=0
  for n in range(Jm+1):
   H=K[n][k]
   y=mul(H,Z)
   f=arr(chebpower((F(0),F(1,2)),n)).reshape(1,-1,1,1,2)
   w=mul(f,y)
   Zp=plus(Zp,w) if n else w
   if n<Jm: Z=rmult(Z,R)
  if k==2:Zp=mul(mul(pi2D,Wp),Zp)
  out.append(Zp)
 return out,np.asarray(col),D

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
def bound(v,sh=(10,7,13),Lm=21):
 B0,C=Gmode
 w=mm(v,W);first=mm(w,C)
 n=np.arange(2,len(C)+2)
 rows=[first]+eprep(first,sh,Lm)
 total=np.zeros((3,4),dtype=object); zero=np.zeros((1,1,1,len(n),2),dtype=np.int64)
 aa=sc(alphaD,2)
 aa0=cn(F(1,1)/F("3.14159265358979323846"))
 aa0[...,1]+=1
 aa=mul(aa,aa0)
 def timesn(a,j):
  assert np.max(np.abs(a))<2**55
  return np.asarray(a*(2*n[:,None]),dtype=np.int64) if j else a
 rows.append(zero)
 for j in range(1,Lm+2):
  res=mul(Wp,rows[j-1])
  if j<=Lm:
   res=plus(res,rows[j+1])
   res=plus(res,timesn(rows[j],1),-1)
   res=plus(res,sc(mul(aa,rows[j]),j),-1)
  total+=F('.41')**(j-1)*jetnorm(res,euclid)

 # main angular cost scaled by sigma^3.
 R=mul(S3,w)
 G0=mul(sc(mul(pi2D,Wp),-1,2),R)
 a=mul(Wp,first)
 # round reciprocal leading factor via diagonal product
 b=mm(a,arr([[F(int(i==j),2*int(j))for j in n]for i in n]))
 left=mul(mul(piD,S3),plus(b,rows[1],-1))
 return R,G0,left,total


def diavec(t,d):
 assert d.ndim==2 and t.shape[-2]==len(d)
 u=np.empty_like(t,order='C')
 L.vec(prod(t.shape[:-2]),len(d),bp(t),bp(d),bp(u))
 return u
def deriv(t,i,p=1.0,q=1):
 # d/d normalized [-1,1] before multiplicative factors
 d=len(t.swapaxes(0,i))
 C=arr([[F(2*j if h else j)*F(p)/F(q) if j>h and (j-h)%2 else 0 for j in range(d)]for h in range(d)])
 s=np.moveaxis(t,i,-2)
 z=mm(s,C)
 return np.moveaxis(z,-2,i)
def shifts(t):
 # derivative coefficient matrices (j + offset)
 def shiftder(i,g,m):
  # (offset + variable) d/dvariable
  n=t.shape[i]
  H=np.zeros((n,n),dtype=object)
  for j in range(1,n):
   for l in range(j-1,-1,-2):
    c=m*(2*j if l else j)
    H[l,j]+=c*g;H[l+1,j]+=c/2;H[abs(l-1),j]+=c/2
  p=np.moveaxis(t,i,-2)
  z=mm(p,arr(H*F(1,4)))
  assert np.abs(z).max()<2**62//4
  z*=4
  return np.moveaxis(z,-2,i)
 z=shiftder(1,F(1),F(1))
 return plus(plus(z,shiftder(0,(sigB+sigA)/(sigB-sigA),F(-1,3))),shiftder(2,F(1),F(2,3))),z
def angular_gram(N):
 a,c=Gmode; n=np.arange(2,len(c)+2)
 ip=arr([F(10**24,3141592653589793238462643*int(i))for i in n])
 ip[...,1]+=1
 D=np.array([[ip[i]*int(i==j)for j in range(len(n))]for i in range(len(n))])
 z=np.concatenate([mm(D,a.transpose(1,0,2)),c,mm(mm(D,D),c.transpose(1,0,2))],axis=1)
 return np.concatenate([np.concatenate([GG,z.transpose(1,0,2)],axis=1),np.concatenate([z,D],axis=1)],axis=0)
def loss(parts,D,beta):
 x,y,f,z=parts
 w=np.array([*beta,*[(2*i+1)*(2*i+2*j+2)for i,j in D]],dtype=np.int64)
 assert max(beta)<8192
 r=mm(z,GRAM); n=prod(z.shape[:3])
 v=np.empty(n,dtype=np.int64)
 L.norms(n,len(D),z.shape[3],bp(x),bp(y),bp(f),bp(z),bp(r),w.ctypes.data_as(c_void_p),v.ctypes.data_as(c_void_p))
 return F(sum(map(int,v)),B)
def flux(data,bc,N,Dg,col,weights):
 global GRAM
 GRAM=angular_gram(N)
 r,g,h,ee=bc
 L0=N+3; dim=len(M)
 sh=tuple(map(max,zip(*(a.shape[:3]for a in [*data,r,g,h]))))
 def padding(u):
  return pad(u,(*sh,*u.shape[3:]))
 full=[padding(u)for u in data]
 x,y,f=[tofloat(e[...,col,:]).reshape(-1,dim).T for e in full]
 t0=np.concatenate([padding(u)for u in [r,g,h]],axis=3)
 w=tofloat(t0).reshape(-1,t0.shape[-2]).T
 sx,sy,su,sg=weights
 diag,op,oq,bdry,E=map(tofloat,[M,P,T,Z,GRAM])
 A11=sx*np.diag(diag.ravel())+su*op.T@(diag*op)+sg*bdry.T@E[:L0,:L0]@bdry
 A12=su*op.T@(diag*oq)
 A22=sy*np.diag(diag.ravel())+su*oq.T@(diag*oq)
 ax=sx*diag*x-su*op.T@(diag*f)+sg*bdry.T@(E[:L0,L0:]@w)
 ay=sy*diag*y-su*oq.T@(diag*f)
 sol=np.linalg.solve(np.block([[A11,A12],[A12.T,A22]]),np.vstack((ax,ay)))
 px,py=[arr(i.T.reshape(*sh,dim),True)for i in np.split(sol,2)]
 for i,z in enumerate([neg(px),neg(py),plus(mm(px,P),mm(py,T))]):
  full[i][...,col,:]=plus(full[i][...,col,:],z)
 zz=np.concatenate([mm(px,Z),neg(t0)],axis=3)
 fs=[*full,zz]
 # derivative checks.

 lo=[]
 for k in range(3):
  t=fs if not k else [plus(z,shifts(z)[0])if k==1 else shifts(z)[1] for z in fs]
  u=[loss(t,Dg,weights)]
  for j in range(1,4-int(k>0)):
   t=[deriv(z,2,2,Qcap*j) for z in t]
   u.append(loss(t,Dg,weights))
  lo.append(u)
  print('loss',k,np.round(list(map(float,u)),9),flush=True)
 return lo

def energy(v,data,bc,col):
 x,y,f=(q[...,col,:]for q in data)
 r,g,h,_=bc
 A=[mm(z,diavec(u.transpose(1,0,2),M[:,0,:]))for z,u in zip((x,y,f),(X,Y,U))]
 RR=plus(plus(*A[:2]),A[2],-1)
 N1=W.shape[0]; L0=N1+2
 G1=GG[L0:L0+N1,L0:L0+N1]
 G2=GG[L0:L0+N1,L0+N1:]
 C=Gmode[1]
 ang=plus(plus(mm(r,G1),mm(g,G2)),mm(h,C.transpose(1,0,2)))
 RR=plus(RR,mm(ang,W.transpose(1,0,2)))
 val=conv(v,RR)
 return val
def jets(a,j=3):
 z=[a]
 for i in range(1,j+1):z.append(deriv(z[-1],2,2,Qcap*i))
 return z

# Scalar Taylor model: tensor-product Chebyshev polynomial plus uniform radius.
DEG=(9,7,12)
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
def invphi(j):
 r,s=(sigA+sigB)/2,(sigB-sigA)/2
 y=[F(0)]*19
 for i in range(19):
  f=F(comb(j+i-1,i),r**j)*(-s/r)**i
  for k,v in enumerate(chebpower((F(-1),F(1)),i)):y[k]+=f*v
 assert 2*F(comb(j+18,19),r**j)*(s/r)**19<F('1e-13')
 return E(arr(y).reshape(-1,1,1,1,2),F('1e-13'))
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
  for i in reversed(range(74)):
   p=i+j;f=comb(p,j)
   x=x*T+f*H[k][p]
   y=y*T+f*(H[k+3][p]+3*H[k+2][p]+2*H[k+1][p])
  tail=[ds[k],(ds[k+1])/2,(ds[k+2]+2*ds[k+1])/8][j]
  return ((x+eps*y)*(E(vis)*2)**j).rad(tail+F('1e-10'))
 return [[evalone(k,j)for j in range(3)]for k in range(3)]
def pc(a,b):
 return [sum((a[j]*b[i-j]for j in range(i+1)),E(0))for i in range(3)]
def pplus(*args):return [sum(x,E(0))for x in zip(*args)]
def times(p,x):return [p*u for u in x]
def baseerror(lo,sups):
 # lo and sups indexed (r, D_m+1, D_alpha)
 km=F('.37')*sigA**2
 D=F('2.15')+3*km-F('2.8')*km*km
 delta=D-Qcap
 r,s,u=[[x+y for x,y in zip(a,b)]for a,b in zip(lo,sups)]
 v=[r[0]]
 for j in range(1,4):v.append(r[j]+v[-1]/delta)
 def cv(a,b):return [sum(a[j]*b[i-j] for j in range(i+1))for i in range(min(len(a),len(b)))]
 a=cv(v,v)
 def zz(t,c,d):return [2*x+(F(c)*D*a[i]+(F(d)*a[i-1] if i else 0))/delta for i,x in enumerate(cv(t,v))]
 return [cv(r,v),zz(s,'1.70','1.34'),zz(u,'.55','.50')]
def detcols(b,errors):
 u=E(k0)*invphi(4)
 sm,sa=shifts(b)
 def inp(j,t):return [E(a,e)*u for a,e in zip(jets(t,3 if j==0 else 2),errors[j])]
 z=inp(0,b);F0=inp(1,plus(b,sm));A0=inp(2,sa)
 P0=pc(z,z)
 P0[0]+=E(Qq);P0[1]+=1
 I,J,K=series()
 W0=E(Wp);C=E(colc);V=E(vis)
 B0=pplus(P0,times(-C,pc([W0,2*V,E(0)],[z[1],2*z[2],3*z[3]])))
 J[0]+=1
 I[0]-=1
 V1=E(F(10**18,370018484153678100),F("1e-13"))*invphi(2)
 G0=pplus(times(-V1,pc(I,P0)),times(C,pplus(A0,times(-1,pc(J,z)),times(-V*C*F(1,2),K))))
 return B0,G0,F0
def margins(cols):
 b,g,f=cols
 G=b[0]*g[1]-b[1]*g[0]
 H=b[1]*g[2]-b[2]*g[1]
 I=b[2]*g[0]-b[0]*g[2]
 L=-(G*f[2]+H*f[0]+I*f[1])
 return G,L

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
 if k==9 or val>B//1000:return F(val,B)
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
def area(t):
 s=shape(N)
 M=[(2*i+1)*(2*i+2*j+2)for i,j in s]
 a=(np.abs(t[...,0])+t[...,1]).reshape(-1,len(s))
 q=(a.astype(object)**2)
 q=((q+np.array(M)-1)//np.array(M)).sum(axis=1)
 return F(sum(isqrt(int(z))+1 for z in q),B)
def dS(N):
 # trace tangential derivative in shifted Legendre coefficients
 H=np.empty((N+2,N+1),dtype=object)
 for i in range(N+2):
  f=bj(i,0,0)
  for j in range(N+1):
   g=edge(j,2)
   H[i,j]=sum(F(int(a)*int(b)*l*(2*i+1),k+l)for k,a in enumerate(f)for l,b in enumerate(g)if l)
 return arr(H)
def leftloss(v,lo,ag):
 # lo = computed *entering* polynomial continued-fraction defects
 s=F; C=s('3.142')*sigB**3
 gx=np.zeros((3,4),dtype=object);ge=gx.copy()
 z=mm(v,W)
 # low-mode norms 
 low=jetnorm(mm(z,Gmode[1]),euclid)
 # tail n≥29 via trace derivative
 hi=jetnorm(mm(z,dS(N)),euclid)/(F('3.14')*29)
 for e,u,r,delta,n in [(lo,low,s('.41'),s('.72'),2),(None,hi,s('.05'),s('37'),29)]:
  if n==29:
   p=np.array([F('2.04'),F('.742'),0,0],dtype=object)
   c=(F('.032')*p+F('.025')*cvp(p,p))/29
   e=np.array([cvp(c,h)for h in [u[0],u[1],u[2]+u[0]]],dtype=object)
  T=e.copy()
  for j in range(4):
   for k in range(3):
    if j:T[k,j]+=r*F('.742')*T[k,j-1]
    if k==2:T[k,j]+=delta*T[0,j]
    T[k,j]/=delta
  gx+=C*upnorm(F(ag)/(F('3.14')*n))*T
  ge+=C*np.array([cvp(u[0],T[j])+(cvp(u[j],T[0])if j else 0)for j in range(3)],dtype=object)
 return gx,ge
def op_tail(v,wts):
 # mu relative angular action of neglected low-frequency geometry multipliers.
 D=np.zeros((3,4),dtype=object);E=D.copy();M=F('9.87')
 for op,d,e in [(X,F('6e-12'),F('3e-10')),(Y,F('6e-12'),F('3e-10')),(U,F('4e-10'),F('8e-9'))]:
  a=jetnorm(mm(v,op),area)
  if op is U:y=np.array([F('2.04')*M,F('.742')*M,0,0],dtype=object)
  else:y=np.array([1,0,0,0],dtype=object)
  h=np.array([cvp(d*y,s)for s in a],dtype=object)
  h[1:]+=cvp(e*y,a[0])
  mult=wts[0] if op is X else wts[1] if op is Y else wts[2]
  D+=upnorm(F(mult))*h
  E+=np.array([cvp(a[0],h[j])+(cvp(a[j],h[0])if j else 0)for j in range(3)],dtype=object)
 return D,E
def checkW(sigA,sigB):
 km=F('.37')*sigA**2
 D=F('2.15')+3*km-F('2.8')*km*km
 delta=D-Qcap
 return [ceilF(t)for t in [F('3.06')*D/delta/sigA**6,F('2.5')*(1+F('1.53')*(1/(2*km)+Qcap)/delta),5*F('.371')**2/sigA**2/delta,F('1.44')/sigA**3]]
def main(s,t,n):
 global sigA,sigB,siga,sigb,N
 sigA=F(s);sigB=F(t);siga=float(sigA);sigb=float(sigB);N=n
 init(sigA,sigB,N)
 vp=trial(siga,sigb,N)
 out,col,Dg=bulk(vp,sigA,sigB,N,12,12)
 bc=bound(vp)
 weights=checkW(sigA,sigB)
 print("weights",weights)
 left,le=leftloss(vp,bc[3],weights[3]);op,oe=op_tail(vp,weights)
 lo=flux(out,bc,N,Dg,col,weights)
 energy0=energy(vp,out,bc,col)
 err=baseerror(lo,left+op)
 er=[[x+y for x,y in zip(l,ee)]for l,ee in zip(err,le+oe)]
 cols=detcols(energy0,er)
 def close(cols,i):
  if i==0:
   return [show(y)for y in margins(cols)]
  return list(map(min,zip(*(close([[cut(e,2,h)for e in col]for col in cols],i-1)for h in (-1,1)))))
 for label,bound0 in zip(['first','curvature'],close(cols,2)):
  print(label,'lower margin',float(bound0),flush=True)
  assert bound0>F('0.0001')
# Independent continuous parameter charts: (sigma interval, total trial order, Q ceiling).
for a,b,n,c in [
 ('.87','1',16,'1.40'), ('.80','.87',16,'1.40'), ('.736','.80',16,'1.40'),
 ('.69','.736',16,'1.40'), ('.63','.69',16,'1.28'), ('.57','.63',16,'1.28'),
 ('.515','.57',18,'1.23'), ('.46','.515',20,'1.20'), ('.415','.46',20,'1.18'),
 ('.365','.415',22,'1.17'), ('.328','.365',24,'1.15')
]:
 Qcap=F(c);Qq=Xlin(0,c,2)
 assert Qcap==F('1.40') or (F('.371')*F(b)**2<F('.20') and F('1.10')+F('.371')*F(b)**2<Qcap)
 print('sigma interval',a,b,'N',n,'Q cap',c,flush=True)
 main(a,b,n)
print("Finite pointed cap curvature PASS")

