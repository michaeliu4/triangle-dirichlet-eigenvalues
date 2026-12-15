# Direct compression checks at the equilateral reference; prefix from triangle_angular_030_replay_v3.py.
# Python 3 + NumPy (object arrays of Python integers). No floating-point operations.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**256
def up(a,b=S):return (a+b-1)//b
def ab(v):return max(abs(int(v.min())),abs(int(v.max())))
class Ball:
 # All entries of the real matrix are enclosed by (v +/- e)/S.
 def __init__(self,v,e=0):
  self.v=np.asarray(v,dtype=object);self.e=int(e);self.m=ab(self.v)
 def __getitem__(self,s):return Ball(self.v[s],self.e)
 def tr(self):return Ball(self.v.swapaxes(-1,-2),self.e)
 def __neg__(self):return Ball(-self.v,self.e)
 def __add__(self,b):return Ball(self.v+b.v,self.e+b.e)
 def __sub__(self,b):return self+(-b)
 def mul(self,b,k=1):return up(k*(self.m*b.e+self.e*(b.m+b.e)))+1
 def __mul__(self,b):return Ball((self.v*b.v)//S,self.mul(b))
 def __matmul__(self,b):return Ball((self.v@b.v)//S,self.mul(b,self.v.shape[-1]))
 def fac(self,k,l=1):return Ball(self.v*k//l,up(self.e*abs(k),l)+(l!=1))
 def grad(self,j):
  n=len(self.v)-1
  if j==0:return self
  if j==3:return self.fac(n)
  x=self.v;v=0*x
  for i in range(n):
   v[i]+=(i+1)*x[i+1];v[i+1]-=(n-i)*x[i]
  return Ball(v,(n+2)*self.e).grad(j-1)
def plus(it):
 it=iter(it);a=next(it)
 for x in it:a=a+x
 return a
def put(a,b): # multiply arrays as homogeneous (cos,sin)-polynomials with matrix products
 if len(a.v)>len(b.v):
  return put(b.tr(),a.tr()).tr()
 n=len(a.v)+len(b.v)-1
 v=np.zeros((n,a.v.shape[-2],b.v.shape[-1]),dtype=object)
 for i in range(len(a.v)):v[i:i+len(b.v)]+=a.v[i]@b.v
 return Ball(v//S,a.mul(b,len(a.v)*a.v.shape[-1]))
def stack(p):
 return Ball(np.stack([x.v for x in p]),max(x.e for x in p))
def modes(N):
 a=[]
 for m in range(1,math.isqrt(N)+1):
  for n in range(1,m+1):
   h=m*m+m*n+n*n
   if h<=N:
    for o in range(1+(m!=n)):a.append((h,m,n,o))
 return sorted(a)
# pi enclosure from Machin's formula, alternating series, each sum to 100 terms
def atan(q):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(100))
p0=16*atan(5)-4*atan(239)
pi=int(p0*S)
# Center truncation paths below are bounded separately by small integer radii.
rt=lambda n,d=1:math.isqrt(n*S*S//d)
sqrt3=rt(3);h=S**3//pi**2
@functools.lru_cache(None)
def cs(k,l):
 if k==l==0:return S
 if k%3==0:return 0
 return (27*(-1)**abs(l)*h)//(k*k-9*l*l)
@functools.lru_cache(None)
def sn(k,l):
 if l==0:return 0
 if k==0:return 2*S*S//(pi*l)
 if k*k==9*l*l:return (-1)**(abs(l)+1)*S*S//(pi*l)
 return 27*l*[0,1,1,0,-1,-1][k%6]*sqrt3*h//(S*k*(9*l*l-k*k))
def mode(a):
 E,m,n,o=a
 p=-1 if o and (m-n)%3==2 else 1
 return [(k,l,d*p) for k,l,d in [(m-n,m+n,1),(-2*m-n,n,-(-1)**m),(m+2*n,m,-(-1)**n)]]
def full(N):
 L=modes(N);H=np.array([a[0] for a in L]);m=len(H)
 E=np.zeros((m,m),dtype=object)
 V,U,VV,VU,UU=[E.copy() for _ in range(5)]
 for i,a in enumerate(L):
  o=a[-1];M=mode(a)
  for j,b in enumerate(L):
   z=rt((2 if a[1]==a[2] else 4)*(2 if b[1]==b[2] else 4),9)
   v=u=vv=vu=uu=0
   for k,l,d in M:
    for t,s,e in mode(b):
     if o==b[-1]:
      x=cs(k-t,l-s);y=cs(k-t,l+s)
      r=(-1)**o*cs(k+t,l-s);w=(-1)**o*cs(k+t,l+s)
      q=d*e*(x-y+r-w)*(t*t-3*s*s)
      v+=q;vv+=q*(k*k-3*l*l);uu+=3*d*e*(x+y-r-w)*k*l*t*s
     else:
      q=d*e*(-1)**(1-o)*(sn(k-t,l-s)+sn(k-t,l+s)+(-1)**o*(sn(k+t,l-s)+sn(k+t,l+s)))*t*s
      u+=q;vu+=q*(k*k-3*l*l)
   V[i,j]=v*z//(16*S);VV[i,j]=vv*z//(64*S);UU[i,j]=uu*z//(16*S)
   U[i,j]=u*z*sqrt3//(8*S*S);VU[i,j]=vu*z*sqrt3//(32*S*S)
 # k<=54, l<=36; pi error <2/S, roots <1/S; each cs,sn error <10^6/S.
 # In each nine-term entry, factors <10^4, products of at most two such factors,
 # four trig products and normalizations; radius 10^22/S is ample.
 E=10**22
 W=Ball(np.stack([V,U]),E)
 D=Ball(np.concatenate([V,U],axis=1),E)
 G=Ball(np.block([[VV,VU],[VU.T,UU]]),E)-D.tr()@D
 return H,W,G

# Fixed triangular-compression controls. Congruence pivots use dyadic intervals.
def blk(rows):return Ball(np.block([[x.v for x in row] for row in rows]),max(x.e for row in rows for x in row))
def ldl(t):
 # Uniform-radius enclosure. At every step T=T^*, so the exact row is the adjoint of its first column.
 p=[]
 while True:
  v=int(t.v[0,0]);rad=t.e;d=abs(v)-rad
  assert d>0
  p.append((1 if v>0 else -1,d))
  if len(t.v)==1:break
  z=t[1:,0:1]; X=z@z.tr()
  y=X.v*S//v
  e=up(S*X.e+rad*(ab(y)+1),d)+1
  t=t[1:,1:]-Ball(y,e)
 return p
def dirs():
 H,W,G=full(21); assert tuple(H)==(3,7,7,12,13,13,19,19,21,21)
 for k,r in [(7,518),(3,777)]:
  m=H>k;n=int(sum(m));D=Ball(np.diag(H[m].astype(object)*S));I=Ball(np.eye(n,dtype=object)*S)
  l=len(H)
  for a,b in [(2*S,0),(sqrt3,S),(S,sqrt3)]:
   x=Ball(a,1).fac(1,2);y=Ball(b,1).fac(1,2)
   Y=(G[:l,:l]*x*x+(G[:l,l:]+G[l:,:l])*x*y+G[l:,l:]*y*y)[m][:,m]
   C=D+(W[0]*x+W[1]*y)[m][:,m]
   T=C.fac(r,1000); d=(1000-r)*27-1000*k
   A=-T-Y.fac(r*r,1000*d)
   R=blk([[A,T],[T,D.fac(1000-r,1000)-I.fac(k)]])
   P=ldl(R)
   assert [s for s,w in P]==[-1]*n+[1]*n and min(w for s,w in P)>S
   print('E',k,'minimum absolute pivot, units 0.001',1000*min(w for s,w in P)//S)
def low():
 H,W,G=full(91);V=W[0];l=len(H)
 for k,goal in [(3,860),(7,1790)]:
  m=H!=k;j=~m
  Q=V[m][:,j]
  Wt=Ball(np.array([S//abs(int(h)-k) for h in H[m]],dtype=object).reshape(-1,1),1)
  B=Q.tr()@(Q*Wt)+G[:l,:l][j][:,j].fac(1,92-k)
  # Scalar at 3, diagonal at 7 by parity.
  a=max(B.v.diagonal())+B.e
  assert a*10**6<goal**2*S
  print('B^2',k,'upper units 1e-6',up(a*10**6))
 v=V[0,1]
 assert (v.m+v.e)*1000<1574*S
 q=V[3:,:1]
 C=q.tr()@(q*Ball(np.array([S//(4*(int(h)-7)) for h in H[3:]],dtype=object).reshape(-1,1),1))+G[0,0].fac(1,4*(92-7))
 assert (C.m+C.e)*10000<21**2*S
 print('cross squared upper units 1e-6',up((C.m+C.e)*10**6))
if __name__=='__main__':
 if not __debug__: raise RuntimeError("enable assertions")
 dirs(); low()
 print("Equilateral compression bounds PASS")

