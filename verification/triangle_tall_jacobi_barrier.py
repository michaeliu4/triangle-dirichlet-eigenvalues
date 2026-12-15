# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**96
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
 def __matmul__(self,b):return Ball((idot(self.v,b.v))//S,self.mul(b,self.v.shape[-1]))
 def fac(self,k,l=1):return Ball(self.v*k//l,up(self.e*abs(k),l)+(l!=1))
assert __debug__
# Exact products in signed 26-bit limbs. Every inner sum fits signed int64.
def idot(a,b):
 k=a.shape[-1]
 assert k*2**52 < 2**63
 if min(a.shape[0],b.shape[1],k)<20:return a@b
 def limbs(x):
  ans=[]
  while ab(x)>=2**26:
   ans.append(np.ascontiguousarray(x%(2**26),np.int64));x=x//(2**26)
  ans.append(np.ascontiguousarray(x,np.int64))
  return ans
 X=limbs(a);Y=[v.T for v in limbs(b.T)]
 ans=np.zeros((a.shape[0],b.shape[1]),dtype=object)
 for i,u in enumerate(X):
  for j,v in enumerate(Y):
   ans+=(u@v).astype(object)*(2**(26*(i+j)))
 return ans
def real(A):return (A.v/S).astype(float)
def dyad(A):
 return Ball(np.array([int(round(x*2**44))*(S//2**44)for x in A.flat],dtype=object).reshape(A.shape))
def scalar(q):return Ball(np.array(int(q*S),dtype=object),1)
def times(q,V):return V.fac(q.numerator,q.denominator)
# pi enclosure from Machin's formula, alternating series, each sum to 100 terms
def atan(q):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(100))
p0=16*atan(5)-4*atan(239)
pi=int(p0*S)

k=Ball(np.array(9*S**3//(4*pi*pi),dtype=object),100)
k3=Ball(np.array(9*S**3//(4*pi*pi)*math.isqrt(3*S*S)//(3*S),dtype=object),100)


def curve(s,t):
 r=s-F('.396')*t*t
 return r,t*r
def polygon(s):
 def line(t):
  r,u=curve(s,t)
  x=s-3*F('.396')*t*t
  y=F('.792')*t
  return x,y,x*r+y*u
 T=F('.472')
 out=[curve(s,0)]
 for j in range(4):
  x,y,z=line(j*T/4)
  a,b,c=line((j+1)*T/4)
  out.append(((z*b-c*y)/(x*b-a*y),(x*c-a*z)/(x*b-a*y)))
 return out+[curve(s,T)]
K=24
ex=[(n,i)for n in range(K+1)for i in range(n+1)]
n=len(ex)
D=math.lcm(*range(1,2*K+2))
g=np.array([(n1+1)*(2*i+1)for n1,i in ex],dtype=object)
w=Ball(np.diag([int(n1*(n1+2))*S for n1,i in ex]).astype(object))
I=Ball(np.eye(n,dtype=object)*S)
P=np.zeros((n,K+1),dtype=object)
for h,(n1,i) in enumerate(ex):
 j=n1-i
 for a in range(j+1):
  for b in range(j-a+1):
   P[h,i+a+b]+=comb(j,a)*comb(j+2*i+1,j-a)*comb(j-a,b)*(-1)**(j-a-b)
M=np.array([[D//(i+j+1)for i in range(K+1)]for j in range(K+1)],dtype=object)
V=P@M@P.T
Dx=np.zeros((n,n),dtype=object);Dy=Dx.copy()
for h,(m,i) in enumerate(ex):
 for j,(l,r) in enumerate(ex):
  if m>l:
   Dx[h,j]=V[h,j]*(1-(-1)**(i+r))
   Dy[h,j]=(i==r)*2*D//(2*i+1)-V[h,j]*(1+(-1)**(i+r))
Z=np.array([[math.isqrt(a*b*S*S)for a in g]for b in g],dtype=object)
def prod(A,B):
 T=idot(A*g,B)
 return Ball(T*Z//D**2,1+up(ab(T),D**2))
Qxx,Qxy,Qyy=prod(Dx,Dx.T),prod(Dx,Dy.T),prod(Dy,Dy.T)
Qxy=Qxy+Qxy.tr()
Lxx,Lxy,Lyy=prod(Dx,Dx),prod(Dx,Dy).fac(2),prod(Dy,Dy)
def pencil(r,sig,c):
 a=times(1+r,k); b=times(-sig,k3); h=times((1-r)/3,k);W=times(c,w)
 Q=a*Qxx+b*Qxy+h*Qyy-W
 L=-(a*Lxx+b*Lxy+h*Lyy)-W
 return Q[1:,1:],L[1:,:],W

def cval(r,u):
 return F('.99')*4*F('.2279')*(1-r*r-u*u)/(4+2*r+F('3.465')*u)
def Gnum(r,u):
 c=cval(r,u)
 Q,L,W=pencil(r,u,c)
 q,l=real(Q),real(L)
 return real(W)+l.T@np.linalg.solve(q,l)

def vertex(s,r,u,odd=False):
 c=cval(r,u)
 assert u>=0 and r>=0 and F('3.465')**2>12
 assert 100*c*(4+2*r+F('3.465')*u)==99*4*F('.2279')*(1-r*r-u*u)
 if odd:ell=F('5.6')
 else:
  ell=F('4.81')-35*(s-F('.93'))
  assert r*r+u*u<F('.970')**2
  assert u*u<F('.85')**2*(1-r*r)
  assert F('.2279')*((1-r)-u*u/(1+r-F(1,18)/F('.2279')))/3>F(1,710)
 assert c*(K+1)*(K+3)>ell
 Q,L,W=pencil(r,u,c)
 G=W-times(ell,I)
 if odd:
  ii=np.array([i%2==1 for l,i in ex])
  G=G[ii,:][:,ii];L=L[:,ii]
 else:G=G+Penalty
 q,l=real(Q),real(L)
 U=np.linalg.inv(np.linalg.cholesky(real(G)+l.T@np.linalg.solve(q,l)))
 R=dyad(U)
 A=L@R.tr()
 T=dyad(np.linalg.solve(q,real(A)))
 Z=T.tr()@A
 B=R@G@R.tr()+Z+Z.tr()-T.tr()@(Q@T)
 len1=B.v.shape[0]
 m=min(2*B.v[j,j]-abs(B.v[j,:]).sum() for j in range(len1))-len1*B.e
 print(float(s),float(r),float(u),m/S,flush=True)
 assert 2*m>S
L0=dyad(np.linalg.eigh(Gnum(*curve(F('.946'),F('.245'))))[1][:,:3])
Penalty=(L0@L0.tr()).fac(100)
for s in [F('.93'),F('.962')]:
 for r,u in polygon(s):vertex(s,r,u)
for r in [F('.842'),F('.962')]:vertex(0,r,0,True)
print("PASS")

