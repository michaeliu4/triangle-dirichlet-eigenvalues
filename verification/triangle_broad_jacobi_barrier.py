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
 X=limbs(a);Y=limbs(b)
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

def curve(t):
 f=1-F(48,100)*t*t+F(243,1000)*t**4
 return f,t*f
def polygon():
 poly=[(F(1),F(0)),(F(1),F('.101')),(F('.964'),F('.288')),
       (F('.908'),F('.427')),(F('.83415'),F('.56')),curve(F('.7'))]
 x=[1,0,F('-.48'),0,F('.243'),0];y=[0]+x[:-1]
 for i,(a,b) in enumerate(poly):
  c,d=poly[(i+1)%len(poly)]
  def cross(e,f):return (c-a)*(f-b)-(d-b)*(e-a)
  assert all(cross(*p)>=0 for p in poly)
  z=[cross(1,0)]+[(c-a)*y[j]-(d-b)*x[j]for j in range(1,6)]
  # Purely scalar hull check: fifth degree Bernstein controls.
  h=F(7,160)
  for l in range(16):
   q=[sum(z[j]*comb(j,i)*(l*h)**(j-i)*h**i for j in range(i,6))for i in range(6)]
   for l1 in range(6):
    assert sum(q[i]*F(comb(l1,i),comb(5,i))for i in range(l1+1))>=0
 return poly
poly=polygon()
K=25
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
 a=times(1-r,k); b=times(-sig,k3); h=times((1+r)/3,k);W=times(c,w)
 Q=a*Qxx+b*Qxy+h*Qyy-W
 L=-(a*Lxx+b*Lxy+h*Lyy)-W
 return Q[1:,1:],L[1:,:],W
def seed():
 a,b=curve(F(48,100))
 Q,L,W=pencil(F('.95')*a,F('.95')*b,F('.010'))
 q,l=real(Q),real(L)
 e,A=np.linalg.eigh(real(W)+l.T@np.linalg.solve(q,l))
 print("seed",e[:5],flush=True)
 return dyad(A[:,:3])
def vertex(s,a,b):
 r=s*a;sig=s*b
 c=F('.014')if s==F('.93')else F('.0074')
 ell=F('26.9')-24*s
 assert sig*sig<3*r*r and F('.2279')*(1-r-sig*sig/(1+r))>c
 assert c*(K+1)*(K+3)>ell
 Q,L,W=pencil(r,sig,c)
 G=W-times(ell,I)+Penalty
 q,l=real(Q),real(L)
 U=np.linalg.inv(np.linalg.cholesky(real(G)+l.T@np.linalg.solve(q,l)))
 R=dyad(U)
 A=L@R.tr()
 T=dyad(np.linalg.solve(q,real(A)))
 Z=T.tr()@A
 B=R@G@R.tr()+Z+Z.tr()-T.tr()@(Q@T)
 m=min(2*B.v[j,j]-abs(B.v[j,:]).sum() for j in range(n))-n*B.e
 print(float(s),float(a),float(b),m/S,flush=True)
 assert 2*m>S
L0=seed()
Penalty=(L0@L0.tr()).fac(100)
for s in [F('.93'),F('.962')]:
 for a,b in poly:vertex(s,a,b)
print("PASS")
