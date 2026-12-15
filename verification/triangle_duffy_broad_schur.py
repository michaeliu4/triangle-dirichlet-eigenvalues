# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**390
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
 # k<=60, l<=36; pi error <2/S, roots <1/S; each cs,sn error <10^6/S.
 # In each nine-term entry, factors <10^4, products of at most two such factors,
 # four trig products and normalizations; radius 10^22/S is ample.
 E=10**22
 W=Ball(np.stack([V,U]),E)
 D=Ball(np.concatenate([V,U],axis=1),E)
 G=Ball(np.block([[VV,VU],[VU.T,UU]]),E)-D.tr()@D
 return H,W,G

assert __debug__
NN=200
H,W,G=full(NN);V,U=W[0],W[1]
par=np.array([m[3] for m in modes(NN)])
def rat(x): return Ball([[int(round(float(q)*2**36))*(S//2**36)for q in row]for row in x])
def asreal(x):return (x.v/S).astype(float)
def checkPD(A):
 # Congruence proposed numerically, checked by exact dominance.
 n0=A.v.shape[0]
 R=rat(np.linalg.inv(np.linalg.cholesky(asreal(A))))
 test=R@A@R.tr()
 slack=min(2*test.v[j,j]-abs(test.v[j,:]).sum() for j in range(n0))-n0*test.e
 assert slack>S//2
 return slack/S


n=len(H); E=Ball(np.diag([int(q)*S for q in H]).astype(object));I=Ball(np.eye(n,dtype=object)*S)
V=-V
_,seed=np.linalg.eigh(asreal(E+V.fac(76,100)+U.fac(24,100)))
L=rat(seed[:,:3])
B=(L@L.tr()).fac(100)

def controls(N,q):
 f=[1,0,-F(48,100),0,F(243,1000),0]
 for j in range(N+1):
  def v(p):return sum(F(comb(j,k),comb(N,k))*F(7,10)**k*pk for k,pk in enumerate(p))*q
  yield v(f),v([0]+f[:-1])

def scale(A,r):return A.fac(r.numerator,r.denominator)
for q in [F(77,100),F(89,100)]:
 l=F(329,20)-F(25,2)*q
 for r,s in controls(8,q):
  y=F(math.isqrt(int((r*r+s*s)*10**10))+1,10**5)
  assert y**2>r*r+s*s and y<F(9,10)
  assert F(633,1000)<r<=F(89,100) and s<F(514,1000)
  assert r*r+s*s/F(76,100)**2<1
  k=F(227,1000)
  assert (k*(1-r)-F(1,80))*(k*(1+r)/3-F(1,30))>k*k*s*s/3
  C=scale(E,y)+scale(V,r)+scale(U,s)
  Y=scale(G[:n,:n],r*r)+scale(G[n:,n:],s*s)-scale(G[:n,n:]+G[n:,:n],r*s)
  gap=(1-y)*NN-l
  assert gap>0
  K=C+scale(Y,1/gap)
  X=rat(np.linalg.solve(asreal(K),asreal(C)))
  A=scale(E,1-y)-scale(I,l)+B+X.tr()@C+C@X-X.tr()@K@X
  checkPD(A)
print('Bernstein hull fourth-level PASS',flush=True)

