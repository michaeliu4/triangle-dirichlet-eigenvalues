# Integer interval replay of the fixed equilateral moments in triangle_angular_030.md.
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
def conv(a,b,op):
 ix=sorted({i+j for i in a for j in b})
 return {n:plus(op(a[i],b[n-i]) for i in a if n-i in b) for n in ix}
def transpose(a):return {i:x.tr() for i,x in a.items()}
def core(res,E,d=9):
 H,W,G=res;Q=H!=E;P=~Q;m=P.sum()
 W=W.fac(3,10);D=abs(H[Q]-E)
 R=Ball(np.array([[rt(1,int(x))] for x in D],dtype=object),1)
 J=Ball(np.array([[int(np.sign(h-E))*S] for h in H[Q]],dtype=object))
 B=R*W[:,Q,:][:,:,P];A=W[:,P,:][:,:,P];C=R*W[:,Q,:][:,:,Q]*R.tr()
 Y={1:-J*B};K={1:A}
 for n in range(2,d+1):
  K[n]=put(B.tr(),Y[n-1])
  Y[n]=-J*(put(C,Y[n-1])-R*R*plus(put(Y[i],K[n-i]) for i in range(1,n)))
 K[d+1]=put(B.tr(),Y[d])
 Z=conv(Y,K,put)
 Z={k:-(R*R*v) for k,v in Z.items() if k>d};Z[d+1]=Z[d+1]+put(C,Y[d])
 x={k:R*v for k,v in Y.items()};u={k:R*v for k,v in x.items()}
 M=conv(transpose(x),x,put);F=conv(transpose(Y),Z,put)
 high={k:v[:,H[Q]>E,:] for k,v in u.items()};high[1]=high[1]+B[:,H[Q]>E,:].fac(1,6)
 T={}
 for k in range(d+1):
  v=np.zeros((k+1,len(H),m),dtype=object);e=0
  if k==0:v[0,P,:]=S*np.eye(m,dtype=object)
  else:v[:,Q,:]=x[k].v;e=x[k].e
  t=np.zeros((k+2,2*len(H),m),dtype=object)
  t[:-1,:len(H)]=v;t[1:,len(H):]=v
  T[k+1]=Ball(t,e).fac(3,10)
 GT={k:(G@v).fac(1,343-E) for k,v in T.items()}
 return {'t0':{1:T[1]},'trem':{i:t for i,t in T.items() if i>1},'p':Y,'u':u,'high':high,'M':M,'k':K,'F':F,'z':Z,'t':T,'gt':GT}
def inner(a,b):
 v=a.v.reshape(len(a.v),-1);w=b.v.reshape(len(b.v),-1)
 m=v@w.T
 x=np.zeros(len(v)+len(w)-1,dtype=object)
 for j in range(len(v)):x[j:j+len(w)]+=m[j]
 return Ball(x//S,a.mul(b,v.shape[1]*min(len(v),len(w))))
@functools.lru_cache(None)
def transform(n,j):
 # Chebyshev coefficients in c=cos(3 theta), scaled by 2^n.
 assert j%2==0
 v=[0]*(n//3+1)
 for a in range(j//2+1):
  k=n-j+2*a
  for b in range(k+1):
   h=abs(k-2*b)
   if h%3==0:v[h//3]+=(-1)**a*comb(j//2,a)*comb(k,b)*2**(n-k)
 return v
def cheb(a):
 n=len(a.v)-1
 vv=[0]*(n//3+1);ee=[0]*(n//3+1)
 for j in range(0,n+1,2):
  for i,t in enumerate(transform(n,j)):
   vv[i]+=t*a.v[j];ee[i]+=abs(t)*a.e
 return [(F(y,S*2**n),F(e,S*2**n)) for y,e in zip(vv,ee)]
def norm(a,j,b=None):
 grad=lambda t:{n:x.grad(j) for n,x in t.items()}
 f=conv(grad(a),grad(a if b is None else b),inner)
 p=[cheb(f[k]) for k in sorted(f)]
 # Upper envelope via Bernstein in z and absolute nonconstant Chebyshev coefficients.
 m=len(p)-1
 worst=F(0)
 for i in range(m+1):
  v=[F(0)]*len(p[-1]);e=F(0)
  for k in range(i+1):
   x=F(comb(i,k),comb(m,k))
   for j,(t,u) in enumerate(p[k]):v[j]+=x*t;e+=x*u
  worst=max(worst,v[0]+sum(map(abs,v[1:]))+e)
 return worst
def show(a,E):
 for key,b in a.items():
  if key=='gt':continue
  if key=='k' and E==7:
   for sign in [1,-1,0]:
    def pair(x):
     i=x[:,0,0];j=x[:,1,1];k=x[:,1,0];l=x[:,0,1]
     if sign==0:return (k-l).fac(1,2)
     return stack([i+j.fac(sign),k-l.fac(sign)]).tr().fac(1,2)
    c={j:pair(x) for j,x in b.items()}
    print(E,key,sign,[math.isqrt(int(norm(c,j)*10**18))+1 for j in range(4)])
  else:
   print(E,key,[math.isqrt(int(norm(b,j,{i:a['gt'][i] for i in b} if key in ('t','t0','trem') else None)*10**18))+1 for j in range(4)])

def scalar(c,d):
 k=c['k'];w=d['k']
 mid={j:(x[:,0,0]+x[:,1,1]).fac(1,2) for j,x in k.items()}
 M={j:mid[j]-w[j][:,0,0].fac(7,3) for j in k}
 D={j:-v[:,0,0] for j,v in w.items()}
 def tl(x):
  z=(x[:,0,0]-x[:,1,1]).fac(1,2)
  v=x.v.copy();v[:,0,0]=z.v;v[:,1,1]=-z.v
  return Ball(v,max(z.e,x.e))
 t={j:tl(x) for j,x in k.items()}
 inv=Ball(S**3*3200**2//(2*59049**2*h*h),10**6)
 G={j:value*inv for j,value in conv(t,transpose(t),inner).items()}
 def bounds(y,kind):
  low=3 if kind==2 else 2
  n=max(y)-low
  p=[]
  for i in range(low,max(y)+1):
   cf=cheb(y[i])
   if kind==2:
    # T'_k=sum_{j=k-1,k-3,...>=0} k*(2-[j=0])*T_j
    cf=[tuple(sum((1 if j==0 else 2)*k*cf[k][z] for k in range(j+1,len(cf),2)) for z in range(2)) for j in range(len(cf)-1)]
   p.append([(v*(i if kind==1 else 1)*F(10,3)**low,e*(i if kind==1 else 1)*F(10,3)**low) for v,e in cf])
  lo=F(100);hi=F(-100)
  for b in range(n+1):
   v=[F(0)]*len(p[-1]);e=F(0)
   for i in range(n+1):
    # Bernstein row b of z^i on [0,1]
    x=F(comb(b,i),comb(n,i)) if b>=i else F(0)
    for j,(r,s) in enumerate(p[i]):v[j]+=x*r;e+=x*s
   e+=sum(map(abs,v[1:]))
   hi=max(hi,v[0]+e);lo=min(lo,v[0]-e)
  return (math.floor(10**7*lo),math.ceil(10**7*hi))
 for name,x in [('M',M),('G',G),('d',D)]:print(name,[bounds(x,j) for j in range(3)])
if __name__=='__main__':
 r=full(342)
 print('Frobenius or scalar upper bounds in units 10^-9; columns identity, theta, theta^2, r*d/dr')
 a=core(r,7);b=core(r,3)
 show(a,7);show(b,3)
 print('Scalar normalized ranges in units 10^-7; columns value/r^2, radial/r, angular(c)/r^3')
 scalar(a,b)

