# Tilted tall sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**360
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
 # k<=54, l<=36; pi error <2/S, roots <1/S; each cs,sn error <10^6/S.
 # In each nine-term entry, factors <10^4, products of at most two such factors,
 # four trig products and normalizations; radius 10^22/S is ample.
 E=10**22
 W=Ball(np.stack([V,U]),E)
 D=Ball(np.concatenate([V,U],axis=1),E)
 G=Ball(np.block([[VV,VU],[VU.T,UU]]),E)-D.tr()@D
 return H,W,G

assert __debug__
NN=144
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

# Enclose fifth level by the same constrained space at six vertices.
n=len(H); E=Ball(np.diag([int(q)*S for q in H]).astype(object))
I=Ball(np.eye(n,dtype=object)*S)
_,seed=np.linalg.eigh(asreal(E+V.fac(72,100)+U.fac(21,100)))
L=rat(seed[:,:4])

B=(L@L.tr()).fac(20)

for rr,sh,aa in [(64,0,65),(64,31,72),(72,34,80),(75,27,80),(78,11,79),(78,0,79)]:
 C=E.fac(aa,100)+V.fac(rr,100)+U.fac(sh,100)
 Pair=Ball(np.vstack([I.fac(rr,100).v,I.fac(sh,100).v]),1)
 Y=Pair.tr()@G@Pair
 l=16000-100*rr-22*sh
 K=C+Y.fac(1000,(100-aa)*NN*10-l)
 X=rat(np.linalg.solve(asreal(K),asreal(C)))
 Fmat=E.fac(100-aa,100)-I.fac(l,1000)+B+X.tr()@C+C@X-X.tr()@K@X
 print(rr,sh,l,checkPD(Fmat),flush=True)


def bj(k,a,b,mapped):
 out=[0]*(k+1)
 for j in range(k+1):
  for r in range(k-j+1):
   v=comb(k+a,j)*comb(k+b,k-j)*comb(k-j,r)*(-1)**(k-j-r)
   if mapped:out[r+j]+=v
   else:
    for l in range(j+1):out[r+l]+=v*comb(j,l)
 return out
def monflux(i,j,k,l,form,den):
 if (i+k)%2:return 0
 a=i+k+1; b=i+k+j+l+4
 if form=='x':
  d=(i+1)*(k+1)*b
  return 2*(den//(d*(i+k+3))-(i%2)*(den//(d*(i+2)*(k+2))))
 return 2*den//(a*(b-2))
def bubble(N,form='x'):
 ex=[(i,k-i) for k in range(N+4)for i in range(k+1)]
 m=len(ex); pos={q:i for i,q in enumerate(ex)}
 ns=(N+1)*(N+2)//2
 P=np.zeros((ns,m),dtype=object)
 for row,(i,j) in enumerate(ex[:ns]):
  for a,u in enumerate(bj(i,2,2,False)):
   for b,v in enumerate(bj(j,2,2*i+5,True)):
    for d,e,z in [(0,2,1),(2,0,-1),(0,3,-1),(2,1,1)]:
     P[row,pos[a+d,i-a+b+e]]+=z*u*v
 def deriv(r,s,l):
  L=np.zeros_like(P)
  for a,(i,j) in enumerate(ex):
   if i>=r and j>=s:L[:,pos[i-r,j-s]]=P[:,a]*(l*math.perm(i,r)*math.perm(j,s))
  return L
 ops=[deriv(2,0,-1),deriv(0,2,-1),deriv(1,1,2)]
 R=math.lcm(*range(1,2*N+12))
 def W(t,q):return np.array([[monflux(i,j,k,l,t,q)for k,l in ex] for i,j in ex],dtype=object)
 M=W('-',R**2)
 D=P@M@P.T;d=D.diagonal()
 assert np.all(d>0) and np.array_equal(D,np.diag(d))
 K=[A@M@P.T for A in ops]
 for J in K:assert np.array_equal(J,J.T)
 # Normalized bubble shape matrices as Ball; output order is mass, -dxx, -dyy, +2dxy.
 w=np.array([math.isqrt((R*S)**2//g) for g in d],dtype=object)
 B=[Ball(Q*w[:,None],ab(Q)+1)for Q in [P]+ops]
 w2=np.array([[math.isqrt(S*S//(u*v))for u in d]for v in d],dtype=object)
 H=[Ball(Q*w2,ab(Q)+1) for Q in K]
 # Exact vector primitive correction by curls
 pot=[(i,k-i) for k in range(1,N+6) for i in range(k+1)]
 vec=[(i,k-i) for k in range(N+5) for i in range(k+1)]
 idx={q:i for i,q in enumerate(vec)}
 X=np.zeros((len(pot),len(vec)),dtype=object)
 Y=X.copy()
 for row,(i,j) in enumerate(pot):
  for a,u in enumerate(bj(i,0,0,False)):
   for b,v in enumerate(bj(j,0,2*i+1,True)):
    t=i-a+b
    if t:X[row,idx[a,t-1]]+=t*u*v
    if a:Y[row,idx[a-1,t]]-=a*u*v
 G=np.array([[monflux(i,j,k,l,'-',R**2) for k,l in vec] for i,j in vec],dtype=object)
 M=(X@G@X.T+8*Y@G@Y.T)
 J=Ball(M*S//R**2,1)
 E=np.rint(np.linalg.inv((M/R**2).astype(float))*2**105).astype(object)
 E=Ball(np.array([int(q)*(S//2**105) for q in E.flat],dtype=object).reshape(E.shape))
 for _ in range(4):E=E.fac(2)-E@J@E
 Z=np.zeros((len(ex),len(vec)),dtype=object)
 for row,(i,j) in enumerate(ex):Z[row,idx[i+1,j]]=R//(i+1)
 F=Ball((Z@G@Z.T)*S//R**4,1)
 T=Ball((Z@G@X.T)*S//R**3,1)
 t=Ball((T@E).v)
 t.v[(np.array([i for i,j in ex])[:,None]+np.array([i for i,j in pot])[None,:])%2==0]=0
 Wf=F-T@t.tr()-t@T.tr()+t@J@t.tr()

 parity=np.array([i%2 for i,j in ex[:ns]])
 return parity,B,H,Wf

Bdeg=16
assert __debug__
par,Braw,Hraw,Wf=bubble(Bdeg,'x')
n=len(par)
kk=Ball(np.array(9*S**3//(4*pi*pi),dtype=object),100)
ks=Ball(np.array((9*S**3//(4*pi*pi))*sqrt3//(3*S),dtype=object),100)
def hvu(A,B,C):
 X=kk*A; Y=(kk*B).fac(1,3);return X+Y,X-Y,ks*C
H,V,U=hvu(*Hraw)
Emb,*_=Braw
Hm,Vm,Um=hvu(*Braw[1:])

from numpy.linalg import eigh
J,L=9,9

def asreal(x):return (x.v/S).astype(float)
Hn,Vn,Un=[asreal(a) for a in (H,V,U)]
Gram=np.eye(n)
_,center=eigh(Hn+.72*Vn);center[:,[2,3]]=center[:,[3,2]]
def sample(r,v):
 sig=r*np.sqrt(v/3)
 A=Hn+r*Vn+sig*Un
 vals,Z=eigh(A)
 L=Z[:,2:4]
 a,s,b=np.linalg.svd(L.T@center[:,2:4]); Q=a@b
 Z[:,2:4]=L@Q
 H=Q.T@np.diag(vals[2:4])@Q
 vals[2:4]=np.diag(H)
 rows=[]
 for i,a in enumerate(vals[:4]):
  l=Z[:,i]*np.sign(center[:,i]@Gram@Z[:,i])
  p=l*(par==(i==2));q=l*(par!=(i==2))/sig
  rows.extend([*p,*q,a])
 rows.append(H[0,1]/sig)
 return rows
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def prop(J,K):
 rs=(.74+.04*nodes(J));vs=2/(3*2)*(1+nodes(K))
 B=np.array([[sample(r-.09*v,v)for v in vs]for r in rs])
 return np.einsum('ijk,mi,nj->mnk',B,np.linalg.inv(pv(J)),np.linalg.inv(pv(K)),optimize=True)

def cols():
 data=prop(J,L)
 for j in range(4):
  vals=data[:,:,j*(2*n+1):(j+1)*(2*n+1)]
  def roundit(x):
   c=np.array([int(round(float(y)*2**42))*(S//2**42) for y in x.flat],dtype=object)
   return Ball(c.reshape(x.shape))
  p=roundit(vals[:,:,:n]);q=roundit(vals[:,:,n:2*n]);a=roundit(vals[:,:,2*n:2*n+1])
  p.v[:,:,par!=(j==2)]=0;q.v[:,:,par==(j==2)]=0
  yield p,q,a
 yield roundit(data[:,:,-1:])
def bsize(x):return x.v.shape
def apply(t,M):
 m,l,d=bsize(t)
 z=Ball(t.v.reshape(-1,d),t.e)@M
 return Ball(z.v.reshape(m,l,-1),z.e)
def add(*L):
 a,b=[max(bsize(x)[j] for x in L) for j in [0,1]]
 v=np.zeros((a,b,bsize(L[0])[2]),dtype=object)
 for x in L:v[:len(x.v),:bsize(x)[1]]+=x.v
 return Ball(v,sum(x.e for x in L))
def mul(a,b):
 m,l,d=bsize(a);n,k,Q=bsize(b)
 assert d==1
 u=np.zeros((m+n-1,l+k-1,Q),dtype=object)
 for i,j in np.ndindex(m,l):
  if a.v[i,j,0]:u[i:i+n,j:j+k]+=a.v[i,j,0]*b.v
 return Ball(u//S,a.mul(b,min(m,n)*min(l,k)))
def dot(a,b):
 m,l,d=bsize(a);n,k,Q=bsize(b)
 v=Ball(a.v.reshape(-1,d),a.e)@Ball(b.v.reshape(-1,Q).T,b.e)
 w=v.v.reshape(m,l,n,k)
 u=np.zeros((m+n-1,l+k-1,1),dtype=object)
 for i,j in np.ndindex(m,l):u[i:i+n,j:j+k,0]+=w[i,j]
 return Ball(u,v.e*min(m,n)*min(l,k))
def dx(a):
 m,l,_=bsize(a)
 return Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None]*25,a.e*(m-1)*25)
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None]*2,a.e*(l-1)*2).fac(3,2)
def const(c,d=1):return Ball([[[c*S//d]]],1)
r=Ball([[[37*S//50]],[[S//25]]],1)
w=Ball([[[S//2],[S//2]]]).fac(2,3)
r=add(r,-w.fac(9,100))
r2=mul(r,r).fac(1,3)
z=mul(w,r2)
@functools.lru_cache(None)
def bern(n):
 a=[[sum((-1)**(k-i)*comb(j,i)*comb(n-j,k-i)for i in range(k+1))*S//comb(n,k)for k in range(n+1)]for j in range(n+1)]
 return Ball(a,1)
def controls(X):
 m,l,d=bsize(X)
 q=bern(m-1)@Ball(X.v.reshape(m,-1),X.e)
 t=bern(l-1)@Ball(q.v.reshape(m,l,d).swapaxes(0,1).reshape(l,-1),q.e)
 return Ball(t.v.reshape(l,m,d).swapaxes(0,1),t.e)
def sup(x):return x.m+x.e
def cap(x,k):
 q=controls(x)
 
def pos(x):
 q=controls(x)
 print("sl", (min(q.v.flat)-q.e)/S)
# Derivative controls via adjacent differences. Row tests by convexity.
def estimate(X,M,energy):
 m,l,d=bsize(X)
 a=controls(X);b=apply(a,M) if M is not None else a
 def bd(u,v):
  p=u*v
  n=(p.v.sum(axis=-1)).max()+d*p.e
  return F(n,S)*F(energy)
 def dd(t,k):
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(25 if k==0 else 3),2)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]
def norm(Q,flux,odd=False):
 if not flux:return estimate(Q,None,1)
 idx=np.array([i%2==odd for k in range(Bdeg+4)for i in range(k+1)])
 return estimate(Q[:,:,idx],Wf[idx,:][:,idx],F(10))


def res(p,q,a,h,v,u,e=None):
 t=apply(p,e) if e is not None else p
 return add(apply(p,h),mul(r,apply(p,v)),-mul(a,t),mul(z,apply(q,u)))
def opposite(p,q,a,h,v,u,e=None):
 t=apply(q,e) if e is not None else q
 return add(apply(q,h),mul(r,apply(q,v)),-mul(a,t),apply(p,u))
def limits(name,m):
 a={'p':(1.01,2.73,.212),'q':(.84,2.14,.15),'P':(.00077,.0115,.00153),'Q':(.00225,.0307,.00683)}
 b={'p':(1.01,3.81,.40),'q':(1.21,11.65,.49),'P':(.00211,.0244,.0041),'Q':(.00616,.0635,.0181)}
 c={'p':(1.01,3.81,.40),'q':(.86,4.03,.49),'P':(.00095,.0127,.0020),'Q':(.0028,.034,.0099)}
 print(name,[round(math.sqrt(x),9)for x in m],flush=True)
 for x,y in zip(m,([a,a,b,c][i])[name]):assert x<F(str(y))**2
def bounds(L,R):
 for v,q in zip(L,R,strict=True):assert F(sup(controls(v)),S)<F(str(q))

W=list(cols()); c=W[-1]
def diag(name,x):
 q=controls(x); print(name,round((q.v.min()-q.e)/S,9),round((q.v.max()+q.e)/S,9),flush=True)
def diff(a,b):return add(a,-b)
arr=[]
diag('c',c);diag('cr',dx(c));diag('cw',dw(c))
for i,(p,q,a) in enumerate(W[:-1]):
 R=res(p,q,a,H,V,U)
 T=opposite(p,q,a,H,V,U)
 P=res(p,q,a,Hm,Vm,Um,Emb)
 Q=opposite(p,q,a,Hm,Vm,Um,Emb)
 if i>1:
  g,h,b=W[5-i]; v=mul(mul(z,c),h); t=mul(c,g)
  R=diff(R,v);T=diff(T,t)
  P=diff(P,apply(v,Emb));Q=diff(Q,apply(t,Emb))
  G=add(dot(h,R),dot(g,T))
  M=add(dot(h,p),dot(g,q))
  bounds([G,dx(G),dw(G),M,dx(M),dw(M)],[8e-8,.000046,3.5e-7,2.3e-7,.000074,.0000021])
  print('offdiag',i,[round(sup(controls(k))/S,9) for k in [G,dx(G),dw(G),M,dx(M),dw(M)]],flush=True)
 g=add(dot(p,R),mul(z,dot(q,T)))
 t=add(dot(p,p),mul(z,dot(q,q)),-const(1))
 arr.append(a)
 limits('p',norm(p,False));limits('q',norm(q,False))
 limits('P',norm(P,True,i==2));limits('Q',norm(Q,True,i!=2))
 bounds([g,dx(g),dw(g),t,dx(t),dw(t)],[1e-9,1e-8,1e-9,1e-9,5e-8,1e-9] if i<2 else [2.5e-8,.000015,1.1e-7,2.3e-7,.000086,8.6e-7])
 print('mass etc',i,[round(sup(controls(k))/S,9) for k in [g,dx(g),dw(g),t,dx(t),dw(t)]],flush=True)
 for name,l in [('a',a),('ar',dx(a)),('aw',dw(a))]:diag(name,l)

a,b,p,q=arr
def prd(a,*Y):
 for k in Y:a=mul(a,k)
 return a
def row(a,b,der):return diff(mul(der(a),b),mul(a,der(b)))
t=add(p,q).fac(1,2); h=diff(p,q).fac(1,2)
d=add(mul(h,h),prd(z,c,c))
den=prd(a,b,r2)
def det(u,scale=1):
 D=add(mul(row(b,a,dx),dw(u)),-mul(row(b,a,dw),dx(u)))
 return add(D,-mul(u,diff(mul(dx(b),dw(a)),mul(dw(b),dx(a)))).fac(scale))
def pos(x):
 q=controls(x)
 assert min(q.v.flat)>q.e, (min(q.v.flat)-q.e)/S
def gt(x,q):pos(diff(x,const(q,1000)))
def lt(x,q):pos(diff(const(q,1000),x))
def rcap(x,y,q):
 pos(diff(y.fac(q,1000),x))
 pos(add(y.fac(q,1000),x))
def cap(x,k):
 q=controls(x)
 assert F(sup(q),S)<F(str(k)),(sup(q)/S,k)

for var,lower,upper in [(a,2410,2570),(b,4130,4660),(t,6590,7260),(p,6230,7300),(q,6230,7300)]:
 gt(var,lower);lt(var,upper)
for var,lim in [(c,1.78),(dx(c),4.07),(dw(c),.252),(dx(p),6.8),(dx(q),13.01),(dw(p),.49),(dw(q),.27),(dx(a),2.21),(dx(b),7.14),(dw(a),.026),(dw(b),.142),(dx(d),4.22)]:cap(var,lim)
lt(d,391)
for X,Y,f in [(dx(a),a,920),(dx(b),b,1730),(dw(a),mul(a,r2),80),(dw(b),mul(b,r2),170),(row(b,a,dx),mul(a,b),820),(row(b,a,dw),den,130),(dw(d),r2,2450),(det(t),den,332)]:rcap(X,Y,f)
pos(add(-row(b,a,dx),-mul(a,b).fac(55,100)))
o=controls(add(-row(b,a,dw),-den.fac(2,100)))[-1,:,:]
assert o.v.min()>o.e
o=controls(add(a.fac(174,100),-b,-const(1,10000)))[-1,0,:]
assert o.v.min()>o.e
pos(diff(-det(d,2),den.fac(81,100)))
def gap(u):
 pos(u);pos(diff(mul(u,u),d))
gap(add(t,-b.fac(132,100),-const(4,100)))
gap(diff(t,const(595,100)))
l=add(const(16),-r.fac(10),-r.fac(4,10),-mul(r,w).fac(101,100))
gt(l,7880)
gap(add(l.fac(10,11),-t))
print('Tilted comparison PASS')

