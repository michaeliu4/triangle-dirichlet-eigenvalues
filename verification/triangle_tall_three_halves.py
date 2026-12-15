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
 # k<=72, l<=42; pi error <2/S, roots <1/S; each cs,sn error <10^6/S.
 # In each nine-term entry, factors <10^4, products of at most two such factors,
 # four trig products and normalizations; radius 10^22/S is ample.
 E=10**22
 W=Ball(np.stack([V,U]),E)
 D=Ball(np.concatenate([V,U],axis=1),E)
 G=Ball(np.block([[VV,VU],[VU.T,UU]]),E)-D.tr()@D
 return H,W,G

assert __debug__
NN=300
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

_,seed=np.linalg.eigh(asreal(E+V.fac(88,100)+U.fac(22,100)))
L=rat(seed[:,:3]);B=(L@L.tr()).fac(150)
def vertex(r,s,l,onlyodd=False):
  D=3*10**13
  assert all((a*D).denominator==1 for a in [r,s,l])
  r,s,l=[int(D*a) for a in [r,s,l]]
  y=math.isqrt(r*r+s*s)+1
  assert y*y>r*r+s*s and y<D
  C=E.fac(y,D)+V.fac(r,D)+U.fac(s,D)
  Pair=Ball(np.vstack([I.fac(r,D).v,I.fac(s,D).v]),1)
  Y=Pair.tr()@G@Pair
  gap=(D-y)*NN-l
  assert gap>0
  K=C+Y.fac(D,gap)
  X=rat(np.linalg.solve(asreal(K),asreal(C)))
  Fmat=E.fac(D-y,D)-I.fac(l,D)+X.tr()@C+C@X-X.tr()@K@X
  if onlyodd: M=Fmat[par==1,:][:,par==1]
  else: M=Fmat+B
  print("penalty",r,s,l,checkPD(M),flush=True)

t=F(472,1000)
for u in [F(88,100),F(93,100)]:
 for j in range(7):
  r=u-F(396,1000)*t*t*F(comb(j,2),15)
  sig=u*t*F(j,6)-F(396,1000)*t**3*F(comb(j,3),20)
  assert r*r+sig*sig<F(939,1000)**2
  assert sig*sig<F(75,100)**2*(1-r*r)
  k=F(2279,10000)
  assert (1+r-k**(-1)/10)*(1-r-3*k**(-1)/320)>sig*sig
  vertex(r,sig,F(59,10)-29*(u-F(88,100)))
for r in [F(792,1000),F(93,100)]:
 vertex(r,F(0),F(605,100),True)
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
 R=math.lcm(*range(1,2*N+14))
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
 M=(X@G@X.T+32*Y@G@Y.T)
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

 ANIS=32
 # Exact order-two tensor flux via symmetrized curls of tangent fields
 vec=[(i,k-i) for k in range(N+6) for i in range(k+1)]
 idx={q:i for i,q in enumerate(vec)}
 G=np.array([[monflux(i,j,k,l,'-',R**2) for k,l in vec] for i,j in vec],dtype=object)
 Jf=np.zeros((len(ex),len(ex)),dtype=object); er=0
 for par in [0,1]:
  pot=[(z,i,k-i) for z in range(3) for k in range(N+5)for i in range(k+1) if (i+(z==1))%2==par and (z!=0 or k==i)]
  X=np.zeros((len(pot),len(vec)),dtype=object)
  Y=X.copy(); W=X.copy()
  for row,(z,i,j) in enumerate(pot):
   for a,u in enumerate(bj(i,0,0,False)):
    for b,v in enumerate(bj(j,0,2*i+1,True)):
     t=i-a+b
     for g,h,l1,l2 in [
      [(0,2,1,0),(2,0,-1,0)],
      [(1,0,1,0),(1,1,-1,0),(0,1,0,1),(0,2,0,-1)],
      [(0,1,1,0),(0,2,-1,0),(1,0,0,1),(1,1,0,-1)]][z]:
      x=a+g;y=t+h
      if y:
       X[row,idx[x,y-1]]+=y*u*v*l1;W[row,idx[x,y-1]]+=y*u*v*l2
      if x:
       Y[row,idx[x-1,y]]-=x*u*v*l2;W[row,idx[x-1,y]]-=x*u*v*l1
  xx=[i for i,(a,b) in enumerate(vec)if a%2==par]
  ww=[i for i,(a,b) in enumerate(vec)if a%2!=par]
  X,Y,W=X[:,xx],Y[:,xx],W[:,ww]
  Gx,Gw=G[xx,:][:,xx],G[ww,:][:,ww]
  M=2*X@Gx@X.T+2*ANIS**2*Y@Gx@Y.T+ANIS*W@Gw@W.T
  J=Ball(M*S//(2*R**2),1)
  E=np.rint(np.linalg.inv((M/(2*R**2)).astype(float))*2**105).astype(object)
  E=Ball(np.array([int(q)*(S//2**105) for q in E.flat],dtype=object).reshape(E.shape))
  for _ in range(4):E=E.fac(2)-E@J@E
  ii=[row for row,(i,j) in enumerate(ex) if i%2==par]
  Z=np.zeros((len(ii),len(vec)),dtype=object)
  for row,b in enumerate(ii):
   i,j=ex[b]; c=R**2//((i+1)*(i+2))
   Z[row,idx[i+2,j]]=c
   Z[row,idx[par,i+j+2-par]]=-c
  Z=Z[:,xx]
  F=Ball((Z@Gx@Z.T)*S//R**6,1)
  T=Ball((Z@Gx@X.T)*S//R**4,1)
  t=Ball((T@E).v)
  L=F-T@t.tr()-t@T.tr()+t@J@t.tr()
  Jf[np.ix_(ii,ii)]=L.v;er=max(er,L.e)
 Tf=Ball(Jf,er)


 parity=np.array([i%2 for i,j in ex[:ns]])
 return parity,B,H,Wf,Tf

Bdeg=16
assert __debug__
par,Braw,Hraw,Wf,Tf=bubble(Bdeg,'x')
n=len(par)
kk=Ball(np.array(9*S**3//(4*pi*pi),dtype=object),100)
ks=Ball(np.array((9*S**3//(4*pi*pi))*sqrt3//(3*S),dtype=object),100)
def hvu(A,B,C):
 X=kk*A; Y=(kk*B).fac(1,3);return X+Y,X-Y,ks*C
H,V,U=hvu(*Hraw)
Emb,*_=Braw
Hm,Vm,Um=hvu(*Braw[1:])

from numpy.linalg import eigh
J,L=10,12
Hn,Vn,Un=[asreal(a) for a in (H,V,U)]
Gram=np.eye(n)
_,center=eigh(Hn+.905*Vn)
def sample(r,v):
 r=r-.132*v
 sig=r*np.sqrt(v/3)
 A=Hn+r*Vn+sig*Un
 vals,Z=eigh(A)
 rows=[]
 for i,a in enumerate(vals[:3]):
  l=Z[:,i]*np.sign(center[:,i]@Gram@Z[:,i])
  p=l*(par==0);q=l*(par==1)/sig
  rows.extend([*p,*q,a])
 return rows
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def prop(J,K):
 rs=(.905+.025*nodes(J));vs=(1+nodes(K))/3
 B=np.array([[sample(r,v)for v in vs]for r in rs])
 return np.einsum('ijk,mi,nj->mnk',B,np.linalg.inv(pv(J)),np.linalg.inv(pv(K)),optimize=True)

def cols():
 data=prop(J,L)
 for j in range(3):
  vals=data[:,:,j*(2*n+1):(j+1)*(2*n+1)]
  def roundit(x):
   c=np.array([int(round(float(y)*2**42))*(S//2**42) for y in x.flat],dtype=object)
   return Ball(c.reshape(x.shape))
  p=roundit(vals[:,:,:n]);q=roundit(vals[:,:,n:2*n]);a=roundit(vals[:,:,2*n:2*n+1])
  p.v[:,:,par==1]=0;q.v[:,:,par==0]=0
  yield p,q,a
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
 return Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(40)
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(3)
def const(c,d=1):return Ball([[[c*S//d]]],1)
s=Ball([[[905*S//1000]],[[25*S//1000]]],1)
w=Ball([[[S//3],[S//3]]],1)
r=add(s,-w.fac(33,250))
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
 assert F(sup(q),S)<F(str(k)),(sup(q)/S,k)
def pos(x):
 q=controls(x)
 assert min(q.v.flat)>q.e,(min(q.v.flat)-q.e)/S
# Derivative controls via adjacent differences. Row tests by convexity.
def estimate(X,M,energy):
 m,l,d=bsize(X)
 a=controls(X);b=apply(a,M) if M is not None else a
 def bd(u,v):
  p=u*v
  n=(p.v.sum(axis=-1)).max()+d*p.e
  return F(n,S)*F(energy)
 def dd(t,k):
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(40 if k==0 else 3),2)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]
def norm(Q,flux,odd=False):
 if not flux:return estimate(Q,None,1)
 idx=np.array([i%2==odd for k in range(Bdeg+4)for i in range(k+1)])
 if flux==2:return estimate(Q[:,:,idx],Tf[idx,:][:,idx],F(100))
 return estimate(Q[:,:,idx],Wf[idx,:][:,idx],F(10))


def res(p,q,a,h,v,u,e=None):
 t=apply(p,e) if e is not None else p
 return add(apply(p,h),mul(r,apply(p,v)),-mul(a,t),mul(z,apply(q,u)))
def opposite(p,q,a,h,v,u,e=None):
 t=apply(q,e) if e is not None else q
 return add(apply(q,h),mul(r,apply(q,v)),-mul(a,t),apply(p,u))

def show(name,m,i):
 limits=[
 {'p':(1.01,4.64,.43),'q':(.58,5.2,.47),'P':(.0071,.13,.019),'Q':(.0178,.325,.092),'h':(.00057,),'k':(.00146,)},
 {'p':(1.01,9.1,.64),'q':(.99,10.3,.76),'P':(.0058,.106,.022),'Q':(.0152,.285,.093),'h':(.00047,),'k':(.00128,)},
 {'p':(1.01,13.1,.77),'q':(1.4,18,1.02),'P':(.0031,.116,.025),'Q':(.0104,.33,.08),'h':(.00037,),'k':(.00099,)}][i]
 print(name,[round(math.sqrt(x),9)for x in m],flush=True)
 for v,k in zip(m,limits[name]):assert v<F(str(k))**2
arr=[]
for i,(p,q,a) in enumerate(cols()):
 R=res(p,q,a,H,V,U)
 T=opposite(p,q,a,H,V,U)
 P=res(p,q,a,Hm,Vm,Um,Emb)
 Q=opposite(p,q,a,Hm,Vm,Um,Emb)
 g=add(dot(p,R),mul(z,dot(q,T)))
 t=add(dot(p,p),mul(z,dot(q,q)),-const(1))
 arr.append(a)
 show('p',norm(p,False),i);show('q',norm(q,False),i)
 show('P',norm(P,True,False),i);show('Q',norm(Q,True,True),i)

 show("h",norm(P,2,False),i);show("k",norm(Q,2,True),i)
 print('mass etc',i,[round(sup(controls(k))/S,10) for k in [g,dx(g),dw(g),t,dx(a),dw(a)]],flush=True)

 lim=[1e-8,1e-6,1e-6,2e-7]+[[4.55,.15],[12.2,.32],[21,.45]][i]
 for x,k in zip([g,dx(g),dw(g),t,dx(a),dw(a)],lim):cap(x,k)
 lo,hi=[(197,223),(293,356),(394,496)][i]
 pos(add(a,-const(lo,100)));pos(add(const(hi,100),-a))
 d=controls(a)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)

low=add(const(59,10),add(const(88,100),-s).fac(29))
a,b,c=arr
pos(add(low.fac(11),-c.fac(12)))
pos(add(add(b,-const(3,100)).fac(23),-a.fac(33)))
pos(add(add(c,-const(3,100)).fac(34),-b.fac(44)))
pos(add(c,-b,-const(9,10)));pos(add(b,-a,-const(9,10)))

d=const(0)
for i,a in enumerate(arr):
 b,c=arr[i-2],arr[i-1]
 d=add(d,mul(a,add(mul(dx(b),dw(c)),-mul(dx(c),dw(b)))))
den=mul(arr[0],mul(arr[1],arr[2]))

pos(add(d,-den.fac(22,1000)))
print('det passed')
def diff(a,b):return add(a,-b)
def row(a,b,der):return diff(mul(der(a),b),mul(a,der(b)))
for i,a in enumerate(arr):
 b=arr[i-1]
 for sign in [1,-1]:
  pos(add(a.fac(6),dx(a).fac(sign)))
  pos(add(a.fac(15,100),dw(a).fac(sign)))
  pos(add(mul(a,b).fac(32,10),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac(1,10),row(a,b,dw).fac(sign)))
print('derivative magnitudes passed')
a,b,c=arr
pos(diff(row(a,b,dx),mul(a,b).fac(1)))
pos(diff(row(b,c,dx),mul(b,c).fac(55,100)))
q=controls(diff(a.fac(3),b.fac(2)))
print("upper cutoff",((q.v[-1,:,0]-q.e)/S).astype(float))
assert (q.v[-1,:,0].min()-q.e)*25>S
print("PASS")
