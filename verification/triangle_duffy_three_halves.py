# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**195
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

def atan(q):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(100))
pi=int(S*(16*atan(5)-4*atan(239)))
sqrt3=math.isqrt(3*S*S)
def asreal(x):return (x.v/S).astype(float)
assert __debug__
def bj(k,a,b,mapped):
 out=[0]*(k+1)
 for j in range(k+1):
  for r in range(k-j+1):
   v=comb(k+a,j)*comb(k+b,k-j)*comb(k-j,r)*(-1)**(k-j-r)
   if mapped:out[r+j]+=v
   else:
    for l in range(j+1):out[r+l]+=v*comb(j,l)
 return out

def kron(a,b):
 m,l=a.v.shape;n,k=b.v.shape
 c=a[:,None,:,None]*b[None,:,None,:]
 return Ball(c.v.reshape(m*n,l*k),c.e)
def axis(n,radial):
 m=n+6 if radial else n+4
 d=math.lcm(*range(1,2*m+9))
 J=np.array([[2*d//(i+j+4) if radial else (0 if (i+j)%2 else 2*d//(i+j+1)) for j in range(m)] for i in range(m)],dtype=object)
 def polys(cnt,t,u):
  V=np.zeros((cnt,m),dtype=object)
  for i in range(cnt):
   P=np.convolve(np.array(bj(i,t,u,radial),dtype=object),[1]if not t else ([1,-1]if radial else [1,0,-1]))
   V[i,:len(P)]=P
  return V
 def dx(V):
  return np.hstack([V[:,1:]*np.arange(1,m,dtype=object),np.zeros((len(V),1),dtype=object)])
 def shift(V,a=1):
  assert not np.any(V[:,-a:])
  return np.roll(V,a,axis=1)
 G=polys(m,0,3 if radial else 0)
 T=polys(n+1,2,7 if radial else 2)
 M=G@J@G.T
 N=(shift(T,4) if radial else T)@J@T.T
 for R in [M,N]:assert np.array_equal(R,np.diag(R.diagonal())) and (R.diagonal()>0).all()
 a=M.diagonal();b=N.diagonal()
 def proj(U,dst,s):
  h=U@J@dst.T
  f=np.array([[math.isqrt(S*S*d*d//(i*j)) for j in s]for i in s],dtype=object)
  return Ball((h*f)//d,up(ab(h),d)+1)
 def Z(U,src=T,dst=G,d1=b,d2=a):
  h=U@J@dst.T
  f=np.array([[math.isqrt((S*d)**2//(i*j))for j in d2]for i in d1],dtype=object)
  return Ball((h*f)//d,up(ab(h),d)+1)
 D=Z(shift(dx(G)),G,G,a,a)
 I=Ball(np.eye(m,dtype=object)*S)
 def ops(dst=G,d2=a):
  def W(U):return Z(U,T,dst,b,d2)
  if radial:
   E=shift(dx(T))
   return W(T),W(E).fac(1,2),W(shift(dx(E))).fac(1,4),W(shift(T,4))
  V=dx(T);L=dx(V)
  return W(T),W(V),W(L),W(shift(V)),W(shift(L)),W(shift(L,2))
 if radial:return I,D.fac(1,2),ops(),ops(T,b)
 X=Z(dx(G),G,G,a,a)
 return I[:-1,:-1],D[:-1,:-1],X[:,:-1],tuple(u[:,:-1]for u in ops()),ops(T,b)
def build(na,nr,total):
 I,C,X,as0,as1=axis(na,False);J,E,rs0,rs1=axis(nr,True)
 a,b=np.meshgrid(np.arange(na+1),np.arange(nr+1),indexing='ij')
 use=(a+b<=total).ravel()
 par=a.ravel()[use]%2
 bp=np.repeat(np.arange(na+3)%2,nr+6)
 k=Ball(9*S**3//(4*pi*pi),5)
 t=Ball(sqrt3,1)
 def matrices(angular,radial,bulk):
  A,d,h,v,w,L=angular
  B,Q,U,R=radial
  def K(x,y):
   M=kron(x,y)[use,:];return M if bulk else M[:,use]
  Hx=(-K(h,B))*k
  Hy=(-K(L,B)+K(v.fac(2)-A,Q)-K(A,U))*k
  Hs=(K(d,Q)-K(w,B))*k
  if bulk:mass=K(A,R)
  else:
   mass=K(A,R)
   assert ab(mass.v-np.eye(len(par),dtype=object)*S)<=mass.e
  return mass,Hx+Hy.fac(1,3),-Hx+Hy.fac(1,3),(Hs*t).fac(2,3)
 M,Hm,Vm,Um=matrices(as0,rs0,True)
 _,H,V,U=matrices(as1,rs1,False)
 print('ready',len(par),len(bp),flush=True)
 L=kron(X.tr()@X,J).fac(1,120)+(kron(C.tr()@C,J)+kron(I,E.tr()@E)-kron(C,E.tr())-kron(C.tr(),E)).fac(1,60)
 P=np.zeros_like(L.v)
 for bit in [0,1]:
  idx=np.where(bp==bit)[0]
  F=L[idx,:][:,idx]
  A=np.linalg.inv(asreal(F))
  Z=np.rint((A+A.T)*2**55)
  Q=Ball(np.frompyfunc(int,1,1)(Z)*(S//2**56))
  assert np.array_equal(Q.v,Q.v.T)
  Y=F@Q
  assert 1000*(ab(Y.v-np.eye(len(idx),dtype=object)*S)+Y.e)*len(idx)<S
  P[np.ix_(idx,idx)]=Q.v
 return par,bp,H,V,U,M,Hm,Vm,Um,Ball(P).fac(1000,999)

par,bp,H,V,U,Emb,Hm,Vm,Um,Wf=build(27,23,33)
n=len(par)
from numpy.linalg import eigh
J,L=8,11
Hn,Vn,Un=[asreal(a) for a in (H,V,U)]
Gram=np.eye(n)
_,center=eigh(Hn+.91*Vn)
def sample(r,v):
 r=r*(1-.16*v+.027*v*v)
 sig=r*np.sqrt(v/3)
 A=Hn+r*Vn+sig*Un
 vals,Z=eigh(A)
 rows=[]
 for i,a in enumerate(vals[:3]):
  l=Z[:,i]*np.sign(center[:,i]@Gram@Z[:,i])
  p=l*(par==(i==1));q=l*(par!=(i==1))/sig
  rows.extend([*p,*q,a])
 return rows
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def prop(J,K):
 rs=(.91+.02*nodes(J));vs=.735+.735*nodes(K)
 B=np.array([[sample(r,v)for v in vs]for r in rs])
 return np.einsum('ijk,mi,nj->mnk',B,np.linalg.inv(pv(J)),np.linalg.inv(pv(K)),optimize=True)

def cols():
 data=prop(J,L)
 for j in range(3):
  vals=data[:,:,j*(2*n+1):(j+1)*(2*n+1)]
  def roundit(x):
   c=np.array([int(round(float(y)*2**52))*(S//2**52) for y in x.flat],dtype=object)
   return Ball(c.reshape(x.shape))
  p=roundit(vals[:,:,:n]);q=roundit(vals[:,:,n:2*n]);a=roundit(vals[:,:,2*n:2*n+1])
  p.v[:,:,par!=(j==1)]=0;q.v[:,:,par==(j==1)]=0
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
 return Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(50)
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(200,147)
def const(c,d=1):return Ball([[[c*S//d]]],1)
s=Ball([[[91*S//100]],[[2*S//100]]],1)
w=Ball([[[147*S//200],[147*S//200]]],1)
r=mul(s,add(const(1),-w.fac(16,100),mul(w,w).fac(27,1000)))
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
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(7350 if k==0 else 200),294)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]
def norm(Q,flux,odd=False):
 if not flux:return estimate(Q,None,1)
 idx=bp==odd
 return estimate(Q[:,:,idx],Wf[idx,:][:,idx],1)
def residual(p,q,a,h,v,u,e,bit):
 idx=(bp if e is not None else par)==bit
 def map(x,M,j):return apply(x[:,:,par==j],M[par==j,:][:,idx])
 t=map(p,e,bit) if e is not None else p[:,:,idx]
 G=map(q,u,not bit)
 return add(map(p,h,bit),mul(r,map(p,v,bit)),-mul(a,t)),G
def pair(p,q,a,h,v,u,e,bit,full=False):
 P,A=residual(p,q,a,h,v,u,e,bit)
 Q,B=residual(q,p,a,h,v,u,e,not bit)
 return add(P,mul(z,A)),add(Q,B)
def show(name,m,i):
 A=[
 {'p':(1.01,2.81,.56),'q':(1.31,9.7,.79),'P':(.00011,.008,.0027),'Q':(.0004,.03,.011)},
 {'p':(1.01,5.90,.93),'q':(2.11,16.8,1.2),'P':(.00011,.008,.0027),'Q':(.0004,.03,.011)},
 {'p':(1.01,8.41,1.12),'q':(2.16,21.2,1.72),'P':(.00030,.024,.01),'Q':(.0013,.10,.04)}][i]
 print(name,[round(math.sqrt(x),10)for x in m],flush=True)
 for x,y in zip(m,A[name]):assert x<F(str(y))**2
arr=[]
for i,(p,q,a) in enumerate(cols()):
 bit=i==1
 R,T=pair(p,q,a,H,V,U,None,bit)
 P,Q=pair(p,q,a,Hm,Vm,Um,Emb,bit)
 g=add(dot(p[:,:,par==bit],R),mul(z,dot(q[:,:,par!=bit],T)))
 t=add(dot(p,p),mul(z,dot(q,q)),-const(1))
 arr.append(a)
 show('p',norm(p,False),i);show('q',norm(q,False),i)
 for name,D,j in [('P',P,bit),('Q',Q,not bit)]:show(name,estimate(D,Wf[bp==j,:][:,bp==j],1),i)
 print('mass etc',i,[round(sup(controls(k))/S,10) for k in [g,dx(g),dw(g),t,dx(a),dw(a)]],flush=True)
 lim=[[2e-7,.0002,.00001,2e-7,4.2,.12],[2e-7,.0002,.00001,2e-7,11.4,.22],[8e-7,.0008,.00004,8e-7,19.5,.31]][i]
 for x,y in zip([g,dx(g),dw(g),t,dx(a),dw(a)],lim):cap(x,y)
 lo,hi=[(203,226),(299,356),(398,476)][i]
 pos(add(a,-const(lo,100)));pos(add(const(hi,100),-a))
 d=controls(a)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)
low=add(const(25),-s.fac(22))
pos(add(low.fac(12),-arr[2].fac(13)))
pos(add(arr[2],-arr[1],-const(94,100)))
pos(add(arr[1],-arr[0],-const(96,100)))
d=const(0)
for i,a in enumerate(arr):
 b,c=arr[i-2],arr[i-1]
 d=add(d,mul(a,add(mul(dx(b),dw(c)),-mul(dx(c),dw(b)))))
den=mul(arr[0],mul(arr[1],arr[2]))
pos(add(-d,-den.fac(1,100)))
def diff(a,b):return add(a,-b)
def row(a,b,der):return diff(mul(der(a),b),mul(a,der(b)))
for i,a in enumerate(arr):
 b=arr[i-1]
 for sign in [1,-1]:
  pos(add(a.fac(6),dx(a).fac(sign)))
  pos(add(a.fac(1,10),dw(a).fac(sign)))
  pos(add(mul(a,b).fac(4,1),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac(1,10),row(a,b,dw).fac(sign)))
a,b,c=arr
pos(diff(row(a,b,dx),mul(a,b)))
q=controls(diff(a.fac(3),b.fac(2)))
print("upper cutoff",((q.v[-1,:,0]-q.e)/S).astype(float))
assert (q.v[-1,:,0].min()-q.e)*100>S*3
print("Duffy broad three-halves PASS")

