# Interior sector proof. All accepted signs use exact integer bounds.
# Floating point generates only proposed dyadic trial columns and congruences.
import math, functools, numpy as np
from fractions import Fraction as F
from math import comb
S=2**130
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
# pi enclosure from Machin's formula, alternating series, each sum to 100 terms
def atan(q):return sum(F((-1)**i,(2*i+1)*q**(2*i+1)) for i in range(100))
p0=16*atan(5)-4*atan(239)
pi=int(p0*S)

k=Ball(np.array(9*S**3//(4*pi*pi),dtype=object),100)
k3=Ball(np.array(9*S**3//(4*pi*pi)*math.isqrt(3*S*S)//(3*S),dtype=object),100)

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
 # Integer tensor coefficients. Include denominator-clearing factors in
 # unnormalized functions; they disappear upon L2 normalization.
 top=n+7 if radial else n+6
 m=top+9
 D=math.lcm(*range(1,2*m+5))
 I=np.array([[D//(i+j+1) if radial else (0 if (i+j)%2 else 2*D//(i+j+1)) for j in range(m)]for i in range(m)],dtype=object)
 def der(A):
  return np.concatenate([A[:,1:]*np.arange(1,m,dtype=object),np.zeros((len(A),1),dtype=object)],axis=1)
 def sh(A,j=1):
  assert not np.any(A[:,-j:])
  return np.roll(A,j,axis=1)
 def y(A):return A-sh(A,2)
 def make(deg,t,u,c=0):
  P=np.zeros((deg+1+c,m),dtype=object)
  for i in range(len(P)):P[i,:i+1]=bj(i,t,u,radial)
  for _ in range(c):
   a=P@np.array([(-1)**j for j in range(m)],dtype=object)
   assert a.all()
   Z=P[1:]*a[:-1,None]-P[:-1]*a[1:,None]
   for l in range(1,m):Z[:,l]-=Z[:,l-1]
   assert not np.any(Z[:,-1])
   P=np.array([r//math.gcd(*r) for r in Z],dtype=object)
  return P
 R=make(top,0,0)
 if radial:
  G=make(top-1,1,1,1)
  T=4*sh(make(n,3,5,3),2)
  P=-y(np.roll(der(T),-1,axis=1))//2
  Q=-y(der(P))//2
  weights=[(R,R),(2*sh(y(G)),G),(2*sh(y(y(T))),y(T))]
 else:
  G=make(top+1,1,1)
  X=make(n,5,5)
  T=3*y(y(X))
  P=-8*sh(X)+2*y(der(X))
  Q=der(P)
  weights=[(2*R,R),(3*y(G),G),(3*y(T),T)]
 norm=[]
 for a,b in weights:
  M=a@I@b.T
  assert np.array_equal(M,np.diag(M.diagonal())) and (M.diagonal()>0).all()
  norm.append(M.diagonal())
 def z(A,src,dst):
  h=A@I@weights[dst][1].T
  # normalized entry h / sqrt(a b)
  M=np.array([[math.isqrt((u*S)**2//(a*b))*(1 if u>=0 else -1)for u,b in zip(row,norm[dst])] for row,a in zip(h,norm[src])],dtype=object)
  return Ball(M,1)
 def moments(dst):
  W=lambda A:z(A,2,dst)
  if radial:
   return W(2*sh(y(y(T)))),W(2*sh(T)),W(2*sh(P)),W(2*Q)
  def V(A):return 3*sh(A)-sh(A,3)
  return W(3*y(T)),W(2*Q),W(V(V(Q))).fac(1,2),W(3*V(y(P))-3*y(T)),W(3*y(P)),W(V(Q))
 if radial:return z(2*sh(G),1,0),z(y(der(G)),1,0),moments(0),moments(2)
 return z(2*der(G),1,0),z(3*y(G),1,0)[:-3,:],z(3*sh(der(G))-sh(der(G),3),1,0)[:-3,:],moments(0),moments(2)
def build(na,nr,total):
 X,C,D,as0,as1=axis(na,False)
 Y,E,rs0,rs1=axis(nr,True)
 a,b=np.meshgrid(np.arange(na+1),np.arange(nr+1),indexing='ij')
 use=(a+b<=total).ravel();par=a.ravel()[use]%2
 p,q=na+6,nr+7
 l,j=np.meshgrid(np.arange(p+1),np.arange(q+1),indexing='ij')
 mask=((j!=0)|(l<=p-2)).ravel();bp=l.ravel()[mask]%2
 def matrices(angular,radial,bulk):
  A,B,H,C,D,F0=angular
  Z,Q,R,T=radial
  def K(x,y):return kron(x,y)[use,:][:,mask if bulk else use]
  M=K(A,Z)
  xx=-K(B,Q)*k
  yy=(-K(H,Q)+K(C,R)-K(A,T))*k
  xy=(K(D,R)-K(F0,Q))*k3
  return M,xx+yy.fac(1,3),xx-yy.fac(1,3),xy.fac(2)
 M,H,V,U=matrices(as1,rs1,False)
 assert ab(M.v-np.eye(len(par),dtype=object)*S)<=M.e
 for Z in [H,V,U]:assert ab(Z.v-Z.v.T)<=2*Z.e
 M,Hm,Vm,Um=matrices(as0,rs0,True)
 print("matrices",len(par),len(bp),flush=True)
 L0=kron(X.tr()@X,Y.tr()@Y).fac(1,18)
 B=kron(C.tr()@D,E.tr()@Y)
 L=L0+(kron(C.tr()@C,E.tr()@E)+kron(D.tr()@D,Y.tr()@Y)+B+B.tr()).fac(1,710)
 L=L[mask,:][:,mask]
 W=np.zeros_like(L.v)
 for bit in [0,1]:
  idx=np.where(bp==bit)[0]
  A=L[idx,:][:,idx]
  R=np.linalg.inv(np.linalg.cholesky(real(A)))
  G=R.T@R
  Z=np.rint((G+G.T)*2**60)
  Q=Ball(np.frompyfunc(int,1,1)(Z)*(S//2**61))
  assert np.array_equal(Q.v,Q.v.T)
  Y=A@Q
  err=ab(Y.v-np.eye(len(idx),dtype=object)*S)+Y.e
  print('flux inverse',bit,float(err/S*len(idx)),flush=True)
  assert 1000*err*len(idx)<S
  W[np.ix_(idx,idx)]=Q.v
 return par,bp,H,V,U,M,Hm,Vm,Um,Ball(W).fac(1000,999)

par,bp,H,V,U,Emb,Hm,Vm,Um,Wf=build(24,27,38)
n=len(par)
from scipy.linalg import cho_solve,cho_factor
from scipy.sparse.linalg import eigsh,LinearOperator
def eig(A):
 C=cho_factor(A)
 e,Z=eigsh(LinearOperator(A.shape,lambda u:cho_solve(C,u),dtype=float),v0=np.sin(np.arange(len(A))+.123),k=3,which='LA',tol=1e-14)
 return 1/e[::-1],Z[:,::-1]
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def get(par,Hn,Vn,Un,J,K):
 n=len(par)
 _,center=eig(Hn+.946*Vn)
 def sample(r,v):
  r=r-.132*v
  sig=r*np.sqrt(v/3)
  A=Hn+r*Vn+sig*Un
  vals,Z=eig(A)
  rows=[]
  for i,a in enumerate(vals[:3]):
   l=Z[:,i]*np.sign(center[:,i]@Z[:,i])
   p=l*(par==False);q=l*(par!=False)/sig
   rows.extend([*p,*q,a])
  return rows
 rs=(.946+.016*nodes(J));vs=(1+nodes(K))/3
 B=np.array([[sample(r,v)for v in vs]for r in rs])
 return np.einsum('ijk,mi,nj->mnk',B,np.linalg.inv(pv(J)),np.linalg.inv(pv(K)),optimize=True)

J,L=9,12
def cols():
 data=get(par,real(H),real(V),real(U),J,L)
 for j in range(3):
  vals=data[:,:,j*(2*n+1):(j+1)*(2*n+1)]
  def roundit(x):
   c=np.array([int(round(float(y)*2**58))*(S//2**58) for y in x.flat],dtype=object)
   return Ball(c.reshape(x.shape))
  p=roundit(vals[:,:,:n]);q=roundit(vals[:,:,n:2*n]);a=roundit(vals[:,:,2*n:2*n+1])
  p.v[:,:,par!=False]=0;q.v[:,:,par==False]=0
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
 return Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(125,2)
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(3)
def const(c,d=1):return Ball([[[c*S//d]]],1)
s=Ball([[[946*S//1000]],[[16*S//1000]]],1)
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
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(125 if k==0 else 6),4)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]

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
 print(name,[round(math.sqrt(x),10)for x in m],flush=True)
 A=[
 {'p':(1.01,8.72,.69),'q':(.71,11.9,.95),'P':(.00125,.067,.0045),'Q':(.003,.132,.012)},
 {'p':(1.01,17.2,.94),'q':(1.16,23.8,1.45),'P':(.00104,.056,.0039),'Q':(.00232,.121,.010)},
 {'p':(1.01,25.2,1.12),'q':(1.53,40.1,1.90),'P':(.00065,.059,.0028),'Q':(.00142,.142,.0082)}][i]
 for x,y in zip(m,A[name]):assert x<F(str(y))**2
arr=[]
for i,(p,q,a) in enumerate(cols()):
 bit=False
 R,T=pair(p,q,a,H,V,U,None,bit)
 P,Q=pair(p,q,a,Hm,Vm,Um,Emb,bit)
 g=add(dot(p[:,:,par==bit],R),mul(z,dot(q[:,:,par!=bit],T)))
 t=add(dot(p,p),mul(z,dot(q,q)),-const(1))
 arr.append(a)
 show('p',estimate(p,None,1),i);show('q',estimate(q,None,1),i)
 for name,D,j in [('P',P,bit),('Q',Q,not bit)]:show(name,estimate(D,Wf[bp==j,:][:,bp==j],1),i)
 print('mass etc',i,[round(sup(controls(k))/S,10) for k in [g,dx(g),dw(g),t,dx(a),dw(a)]],flush=True)

 lim=[1e-6,1e-4,1e-5,1e-5,*[(6.9,.18),(17.5,.36),(29.2,.50)][i]]
 for x,y in zip([g,dx(g),dw(g),t,dx(a),dw(a)],lim):cap(x,y)
 lo,hi=[(179,205),(249,305),(317,406)][i]
 pos(add(a,-const(lo,100)));pos(add(const(hi,100),-a))
 d=controls(a)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)
low=add(const(3736,100),-s.fac(35))
pos(add(low.fac(9),-arr[2].fac(10)))
pos(add(arr[2],-arr[1],-const(67,100)))
pos(add(arr[1],-arr[0],-const(67,100)))
d=const(0)
for i,a in enumerate(arr):
 b,c=arr[i-2],arr[i-1]
 d=add(d,mul(a,add(mul(dx(b),dw(c)),-mul(dx(c),dw(b)))))
den=mul(arr[0],mul(arr[1],arr[2]))
pos(add(d,-den.fac(28,1000)))
def row(a,b,der):return add(mul(der(a),b),-mul(a,der(b)))
for i,a in enumerate(arr):
 b=arr[i-1]
 for sign in [1,-1]:
  pos(add(a.fac(95,10),dx(a).fac(sign)))
  pos(add(a.fac(17,100),dw(a).fac(sign)))
  pos(add(mul(a,b).fac(57,10),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac(20,100),row(a,b,dw).fac(sign)))
a,b,c=arr
pos(add(row(a,b,dx),-mul(a,b).fac(12,10)))
pos(add(row(b,c,dx),-mul(b,c).fac(8,10)))
q=controls(add(a.fac(7),-b.fac(5)))
print("upper cutoff",((q.v[-1,:,0]-q.e)/S).astype(float))
assert 25*(q.v[-1,:,0].min()-q.e)>S
print('PASS')

