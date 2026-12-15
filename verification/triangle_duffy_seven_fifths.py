from math import comb
from fractions import Fraction as F
import math
def controls(N,q):
 f=[1,0,-F(48,100),0,F(243,1000),0]
 for j in range(N+1):
  def v(p):return sum(F(comb(j,k),comb(N,k))*F(7,10)**k*pk for k,pk in enumerate(p))*q
  yield v(f),v([0]+f[:-1])

for q in [F(93,100),F(962,1000)]:
 for r,s in controls(24,q):
  y=F(math.isqrt(int((r*r+s*s)*10**10))+1,10**5)
  assert y**2>r*r+s*s and y<F(97,100)
  assert F(766-1,1000)<r<=F(962,1000) and s<F(555,1000)
  assert r*r+s*s/F(91,100)**2<1
  k=F(227,1000)
  assert (k*(1-r)-F(1,220))*(k*(1+r)/3-F(1,120))>k*k*s*s/3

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
 L=kron(X.tr()@X,J).fac(1,220)+(kron(C.tr()@C,J)+kron(I,E.tr()@E)-kron(C,E.tr())-kron(C.tr(),E)).fac(1,120)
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

par,bp,H,V,U,Emb,Hm,Vm,Um,Wf=build(35,25,40)
n=len(par)
from scipy.linalg import eigh
J,L=9,13
Hn,Vn,Un=[asreal(a) for a in (H,V,U)]
Gram=np.eye(n)
_,center=eigh(Hn+.946*Vn)
def sample(r,v):
 r=r*(1-.16*v+.027*v*v)
 sig=r*np.sqrt(v/3)
 A=Hn+r*Vn+sig*Un
 vals,Z=eigh(A,subset_by_index=[0,2])
 Z=Z[:,:3]
 for _ in range(2):
  Z=np.linalg.solve(A,Z)
  Z=np.linalg.qr(Z,mode='reduced')[0]
  vals,Q=eigh(Z.T@A@Z)
  Z=Z@Q
 rows=[]
 for i,a in enumerate(vals[:3]):
  l=Z[:,i]*np.sign(center[:,i]@Gram@Z[:,i])
  p=l*(par==(i==1));q=l*(par!=(i==1))/sig
  rows.extend([*p,*q,a])
 return rows
def nodes(n):return np.polynomial.chebyshev.chebpts1(n+1)
def pv(n):return np.polynomial.polynomial.polyvander(nodes(n),n)
def prop(J,K):
 rs=(.946+.016*nodes(J));vs=.735+.735*nodes(K)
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
 return Ball(a.v[1:]*np.arange(1,m,dtype=object)[:,None,None],a.e*(m-1)).fac(125,2)
def dw(a):
 m,l,_=bsize(a)
 return Ball(a.v[:,1:]*np.arange(1,l,dtype=object)[None,:,None],a.e*(l-1)).fac(200,147)
def const(c,d=1):return Ball([[[c*S//d]]],1)
s=Ball([[[946*S//1000]],[[16*S//1000]]],1)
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
def normal(X,M,energy):
 m,l,d=bsize(X)
 a=controls(X);b=apply(a,M) if M is not None else a
 def bd(u,v):
  p=u*v
  n=(p.v.sum(axis=-1)).max()+d*p.e
  return F(n,S)*F(energy)
 def dd(t,k):
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(18375 if k==0 else 400),588)
 return [bd(a,b)]+[bd(dd(a,k),dd(b,k))for k in range(2)]

def lifted(X):
 m,l,d=bsize(X)
 a=max(m,21)
 b=max(l,53)
 q=bern(a-1)[:,:m]@Ball(X.v.reshape(m,-1),X.e)
 t=bern(b-1)[:,:l]@Ball(q.v.reshape(a,l,d).swapaxes(0,1).reshape(l,-1),q.e)
 return Ball(t.v.reshape(b,a,d).swapaxes(0,1),t.e)
def estimate(X,M,energy):
 m,l,d=bsize(X)
 if M is None:return normal(X,M,energy)
 a=lifted(X);b=lifted(apply(X,M))
 def bd(u,v):
  p=u*v
  w=p.v.sum(axis=-1)+d*p.e
  z=(w*np.arange(1,w.shape[1]+1,dtype=object)[None,:]).max()
  return F(w.max(),S),F(z,S*w.shape[1])*F(49,100)
 def dd(t,k):
  return Ball(np.diff(t.v,axis=k),2*t.e).fac((bsize(t)[k]-1)*(18375 if k==0 else 400),588)
 return [*bd(a,b)]+[z for k in range(2)for z in bd(dd(a,k),dd(b,k))]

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
 print(name,[round(math.sqrt(x),10)for x in m],flush=True)
 A=[
 {'p':(1.01,5.8,.93),'q':(1.66,22.3,1.63),'P':(.00010,.012,.0043),'Q':(.00066,.000066,.0077,.0034)},
 {'p':(1.01,11.5,1.56),'q':(2.62,38.3,2.50),'P':(.00003,.0034,.0013),'Q':(.00034,.000035,.0045,.0013)},
 {'p':(1.01,15.5,1.97),'q':(2.81,50.3,3.70),'P':(.00012,.014,.0055),'Q':(.00092,.000090,.0107,.0042)}][i]
 if name=='P':m=m[::2]
 if name=='Q':m=[m[0]]+m[1::2]
 for x,y in zip(m,A[name],strict=True):assert x<F(str(y))**2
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
 lim=[1e-7,.0001,.00001,.000001]+[[6.1,.14],[15.8,.29],[26.4,.43]][i]
 for x,y in zip([g,dx(g),dw(g),t,dx(a),dw(a)],lim):cap(x,y)
 lo,hi=[(187,214),(257,319),(326,414)][i]
 pos(add(a,-const(lo,100)));pos(add(const(hi,100),-a))
 d=controls(a)
 print('levels',i,(d.v.min()-d.e)/S,(d.v.max()+d.e)/S,flush=True)
low=add(const(269,10),-s.fac(24))
pos(add(low.fac(15),-arr[2].fac(16)))
pos(add(arr[2],-arr[1],-const(69,100)))
pos(add(arr[1],-arr[0],-const(70,100)))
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
  pos(add(a.fac(10),dx(a).fac(sign)))
  pos(add(a.fac(15,100),dw(a).fac(sign)))
  pos(add(mul(a,b).fac(7,1),row(a,b,dx).fac(sign)))
  pos(add(mul(a,b).fac(1,10),row(a,b,dw).fac(sign)))
a,b,c=arr
pos(diff(row(a,b,dx),mul(a,b)))
q=controls(diff(a.fac(7),b.fac(5)))
print("upper cutoff",((q.v[-1,:,0]-q.e)/S).astype(float))
assert (q.v[-1,:,0].min()-q.e)*100>S*3
print("Duffy broad seven-fifths PASS")

