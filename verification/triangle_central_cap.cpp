#ifdef NDEBUG
#error Assertions must be enabled
#endif
// Exact dyadic ball kernels; no signed-wrap assumptions.
#include <algorithm>
#include <cstdint>
#include <vector>
#include <cassert>
using I=int64_t; using J=__int128_t; 
constexpr int K=56; constexpr I S=I(1)<<K;
constexpr I H=I(1)<<61;
struct B {I m,r;};
static I mag(I x){assert(x>-H*2 && x<H*2);return x>=0?x:-x;}
static void add(J &x,J v){assert(!__builtin_add_overflow(x,v,&x));}
struct Sum {
 J m=0,r=0;
 void inc(B x,B y){
   if(!(x.m|x.r) || !(y.m|y.r))return;
   assert(0<=x.r&&x.r<H*2&&0<=y.r&&y.r<H*2);
   add(m,J(x.m)*y.m);
   add(r,J(mag(x.m))*y.r+J(x.r)*(mag(y.m)+y.r));
 }
 void plus(const Sum& a){add(m,a.m);add(r,a.r);}
 B scale(int d=0){
    J b=J(1)<<(K+d), z=m/b,e=m%b;
    if(e<0)e=-e;
    add(e,r);add(e,b-1);
    e/=b;
    assert(z>-H*2 && z<H*2 && e<H*2);
    return {(I)z,(I)e};
 }
};
extern "C" void mul(int n,int l,int p, const B*A,const B*B0,B*C){
 for(int i=0;i<n;i++)for(int j=0;j<l;j++){
  Sum s;for(int k=0;k<p;k++)s.inc(A[i*p+k],B0[j*p+k]);
  C[i*l+j]=s.scale();
 }
}
extern "C" void con(int a,int b,int c,int d,int e,int f,int n,const B*A,const B*B0,B*C){
 int X=a+d-1,Y=b+e-1,Z=c+f-1;
 std::vector<Sum> V(X*Y*Z);
 for(int i=0;i<a*b*c;i++)for(int j=0;j<d*e*f;j++){
  Sum s;for(int k=0;k<n;k++)s.inc(A[i*n+k],B0[j*n+k]);
  if(s.m==0&&s.r==0)continue;
  int l=i/(b*c), r=j/(e*f), h=i/c%b,t=j/f%e, u=i%c,v=j%f;
  for(int x:{l+r,std::abs(l-r)})for(int y:{h+t,std::abs(h-t)})for(int z:{u+v,std::abs(u-v)})
    V[(x*Y+y)*Z+z].plus(s);
 }
 for(int j=0;j<X*Y*Z;j++)C[j]=V[j].scale(3);
}
// rows A[colA] times Cheb vectors B[colB,coord] (separate products)
extern "C" void point(int a,int b,int c,int d,int e,int f,int n,const B*A,const B*B0,B*C){
 int X=a+d-1,Y=b+e-1,Z=c+f-1;
 for(int v=0;v<n;v++){
  std::vector<Sum> V(X*Y*Z);
  for(int i=0;i<a*b*c;i++)for(int j=0;j<d*e*f;j++){
   Sum s;s.inc(A[i],B0[j*n+v]);
   if(s.m==0&&s.r==0)continue;
   int l=i/(b*c), r=j/(e*f), h=i/c%b,t=j/f%e, u=i%c,z=j%f;
   for(int x:{l+r,std::abs(l-r)})for(int y:{h+t,std::abs(h-t)})for(int w:{u+z,std::abs(u-z)})
     V[(x*Y+y)*Z+w].plus(s);
  }
  for(int j=0;j<X*Y*Z;j++)C[j*n+v]=V[j].scale(3);
 }
}

struct Row{I t;B p;};
extern "C" void shift(int n,int l,const B*A,const Row*R,B*C){
 for(int i=0;i<n;i++)for(int j=0;j<l;j++){
  Sum s;for(int k=0;k<3;k++){Row x=R[3*j+k];assert(x.t>=0&&x.t<l);s.inc(A[i*l+x.t],x.p);}
  C[i*l+j]=s.scale();
 }
}
extern "C" void vec(int n,int l,const B*A,const B*D,B*C){
 for(int i=0;i<n;i++)for(int j=0;j<l;j++){
  Sum z;z.inc(A[i*l+j],D[j]);C[i*l+j]=z.scale();
 }
}
#include <cmath>
I sq(J a){assert(a>=0&&a<J(H*2)*(H*2));I x=std::sqrt((long double)a);assert(x>=0&&x<H*2);while(J(x)*x<a)++x;return x;}
extern "C" void norms(int n,int m,int l,const B*X,const B*Y,const B*F,const B*Z,const B*R,const I*D,I*E){
 for(int i=0;i<n;i++){
  J a=0;
  for(int j=0;j<m;j++){
    J y=0;
    for(int k=0;k<3;k++){
      auto b=(k==0?X:k==1?Y:F)[i*m+j];
      assert(b.r>=0&&b.r<H*2);
      J v=mag(b.m)+b.r;
      assert(v<(J(1)<<56));
      add(y,D[k]*v*v);
    }
    add(a,(y+D[4+j]-1)/D[4+j]);
  }
  Sum t;for(int j=0;j<l;j++)t.inc(Z[i*l+j],R[i*l+j]);
  J g=t.m;add(g,t.r);assert(g>=0);
  J b=0;assert(!__builtin_mul_overflow(g,(J)D[3],&b));
  add(a,b);E[i]=sq(a);
 }
}


extern "C" void elem(int a,int b,int c,int d,int e,int f,int n,const B*A,const B*B0,B*C){
 int X=a+d-1,Y=b+e-1,Z=c+f-1;
 std::vector<Sum> V(X*Y*Z);
 for(int v=0;v<n;v++){
  std::fill(V.begin(),V.end(),Sum());
  for(int i=0;i<a*b*c;i++)for(int j=0;j<d*e*f;j++){
   Sum s;s.inc(A[i*n+v],B0[j*n+v]);
   if(s.m==0&&s.r==0)continue;
   int l=i/(b*c), r=j/(e*f), h=i/c%b,t=j/f%e, u=i%c,z=j%f;
   for(int x:{l+r,std::abs(l-r)})for(int y:{h+t,std::abs(h-t)})for(int w:{u+z,std::abs(u-z)})
     V[(x*Y+y)*Z+w].plus(s);
  }
  for(int j=0;j<X*Y*Z;j++)C[j*n+v]=V[j].scale(3);
 }
}
extern "C" void deriv(int n,int l,int p,int num,int den,const B*A,B*C){
 for(int i=0;i<n;i++)for(int j=0;j<l;j++)for(int k=0;k<p;k++){
   Sum x;
   for(int h=j+1;h<l;h+=2){
    B q=A[(i*l+h)*p+k];J y=J(h*(j?2:1))*num;
    add(x.m,y*q.m);add(x.r,y*q.r);
   }
   J t=x.m/den,r=(x.r+den-1)/den+1;
   assert(t>-H*2&&t<H*2&&r<H*2);
   C[(i*l+j)*p+k]={(I)t,(I)r};
 }
}

