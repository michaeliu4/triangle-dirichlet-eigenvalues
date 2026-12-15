// Exact pointwise evaluations for the continuous Laguerre certificate.
// g++ -O3 -std=c++17 -fopenmp -fsanitize=signed-integer-overflow -fno-sanitize-recover=signed-integer-overflow
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cstring>
#include <cmath>
using namespace std;
using I=long long;using Z=__int128_t;
constexpr int b=50;
constexpr I S=I(1)<<b;
constexpr int J=32,N=25,H=58,NX=20,NU=16,P=N*J,HN=N*H,KM=3*N*J,SM=2*N;
inline I asI(Z x){assert(-((Z)1<<63)<x&&x<((Z)1<<63));return I(x);}
inline I fl(Z x){return asI(x>>b);}
inline I ce(Z x){return asI((x+S-1)>>b);}
struct B{ I m=0,r=0;I a()const{return abs(m)+r;}};
B z(I x){return {x*S,0};}
B c(I x){return {x,1};}
B operator +(B a,B b){return {a.m+b.m,a.r+b.r};}
B operator -(B a,B b){return {a.m-b.m,a.r+b.r};}
B operator -(B a){return {-a.m,a.r};}
B operator *(B a,B b){return {fl(Z(a.m)*b.m),1+ce(Z(a.r)*b.a()+Z(abs(a.m))*b.r)};}
B operator *(I j,B a){return {j*a.m,abs(j)*a.r};}
B operator /(B a,I j){assert(j>0);return {a.m/j,(a.r+abs(a.m%j)+j-1)/j};}
B prod(const I *a,const B *x,int n,int stride=1){
 Z s=0,r=0;for(int i=0;i<n;++i){
  B xi=x[i*stride];s+=Z(a[i])*xi.m;r+=Z(abs(a[i]))*xi.r+xi.a();
 }
 return {fl(s),ce(r)+1};
}
// jet in coordinates t=log(tau), u, uu
struct D{B v,s,u;};
D operator +(const D&a,const D&b){return {a.v+b.v,a.s+b.s,a.u+b.u};}
D operator -(const D&a,const D&b){return {a.v-b.v,a.s-b.s,a.u-b.u};}
D operator *(const D&a,const D&b){return {a.v*b.v,a.v*b.s+a.s*b.v,a.v*b.u+a.u*b.v};}
D operator *(int j,const D&a){return {j*a.v,j*a.s,j*a.u};}
D operator /(const D&a,int j){return {a.v/j,a.s/j,a.u/j};}
struct Xnode{I T[NX],Ts[NX],t,al,als,ni,nis,e1,e2,V[HN/N*J],Vs[HN/N*J],W[HN/N*J],Ws[HN/N*J];};
struct Unode{I T[NU],Tu[NU],l[2],li[2],liu[2];};
struct IO{
 I D0[3*N*N],T0[3*N*N],D1[2*N*N],pc[6][P+1][NU][NX],dH[3*N],gH[3*N],dS[2*N],gS[2*N];
};
IO io;
struct Row{ B val[NU],dot[NU];};
struct Plane{Row level,y[P],K[KM],H0[HN],W[HN],C[SM];};
void dr(B *a,B *f){
 for(int n=0;n<N;n++) {
  B r{};
  for(int j=J-1;j>=0;j--){
   int i=n*J+j;
   f[i]=-4*(2*r+a[i])/3;
   r=r+a[i];
  }
 }
}
void prepare(Plane& p,int k,const Xnode& x){
 B t=c(x.t),al=c(x.al),als=c(x.als),ni=c(x.ni),nis=c(x.nis);
 B y[P],ys[P],yn[P],yns[P],f[P],fs[P],ff[P],ffs[P];
 for(int j=0;j<NU;j++){
  for(int i=0;i<=P;i++){
   auto a=io.pc[k][i][j];
   Z v=0,w=0,r=0;for(int h=0;h<NX;h++){
    v+=Z(a[h])*x.T[h];w+=Z(a[h])*x.Ts[h];r+=abs(a[h]);
   }
   B V={fl(v),ce(r)+1},W={fl(w),ce(r)+1};
   if(i==P){p.level.val[j]=V;p.level.dot[j]=W;continue;}
   int n=i/J;
   I nl=n*(n+2);
   yn[i]=nl*(ni*V);yns[i]=nl*(ni*W+nis*V);
   y[i]=p.y[i].val[j]=n?al*V:V;
   ys[i]=p.y[i].dot[j]=n?al*W+als*V:W;
  }
  dr(y,f);dr(ys,fs);dr(f,ff);dr(fs,ffs);
  for(int i=0;i<HN;i++){
   int h=(i%H)*J,r=(i/H)*J;
   p.W[i].val[j]=prod(x.W+h,y+r,J);
   p.W[i].dot[j]=prod(x.Ws+h,y+r,J)+prod(x.W+h,ys+r,J);
   p.H0[i].val[j]=prod(x.V+h,y+r,J)+(i%H<J?yn[r+i%H]:B{});
   p.H0[i].dot[j]=prod(x.Vs+h,y+r,J)+prod(x.V+h,ys+r,J)+(i%H<J?yns[r+i%H]:B{});
  }
  for(int i=0;i<KM;i++){
   int a=i%J,h=(i/J)*N;
   B d=prod(io.D0+h,f+a,N,J),ds=prod(io.D0+h,fs+a,N,J);
   B v=prod(io.T0+h,y+a,N,J),vs=prod(io.T0+h,ys+a,N,J);
   p.K[i].val[j]=t*(t*v/4-d/2)-(i<P?ff[i]:B{});
   p.K[i].dot[j]=t*(t*(2*v+vs)/4-(d+ds)/2)-(i<P?ffs[i]:B{});
  }
  B y0[N]={},y0s[N]={},f0[N]={},f0s[N]={};
  for(int i=0;i<P;i++){
   int n=i/J;y0[n]=y0[n]+y[i];y0s[n]=y0s[n]+ys[i];
   f0[n]=f0[n]+f[i];f0s[n]=f0s[n]+fs[i];
  }
  for(int i=0;i<SM;i++){
   B v=prod(io.D1+i*N,y0,N),vs=prod(io.D1+i*N,y0s,N);
   p.C[i].val[j]=-t*v/2-(i<N?f0[i]:B{});
   p.C[i].dot[j]=-t*(v+vs)/2-(i<N?f0s[i]:B{});
  }
 }
}
D ev(const Row&a,const Unode&u){
 Z v=0,s=0,d=0,rv=0,rs=0,rd=0;
 for(int j=0;j<NU;j++){
  auto x=a.val[j],y=a.dot[j];
  v+=Z(u.T[j])*x.m;s+=Z(u.T[j])*y.m;d+=Z(u.Tu[j])*x.m;
  rv+=Z(abs(u.T[j]))*x.r+x.a();rs+=Z(abs(u.T[j]))*y.r+y.a();rd+=Z(abs(u.Tu[j]))*x.r+x.a();
 }
 return D{B{fl(v),ce(rv)+1},B{fl(s),ce(rs)+1},B{fl(d),ce(rd)+1}};
}
I sqrti(Z x){ assert(x>=0);I r=I(sqrt((long double)x));while(Z(r)*r<x)r++;while(Z(r-1)*(r-1)>=x&&r>0)r--;return r;}
I sqrtup(I x){return sqrti(Z(S)*x);}
struct Norm{
 Z a[4]={};
 void add(const D&v) {
  auto f=[&](int j,B x){a[j]+=Z(x.a())*x.a();};f(0,v.v);f(1,v.s);f(2,v.u);
 }
};
struct Answer{
 // d,d_t,d_u,unused, gamma, U_t,U_u,n_u,g,g_t,g_u,n_t,n
 I x[13]={};
 void merge(const Answer& a){for(int i=0;i<13;i++)x[i]=max(x[i],a.x[i]);}
};
Answer eval(const Plane*p,const Unode&u,B e1,B e2){
 D z0=ev(p[0].level,u);

 D Y[2][P],K[2][KM],C[SM]={},g{},n{};
 D l[2],li[2];
 for(int i=0;i<2;i++){
  l[i]={c(u.l[i]),{},B{i?-S/2:S/2,0}};
  li[i]={c(u.li[i]),{},c(u.liu[i])};
 }
 Norm vv[2],lo[2],hi[2],se;
 Z hh[2]={},ss=0;
 for(int a=0;a<P;a++){

  for(int i=0;i<2;i++){Y[i][a]=ev(p[i].y[a],u);vv[i].add(Y[i][a]);}
 }
 for(int a=0;a<KM;a++){

  for(int i=0;i<2;i++)K[i][a]=li[i]*ev(p[i].K[a],u);
 }
 for(int a=0;a<SM;a++){

  for(int i=0;i<2;i++)C[a]=C[a]+li[i]*ev(p[i].C[a],u);
  if(a==0)continue;
  se.add(D{c(io.dS[a]),{},{}}*C[a]);
  I r=(c(io.gS[a])*C[a].v).a();ss+=Z(r)*r;
 }
 for(int a=0;a<N;a++)for(int j=0;j<J;j++)g=g+C[a]*Y[0][a*J+j];
 for(int a=0;a<3*N;a++)for(int j=0;j<(a<N?H:J);j++){


  for(int i=0;i<2;i++){
   D v=j<J?K[i][a*J+j]:D{};
   if(a<N){
    D H0=ev(p[i].H0[a*H+j],u),W=ev(p[i].W[a*H+j],u);
    v=v+l[i]*(H0-z0*W);
    if(j<J){
     g=g+(3*(v*Y[i][a*J+j]))/8;
     n=n+(3*(l[i]*(W*Y[i][a*J+j])))/8;
    }
   }
   if(a==0){lo[i].add(v);continue;}
   hi[i].add(D{c(io.dH[a]),{},{}}*v);
   I r=(c(io.gH[a])*v.v).a();hh[i]+=Z(r)*r;
  }
 }
 Answer ans;
 auto wn=[](Z a,Z b,B x,B y){
  return sqrti(Z(S)*((3*(ce(Z(x.a())*ce(a))+ce(Z(y.a())*ce(b)))+7)/8));
 };
 I cv[3]={C[0].v.a(),C[0].s.a(),C[0].u.a()};
 for(int j=0;j<3;j++){
  I a=wn(lo[0].a[j],lo[1].a[j],li[0].v,li[1].v);
  I d=wn(hi[0].a[j],hi[1].a[j],li[0].v,li[1].v);
  I b=cv[j],r=sqrti(se.a[j]);
  ans.x[j]=(890*a+1600*b+366*ce(Z(e1.a())*d)+1030*ce(Z(e2.a())*r)+999)/1000;
  if(j==0){
   I e=wn(hh[0],hh[1],li[0].v,li[1].v);
   ans.x[4]=(720*a+1300*b+440*ce(Z(e1.a())*e)+1110*ce(Z(e2.a())*sqrti(ss))+999)/1000;
  }else ans.x[j+4]=wn(vv[0].a[j],vv[1].a[j],l[0].v,l[1].v);
 }
 ans.x[8]=g.v.a();ans.x[9]=g.s.a();ans.x[10]=g.u.a();ans.x[11]=n.s.a();ans.x[7]=n.u.a();ans.x[12]=(n.v-z(1)).a();
 return ans;
}
int main(){
 static Xnode x[600];static Unode u[200];
 int nx,nu;assert(fread(&nx,4,1,stdin));assert(fread(&nu,4,1,stdin));
 assert(nx<=600&&nu<=200&&nx>0&&nu>0);
 assert(fread(&io,sizeof(io),1,stdin));assert(fread(x,sizeof(Xnode),nx,stdin)==nx);assert(fread(u,sizeof(Unode),nu,stdin)==nu);
 Answer a[3];
 #pragma omp parallel for schedule(dynamic)
 for(int j=0;j<nx;j++){
  Plane* p=new Plane[2];
  for(int k=0;k<3;k++){
   prepare(p[0],2*k,x[j]);prepare(p[1],2*k+1,x[j]);Answer aa;
   for(int l=0;l<nu;l++)aa.merge(eval(p,u[l],c(x[j].e1),c(x[j].e2)));
   #pragma omp critical
   a[k].merge(aa);
  }
  delete[] p;
 }
 for(const auto& q:a){for(I v:q.x)printf("%lld ",v);puts("");}
}

