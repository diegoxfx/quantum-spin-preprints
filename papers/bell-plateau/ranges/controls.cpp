#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <ctime>
#include <algorithm>
#include <vector>
using Z=signed _BitInt(1024);
using Big=signed _BitInt(2048);
using S=__int128;
static_assert(sizeof(Z)==128 && sizeof(S)==16 && (Z(-1)>>3)==-1);
[[noreturn]] void fail(int n){printf("FAIL line %d\n",n);exit(1);}
#define C(x) do{if(!(x))fail(__LINE__);}while(0)
double now(){return double(clock())/CLOCKS_PER_SEC;}
constexpr int V=23,B=116,K=105;
int nr,nrow,n;
Z* block(){auto a=(Z*)calloc(n,sizeof(Z));C(a);return a;}
inline void addm(Z& a,Z b,int m){if(m==1)a+=b;else if(m==2)a+=b+b;else if(m==3)a+=b+(b+b);else fail(__LINE__);}
void shift(Z* q,int d,int m){
 for(int j=d-1;j>=0;--j)for(int i=j;i<d;++i)addm(q[i],q[i+1],m);
}
void unit(Z* q,int d){
 for(int j=1;j<=d;j++)for(int i=j;i>=1;i--)q[i]+=q[i-1];
}
Z scaled(Z a,int k){return a<0?-((-a)<<k):(a<<k);}
void scale(Z* q,int d,int k){for(int i=0;i<d;++i)q[i]=scaled(q[i],k*(d-i));}
Z* build(int mode,int nb,S* raw){
 auto A=(Z*)calloc(n*nb,sizeof(Z));C(A);static Z M[V][B];Z q[B];
 for(int i=0;i<nrow;i++){
  memset(M,0,sizeof(M));
  for(int j=0;j<V;j++)for(int b=0;b<K;b++)
    M[j][b]=raw[(j*nrow+i)*K+b];
  if(mode==1){
   for(int b=0;b<K;b++){
    for(int j=0;j<V;j++)q[j]=M[j][b];
    shift(q,V-1,3);
    for(int j=0;j<V;j++)M[j][b]=q[j];
   }
  }
  for(int j=0;j<V;j++){
   memset(q,0,sizeof(q));bool nonzero=false;
   for(int b=0;b<K;b++)if(M[j][b]){
    int u=b+(mode?11-j:0);
    C(u>=0&&u<nb);q[u]=M[j][b];nonzero=true;
   }
   if(!nonzero)continue;
   if(mode==1)for(int h=0;h<j;h++){
    C(q[B-1]==0);
    for(int k=B-1;k>=1;--k)addm(q[k],-q[k-1],3);
   }
   scale(q,nb-1,4);unit(q,nb-1);
   for(int k=0;k<nb;k++)A[k*n+j*nrow+i]=q[k];
  }
 }
 return A;
}
// 0 unchanged, 1 [0,1], 2 [1,3], 3 [1,9/8], 4 [1,5/4], 5 [0,1/2], 6 [1/2,5/4], 7 [1,infty), 8 [1/2,1]
void transform(Z* a,int d,int step,int code){
 Z q[V];
 for(int l=0;l<n;l+=(d+1)*step)for(int i=l;i<l+step;i++){
  for(int j=0;j<=d;j++)q[j]=a[i+j*step];
  if(code==5||code==6||code==8)scale(q,d,1);
  if(code!=1&&code!=5)shift(q,d,1);
  if(code==2)for(int j=0;j<=d;j++)q[j]=scaled(q[j],j);
  if(code==3)scale(q,d,3);
  if(code==4)scale(q,d,2);
  if(code==6){
   scale(q,d,1);
   for(int j=1;j<=d;j++)for(int k=0;k<j;k++){Z t=q[j];addm(q[j],t,2);}
  }
  if(code!=7)unit(q,d);
  for(int j=0;j<=d;j++)a[i+j*step]=q[j];
 }
}
struct Def{int i;double f;};
long long countneg=0,countbad=0,total=0;
int best(Z* a,int i,double& cost){
 int v=i/nrow,t=(i/5)%9,x=i%5,step=0;
 double cand=0;
 for(int j=0;j<=1;j++)for(int k=-1;k<=1;++k)for(int l=-1;l<=1;++l){
  int s=j*nrow+5*k+l;
  if(s<=0|| (j&&(!v||v==22)) || (k&&(!t||t==8)) || (l&&(!x||x==4)))continue;
  if(a[i-s]<=0||a[i+s]<=0)continue;
  double y=sqrt((double)a[i-s])*sqrt((double)a[i+s]);
  if(y>cand){cand=y;step=s;}
 }
 cost=cand?-(double)a[i]/(2*cand):2;
 return step;
}
__attribute__((noinline)) bool valid(Z a,Z b,Z c){return 4*Big(a)*b>=Big(c)*c;}
int checked=0; int prove(Z* A,int b,int v,int t,int x,int mode){
 std::vector<Def> negative;
 for(int i=0;i<n;i++)if(A[i]<0){double f;best(A,i,f);negative.push_back({i,f});}
 std::sort(negative.begin(),negative.end(),[](auto a,auto b){return a.f>b.f;});
 int bad=0;
 for(auto y:negative){
  int i=y.i;double f;int s=best(A,i,f);bool ok=false;
  if(s&&f<=1.001){
   Z a=A[i-s],c=A[i+s];int u=std::min(65536,1+int(f*65536));
   Z m=a-((a*(65536-u))>>16),p=c-((c*(65536-u))>>16);
   C(m>=0&&m<=a&&p>=0&&p<=c);
   if(valid(m,p,A[i])){A[i-s]-=m;A[i+s]-=p;A[i]=0;ok=true;}
  }
  if(!ok){
   if(bad==0 && countbad<100)printf("UNCOVERED b=%d box=%d,%d,%d at %d,%d,%d,%d,%d ratio=%.6g\n",b,v,t,x,i/nrow,i%nrow/180,(i/45)%4,i/5%9,i%5,f);
   bad++;
  }
 }
 total+=n;countbad+=bad;countneg+=negative.size();
 bool pos=false;
 for(int i=0;i<n&&!pos;i++)pos=A[i]>0;

 C(pos);
 if(b==(mode?B:K)-1){
  for(int e:{0,11,22})for(int r:{0,1})for(int z:{0,3})
  for(int u:{0,4,8})for(int a:{0,2,4}){
   if((mode==0&&v==1&&e==0)||(mode==2&&e==22)||(t==1&&u==0)||((x==1||x==5)&&a==0))continue;
   bool flat=(mode==0 && e==(v==1?22:0) && r==0 && u==(t==1?8:0) && a==(x==1?4:0));
   int ix=e*nrow+180*r+45*z+5*u+a;
   C(flat||A[ix]>0);
   if(!flat)checked++;
  }
 }
 return bad;

}
int main(int argc,char**argv){
 C(argc==3);unsigned short endian=1;C(*(unsigned char*)&endian==1);int mode=atoi(argv[1]),damp=atoi(argv[2]);
 C(mode>=0&&mode<=2&&damp>=0&&damp<=1&& (mode||damp));
 int nb=mode?B:K; nr=damp?14:10;nrow=nr*180;n=V*nrow;
 S* raw=(S*)calloc(n*K,sizeof(S));C(raw);
 FILE* f=fopen(damp?"d1.bin":"d0.bin","rb");C(f);
 C(fread(raw,sizeof(S),n*K,f)==n*K&&fgetc(f)==EOF);fclose(f);
 auto A=build(mode,nb,raw);free(raw);auto M=block(),N=block(),P=block();
 printf("mode %d damp %d build %.3f\n",mode,damp,now());fflush(stdout);
 for(int b=0;b<nb;b++){

  Z* a=A+b*n;
  transform(a,nr-1,180,1);transform(a,3,45,1);
  for(int v=(mode==2?7:1);v<=(mode==2?7:mode==1?1:2);v++){
   memcpy(M,a,n*sizeof(Z));transform(M,V-1,nrow,v);
   for(int t:{1,3}){
    memcpy(N,M,n*sizeof(Z));transform(N,8,5,t);
    for(int x:{1,4,5,6,8}){
     if(mode==0 ? x>=5 : damp ? x!=5 : mode==1 ? (x!=4 && x!=8) : x!=6)continue;
     memcpy(P,N,n*sizeof(Z));transform(P,4,1,x);
     prove(P,b,v,t,x,mode);
    }
   }
  }
  if(b%20==0){printf("b=%d count=%lld paid=%lld bad=%lld %.2f\n",b,total,countneg,countbad,now());fflush(stdout);}
 }
 printf("end count=%lld paid=%lld bad=%lld %.2f\n",total,countneg,countbad,now());C(!countbad&&checked>0);printf("faces %d\n",checked);
}
