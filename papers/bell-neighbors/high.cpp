#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#define ensure(x) do{if(!(x)){printf("problem %d\n",__LINE__);exit(2);}}while(0)
using i64=int64_t;

constexpr int M=64;
struct Term {i64 c; unsigned char w,q,y,r,h,l,m;};
struct Poly {int n,d[8],den;Term *p;};
struct File{
 char *b;
 int64_t read(){while(*b>0&&*b<=32)b++;
 bool neg=(*b=='-');b+=neg;uint64_t z=0;
 ensure(*b>='0'&&*b<='9');
 do{z=10*z+(*b-'0');b++;}while(*b>='0'&&*b<='9');
 ensure(z<(1ull<<63));return neg?-i64(z):i64(z);}
};
static int low=100,high=0,exp3=0;
static Poly source(const char *name,int index){
 char file[96];sprintf(file,"%s%d.dat",name,index);
 FILE *g=fopen(file,"rb");ensure(g);fseek(g,0,SEEK_END);size_t n=ftell(g);rewind(g);
 ensure(n>0&&n<(1u<<28));char *bytes=(char*)calloc(n+1,1);
 ensure(bytes);ensure(fread(bytes,1,n,g)==n);fclose(g);File f{bytes};Poly a;
 f.read();f.read();a.den=f.read();a.n=f.read();ensure(a.n>0&&a.n<(1<<22));
 for(int k=0;k<8;k++){a.d[k]=f.read();ensure(a.d[k]>=0&&a.d[k]<M);}
 ensure(a.den==1);
 a.p=(Term*)calloc(a.n,sizeof(Term));ensure(a.p);
 for(int k=0;k<a.n;k++){
  int u[8];
  for(int j=0;j<8;j++){int z=f.read();ensure(z>=0&&z<=a.d[j]&&z<M);u[j]=z;}
  ensure(u[6]==0);i64 c=f.read();auto &t=a.p[k];
  t.c=c;t.w=u[0];t.q=u[1];t.y=u[2];t.r=u[3];t.h=u[4];t.l=u[5];t.m=u[7];
  int w=t.w+t.q+t.r;
  if(w<low)low=w;
  if(w>high)high=w;
  if(w+t.w>exp3)exp3=w+t.w;
 }
 free(bytes);return a;
}

using I=_BitInt(384);
using K=_BitInt(832);
using I2=_BitInt(192);
static i64 C[M][M],T[7][11][M];
static int Q,Y,R,H,L,D,N,J;
static int idx(int q,int y,int r,int h){return (((q*Y+y)*R+r)*H+h);}
// Use partial sums for conversion to the unscaled Bernstein basis.
static void pascal(I *a,int width,int n){
 for(int i=0;i<J;i+=width*n)for(int j=0;j<width;j++){
  I *p=a+i+j, row[M];int z=0;
  for(int k=0;k<n;k++){row[k]=p[k*width];z|=(row[k]!=0);}
  if(!z)continue;
  for(int l=0;l<n-1;l++)for(int t=1;t<n-l;t++)row[t]+=row[t-1];
  for(int k=0;k<n;k++)p[k*width]=row[k];
 }
}
// Take index z on the first axis and apply the five remaining transformations.
static void convert(Poly p,int z,int b,I *dest,I *tmp,int den){
 memset(dest,0,J*sizeof(I));if(!p.n)return;
 int M0=D+1,L0=N+1;int nt=M0*L0;
 memset(tmp,0,(J/L)*nt*sizeof(I));
 I2 scales[M][M]={};ensure(den%p.den==0);
 for(int w=low;w<=z+low;w++)for(int v=0;v<=w&&v+w<=exp3;v++){
  I2 a=C[high-w][z+low-w]*(den/p.den);
  for(int m=v+w;m<exp3;m++)a*=3;
  scales[w][v]=a<<v;
 }
 for(int k=0;k<p.n;k++){
  auto t=p.p[k];int w=t.w+t.q+t.r;if(w>z+low)continue;
  ensure(t.q<Q&&t.y<Y&&t.r<R&&t.h<H-(b==1)&&t.l<L0&&t.m<M0);
  tmp[idx(t.q,t.y,t.r,t.h)*nt+t.m*L0+t.l]+=(I)scales[w][t.w]*t.c;
 }
 for(int k=0;k<J/L;k++){
  I *q=tmp+k*nt,*s=dest+k*L;
  for(int m=0;m<M0;m++)for(int t=0;t<L0;t++)if(q[m*L0+t]){
   I x=q[m*L0+t];
   for(int i=t;i<L;i++)s[i]+=x*T[m][t][i];
  }
 }
 if(b!=1)pascal(dest,L,H);else {
  for(int i=0;i<J;i+=L*H)for(int j=0;j<L;j++){
   I *p=dest+i+j;
   for(int a=0;a<H-2;a++)for(int k=1;k<H-1-a;k++)p[k*L]+=p[(k-1)*L];
  }
 }
 pascal(dest,L*H,R);pascal(dest,L*H*R,Y);pascal(dest,L*H*R*Y,Q);
}
static I absI(I x){return x<0?-x:x;}
// Check the whole polynomial in h if the coefficient test fails.
static bool uni(I *x,I *b,I *s){
 K out[M]={};
 for(int i=0;i<H;i++)for(int j=0;j<H;j++){
  out[i+j]+=3*(K)x[i]*s[j];
  if(i<H-1&&j<H-1)out[i+j+1]-=16*(K)b[i]*b[j];
 }
 for(int t=0;t<=20;t++){
  int n=2*(H-1)+t;bool ok=true;
  for(int i=0;i<=n;i++)if(out[i]<0){ok=false;break;}
  if(ok)return true;
  for(int i=n+1;i>0;i--)out[i]+=out[i-1];
 }
 return false;
}
static void scan(const char *name){
 low=100;high=exp3=0;
 Poly a[3]={source(name,0),source(name,1),{}};
 if(name[0]!='A')a[2]=source(name,2);
 auto d=a[0].d;Q=d[1]+1;Y=d[2]+1;R=d[3]+1;H=d[4]+1;N=d[5];D=d[7];L=N+3*D+1;J=Q*Y*R*H*L;
 ensure(Q<=18&&Y<=17&&R<=12&&H<=11&&N<=10&&D<=6&&L<=29);
 ensure(exp3<=79&&high-low<=49&&high<M);
 ensure(Q>0&&Y>0&&R>0&&H>=2);
 I *p[3];for(auto &t:p){t=(I*)calloc(J,sizeof(I));ensure(t);}
 I *last=(I*)calloc(J,sizeof(I)),*tmp=(I*)calloc(J/L*(D+1)*(N+1),sizeof(I));
 ensure(last&&tmp);
 memset(T,0,sizeof(T));
 for(int m=0;m<=D;m++){
  i64 q[M]={};q[0]=1;
  for(int i=0;i<D-m;i++)q[0]*=7;
  for(int i=0;i<m;i++)for(int j=2*m;j>=0;j--)q[j]=7*q[j]+(j>0?12*q[j-1]:0)+(j>1?3*q[j-2]:0);
  for(int l=0;l<=N;l++)for(int k=0;k<=2*m;k++)for(int j=0;j<=L-1-3*m-l;j++)T[m][l][j+l+k]+=q[k]*C[L-1-3*m-l][j];
 }
 int neg=0,bad=0,strict=0,extra=0;
 for(int z=high-low;z>=0;z--){
  for(int k=0;k<3;k++)convert(a[k],z,k,p[k],tmp,1);
  for(int k=0;k<J;k++){
   I y=p[0][k]-2*absI(p[2][k]);p[0][k]=y;
   if(y<0){if(neg++<16)printf("negative z=%d q=%d y=%d r=%d h=%d l=%d\n",z,k/L/H/R/Y,k/L/H/R%Y,k/L/H%R,k/L%H,k%L);}
  }
  for(int q=0;q<Q;q++)for(int y=0;y<Y;y++)for(int r=0;r<R;r++)for(int h=0;h<H-1;h++)for(int l=0;l<L;l++){
   int k=idx(q,y,r,h)*L+l;
   // Switch the assignment of the square root of Q for one index family.
   bool special=name[0]=='P'&&z==0&&r==0;
   auto aa=[&](int a){
    int p0=idx(q,y,r,a)*L+l;
    I d=p[0][p0];if(special&&q+1<Q)d+=p[0][idx(q+1,y,r,a)*L+l];return d;
   };
   auto cc=[&](int a){
    int p0=idx(q,y,r,a)*L+l;
    I d=p[0][p0]+last[p0];
    if(y+1<Y){p0=idx(q,y+1,r,a)*L+l;d+=p[0][p0]+last[p0];}
    if(!special&&q+1<Q){
     p0=idx(q+1,y,r,a)*L+l;d+=p[0][p0]+last[p0];
     if(y+1<Y){p0=idx(q+1,y+1,r,a)*L+l;d+=p[0][p0]+last[p0];}
    }
    return d;
   };
   I x=aa(h),s=cc(h+1),b=p[1][k];
   if(16*(K)b*b>3*(K)x*s){
    I xx[M]={},bb[M]={},ss[M]={};
    for(int a=0;a<H;a++){
      int e=idx(q,y,r,a)*L+l;
      xx[a]=aa(a);bb[a]=p[1][e];ss[a]=cc(a);
    }
    extra++;
    if(uni(xx,bb,ss))continue;
    if(bad++<16)printf("bad z=%d q=%d y=%d r=%d h=%d l=%d\n",z,q,y,r,h,l);}
  }
  if(z==high-low&&name[0]!='P'){
   for(int k=0;k<J;k++)if(k/L%H==0||k/L%H==H-1)strict+=p[0][k]<=0;
  }
  memcpy(last,p[0],J*sizeof(I));
  if(z%10==0||z==high-low){
   printf("%s %d negative %d failed %d strict failures %d secondary %d\n",name,z,neg,bad,strict,extra);
   fflush(stdout);
  }
 }
 ensure(!neg&&!bad&&!strict&&(name[0]=='P'||!extra));
 printf("%s %d sign checks and %d pair checks\n",name,(high-low+1)*J,(high-low+1)*(J/H)*(H-1));
 for(int k=0;k<3;k++){free(a[k].p);free(p[k]);}free(last);free(tmp);
}
int main(){
 for(int n=0;n<M;n++){C[n][0]=1;for(int i=1;i<=n;i++)C[n][i]=C[n-1][i-1]+C[n-1][i];}
 scan("A");scan("D");scan("P");
}
