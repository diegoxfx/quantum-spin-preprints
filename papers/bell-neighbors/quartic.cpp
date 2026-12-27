#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#define ensure(cond) do{if(!(cond)){printf("invalid line %d\n",__LINE__);exit(2);}}while(0)
using I=_BitInt(384);
using K=_BitInt(768);
using i64=int64_t;
using i128=__int128;
static constexpr int M=36;
static i64 C[M][M];
struct Term { int v,e,t,u,x,r,b; i64 c; };
struct Poly { int d[6];int n; i64 den; Term *a; };
static i128 power(int b,int n){i128 s=1;while(n-->0)s*=b;return s;}
static Poly source(const char *name,int m){
 char file[256];sprintf(file,"%s%d.txt",name,m);
 FILE *f=fopen(file,"r");ensure(f);
 Poly p;long long v;
 ensure(fscanf(f,"%lld %d",&v,&p.n)==2);p.den=v; ensure(v>0&&v<(1LL<<28)&&p.n>0&&p.n<(1<<18));
 for(int k=0;k<6;k++)ensure(fscanf(f,"%d",&p.d[k])==1);
 p.a=(Term*)calloc(p.n,sizeof(Term));ensure(p.a);
 for(int k=0;k<p.n;k++){auto &q=p.a[k];
  ensure(fscanf(f,"%d %d %d %d %d %d %d %lld",&q.v,&q.e,&q.t,&q.u,&q.x,&q.r,&q.b,&v)==8);q.c=v;
  ensure(q.b>=0&&q.b<=4&&q.v>=0&&q.e>=0&&q.t>=0&&q.u>=0&&q.x>=0&&q.r>=0);
  ensure(v>-(1LL<<46)&&v<(1LL<<46));}
 fclose(f);return p;
}
// Contiguous index [u,t,r,e,x]
static int V,E,T,U,X,R;
static int idx(int u,int t,int r,int e,int x){return ((((u*T+t)*R+r)*E+e)*X+x);}
static void act(I *a,int n,int step,int size,i64 B[M][M]){
 I v[M];
 for(int off=0;off<size;off+=step*n)for(int d=0;d<step;d++){
  I *q=a+off+d; int z=0;
  for(int k=0;k<n;k++){v[k]=q[k*step];z|=(v[k]!=0);}
  if(!z)continue;
  for(int k=0;k<n;k++){
   I s=0;for(int j=0;j<n;j++)if(B[k][j])s+=v[j]*B[k][j];q[k*step]=s;
  }
 }
}
// Bernstein conversion without binomial factors in the basis.
static void convert(I *a,Poly p,int h,int harmonic,i64 common,int bb,int shift){
 int size=U*T*R*E*X;memset(a,0,size*sizeof(I));if(!p.n)return;
 int nE=E-1-(harmonic==1),nX=X-1-(harmonic==1);
 ensure(common%p.den==0);
 i128 scale[M];
 for(int i=0;i<=h;i++)scale[i]=power(4,i)*power(5,V-1-i)*C[V-1-i][h-i];
 for(int i=0;i<p.n;i++){
  auto q=p.a[i];if(q.b!=bb)continue;q.v+=shift;ensure(q.v<V);if(q.v>h)continue;
  ensure(q.x<=nX&&q.e<=nE&&q.r<R&&q.u<U&&q.t+U-1-q.u<T);
  a[idx(q.u,q.t,q.r,q.e,q.x)]+=(I)scale[q.v]*q.c*(common/p.den);
 }
 i64 B[M][M]={};
 for(int u=0;u<U;u++){
  for(int k=0;k<T;k++)for(int l=0;l<T;l++){
   i64 w=0;
   for(int b=0;l+b<=k&&b<=U-1-u;b++)w+=C[U-1-u][b]*C[T-1-l-b][k-l-b];
   B[k][l]=w;
  }
  act(a+u*T*R*E*X,T,R*E*X,T*R*E*X,B);
 }
 for(int k=0;k<E;k++)for(int l=0;l<E;l++){
  i64 w=0;
  for(int b=0;b<=k&&b<=l&&l<=nE;b++)w+=((l-b)&1?-1:1)*C[l][b]*C[nE-l][k-b];
  B[k][l]=w;
 }
 act(a,E,X,size,B);
 for(int k=0;k<X;k++)for(int l=0;l<X;l++)B[k][l]=l<=k&&l<=nX?C[nX-l][k-l]:0;
 act(a,X,1,size,B);
 for(int k=0;k<R;k++)for(int l=0;l<R;l++)
  B[k][l]=l<=k?(i64)(C[R-1-l][k-l]*power(5,l)*power(6,R-1-l)):0;
 act(a,R,E*X,size,B);
 for(int k=0;k<U;k++)for(int l=0;l<U;l++){
  i64 w=0;
  for(int j=0;j<=l&&j<=k;j++)w+=C[l][j]*power(4,l-j)*power(9,U-1-l+j)*C[U-1-l][k-j];
  B[k][l]=w;
 }
 act(a,U,T*R*E*X,size,B);
}
static I absI(I q){return q<0?-q:q;}
struct Slice { I w[3][132]; };
// First check using geometric means on both diagonals.
static bool coarse(Slice &q,bool strict){
 I y[132];
 for(int k=0;k<E*X;k++){
  y[k]=q.w[0][k]-2*absI(q.w[2][k]);
  if(y[k]<(strict?1:0))return false;
 }
 for(int i=0;i<E-1;i++)for(int j=0;j<X-1;j++){
  int k=i*X+j;
  I b=4*q.w[1][k]; K bb=(K)b*b;
  if(bb>(K)y[k]*y[k+X+1]||bb>(K)y[k+1]*y[k+X])return false;
 }
 return true;
}
struct Diagnostics{int count=0,failed=0,recheck=0;};
static bool fine(Slice &q,bool strict){
 // Split each transformed angular coordinate in half.
 for(int row=0;row<2;row++)for(int col=0;col<2;col++){
  int n=2*E-2,m=2*X-2;
  for(int h=0;h<=n;h++){
   I line[3][M]={};
   for(int i=0;i<E;i++)for(int j=0;j<X;j++){
    int k=i*X+j,r=row?n-2*i:2*i,c=col?m-2*j:2*j;
    if(r<=h){
      line[0][c]+=q.w[0][k]*C[n-r][h-r];
      line[2][c]+=q.w[2][k]*C[n-r][h-r];
    }
    r+=row?-1:1;c+=col?-1:1;
    if(i<E-1&&j<X-1&&r<=h)line[1][c]+=q.w[1][k]*C[n-r][h-r];
   }
   for(int k=0;k<=m;k++){
    I a=0,b=0,c=0;
    for(int j=0;j<=k;j++){
     a+=line[0][j]*C[m-j][k-j];b+=line[1][j]*C[m-j][k-j];c+=line[2][j]*C[m-j][k-j];
    }
    if(a-2*c-2*absI(b)<(strict?1:0)||a+2*c-4*absI(b)<(strict?1:0))return false;
   }
  }
 }
 return true;
}
static bool pass(Slice &q,bool strict,Diagnostics *d){
 if(coarse(q,strict))return true;
 d->recheck++;
 return fine(q,strict);
}

static void scan(){
 const char *name="dual";
 Poly pp[3]={source(name,0),source(name,1),source(name,2)};
 V=35;E=9;T=21;U=9;X=9;R=13;int size=U*T*R*E*X;
 I *a[3][5][5];for(auto &q:a)for(auto &v:q)for(auto &r:v){r=(I*)calloc(size,sizeof(I));ensure(r);}
 Diagnostics stats[13]={};
 for(int h=0;h<V;h++){
  for(int k=0;k<3;k++)for(int bb=0;bb<5;bb++)for(int z=0;z<=bb;z++)convert(a[k][bb][z],pp[k],h,k,pp[0].den,bb,z);
  // Coefficients on the three intervals for the dual multiplier.
  for(int indx=0;indx<13;indx++){
   int w[5][5]={};
   for(int t=0;t<=4;t++)for(int z=0;z<=t;z++){
    if(indx<=4)w[t][z]=t<=indx?C[4-t][indx-t]*C[t][z]*(z%2?-1:1):0;
    else if(indx<=8){int m=indx-4;
     for(int j=0;j<=z&&j<=m;j++)w[t][z]+=C[t][z]*C[z][j]*C[4-z][m-j]*((z-j)%2?-1:1);
    }else w[t][z]=t>=indx-8+z?C[t][indx-8]*C[t-indx+8][z]:0;
   }
   auto &d=stats[indx];
   for(int u=0;u<U;u++)for(int t=0;t<T;t++)for(int r=0;r<R;r++){
    Slice q={};
    for(int k=0;k<3;k++)for(int j=0;j<5;j++)for(int z=0;z<=j;z++)if(w[j][z]){
     I *b=a[k][j][z]+idx(u,t,r,0,0);
     for(int i=0;i<E*X;i++)q.w[k][i]+=b[i]*w[j][z];
    }
    d.count++;
    if(!pass(q,false,&d)){
     if(d.failed++<6)printf("bad %d v=%d u=%d t=%d l=%d\n",indx,h,u,t,r);
    }
   }
  }
  if(h%5==0||h==V-1){printf("v=%d",h);for(auto &d:stats)printf(" %d/%d",d.failed,d.recheck);printf("\n");fflush(stdout);}
 }
 for(auto &d:stats)ensure(d.failed==0&&d.count==V*U*T*R);
 for(auto &q:a)for(auto &v:q)for(auto &r:v)free(r);
 for(auto &q:pp)free(q.a);
}
int main(){
 for(int i=0;i<M;i++){C[i][0]=1;for(int j=1;j<=i;j++)C[i][j]=C[i-1][j-1]+C[i-1][j];}
 scan();
}
