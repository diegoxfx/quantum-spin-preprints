// Verification of the annulus. Floating point only proposes multipliers.
// Adapted from bell-plateau/loc/verify.cpp.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
using I=long long;
using Z=__int128;
constexpr int N=165,depthLimit=58;
constexpr I U=1ll<<40,S=1ll<<46,margin=1ll<<16;
constexpr int COLUMNS=1;
struct Mat{I a[16];};
struct Vec{I x,y;};
struct Basis{Mat M[7];};
struct Buf{Basis b[N][COLUMNS];};
struct Coord{I p[4][3];};
struct Border{I t,u,b,d;};
struct Params{I m,g,h;};
struct Fac{I w[7];};
static_assert(sizeof(I)==8 && sizeof(int)==4 && sizeof(Z)==16, "unsupported integer sizes");
static_assert(sizeof(Buf)==165*7*16*8*COLUMNS && (-1LL>>1)==-1 && (Z(-1)>>1)==-1, "layout and signed shift");
static FILE *cert=nullptr;
static int maps[12][N][19];
static Buf*tmp[depthLimit+1];
static long long nodes=0,checked=0,leaves=0,pruned=0;
static int deepest=0;
[[noreturn]] void bad(int line){fprintf(stderr,"FAIL line %d node %lld at offset %ld, %lld checks\n",line,nodes,cert?ftell(cert):-1L,checked);exit(1);}
#define CHECK(a) do{if(!(a))bad(__LINE__);}while(0)
static I mid(I a,I b){CHECK(!((a+b)&1));return (a+b)/2;}
static void split(const Buf&in,Buf&out,int a,int b){
 const int id=3*a+b-(b>a);
 for(int j=0;j<N;j++){
    int*p=maps[id][j];int d=p[0];
    for(int col=0;col<COLUMNS;col++) for(int k=0;k<7;k++)for(int l=0;l<16;l++){
        I w=0;
        for(int i=0;i<=d;i++)w+=in.b[p[1+2*i]][col].M[k].a[l]*p[2+2*i];
        out.b[j][col].M[k].a[l]=w>>d;
    }
 }
}
static bool outside(const Coord&C){
 // coordinates use units 1/(5 U)
 Z lo=0,hi=0;
 for(int k=0;k<3;k++){
    I mn=9*U,mx=0;
    for(int i=0;i<4;i++){I z=llabs(C.p[i][k]);if(mn>z)mn=z;if(mx<z)mx=z;}
    lo+=Z(mn)*mn;hi+=Z(mx)*mx;
 }
 return lo>20*Z(U)*U;
}
static inline int index(int i,int j){return 4+2*((i==0?0:i==1?3:5)+j-i-1);}
static inline Vec elem(const Mat&A,int i,int j){
 if(i==j)return {A.a[i],0};
 if(i>j){int k=index(j,i);return {A.a[k],-A.a[k+1]};}
 int k=index(i,j);return {A.a[k],A.a[k+1]};
}
static inline I safe(Z x){CHECK(x<(Z(1)<<61)&&x>-(Z(1)<<61));return I(x);}
static inline bool positive(Mat A){
 constexpr int d[4]={3,1,2,0};
 for(int i=0;i<4;i++)A.a[i]-=margin;
 for(int j=0;j<4;j++){
    const int p=d[j];const I den=A.a[p];if(den<=0)return false;
    for(int k=0;k<4;k++){
        if(k==p||A.a[k]<=-(1ll<<62))continue;
        Vec u=elem(A,k,p);
        Z a=Z(u.x)*u.x+Z(u.y)*u.y;
        A.a[k]=safe(Z(A.a[k])-a/den-8);
        if(A.a[k]<=0)return false;
        for(int l=k+1;l<4;l++){
            if(l==p||A.a[l]<=-(1ll<<62))continue;
            Vec v=elem(A,l,p);
            int ii=index(k,l);
            A.a[ii]=safe(Z(A.a[ii])-(Z(u.x)*v.x+Z(u.y)*v.y)/den);
            A.a[ii+1]=safe(Z(A.a[ii+1])-(Z(u.y)*v.x-Z(u.x)*v.y)/den);
        }
    }
    A.a[p]=-(1ll<<62);
 }
return true;
}
#include <math.h>
#include <string.h>
constexpr I W=1024;
static long long solves,panels;
static int levelmax;
static inline bool trytest(const Mat&M,I m){
 if(m<0 || m>(I(1)<<58))return false;
 Mat A=M; A.a[1]-=m; A.a[2]-=m; A.a[8]-=m;
 checked++;
 return positive(A);
}
static inline bool solve(const Basis&f,I t,I t2,I l,I l2){
 solves++;
 I coeff[]={U,l*W*W*W,l2*W*W,l*t*W*W,l2*t*W,l*t2*W,l2*t2};
 Mat M;
 for(int i=0;i<16;i++){
  Z sum=0;for(int j=0;j<7;j++)sum+=Z(coeff[j])*f.M[j].a[i];
  M.a[i]=safe(sum>>40);
 }
 if(M.a[0]<=margin||M.a[3]<=margin)return false;
 if(trytest(M,0))return true;
 double a[16];for(int i=0;i<16;i++)a[i]=double(M.a[i])/S;
 CHECK(M.a[9]==0&&M.a[13]==0&&M.a[15]==0);
 double Q=a[3],L=a[12]/Q,R=a[14]/Q,A=a[1]-a[12]*L,B=a[2]-a[14]*R,
  C=a[10]-a[12]*R,F=a[11],c2=C*C+F*F;
 double hi=(A+B-sqrt((A-B)*(A-B)+4*c2))*.5;
 if(hi<=0)return false;
 double lo=0,m=0;
 for(int it=0;it<50;it++){
   double h=m-a[8],u=A-m,v=B-m,x=a[4]+h*L,y=-a[5],z=a[6]+h*R,w=-a[7];
   double D=u*v-c2;
   if(D<=0)return false;
   double X=(v*x-C*z+F*w)/D,Y=(v*y-C*w-F*z)/D,Z0=(u*z-C*x-F*y)/D,T=(u*w-C*y+F*x)/D;
   double val=a[0]-h*h/Q-X*x-Y*y-Z0*z-T*w;
   if(val>0&&m>=0&&m<4096&&trytest(M,I(m*S)))return true;
   double der=-2*(h/Q+L*X+R*Z0)-X*X-Y*Y-Z0*Z0-T*T;
   if(der>0)lo=m;else hi=m;
   if(hi-lo<1.e-12)return false;
   X+=L;Z0+=R;
   double curv=2/Q+2*(v*(X*X+Y*Y)+u*(Z0*Z0+T*T)-2*(C*(X*Z0+Y*T)+F*(Y*Z0-X*T)))/D;
   double b=m+der/curv;
   m=it<10&&b>lo&&b<hi?b:(lo+hi)*.5;
 }
 return false;
}
static bool DIAG;
static bool panel(const Basis&f,int a,int b,int c,int d,bool small,int depth=0){
 CHECK((a+b)%2==0&&(c+d)%2==0);panels++;
 if(small&&a>=W-W/32&&b<=W+W/32&&c>=W-W/16&&d<=W+W/16)return true;
 if(!solve(f,a,I(a)*a,c,I(c)*c)||!solve(f,b,I(b)*b,c,I(c)*c)||!solve(f,a,I(a)*a,d,I(d)*d)||!solve(f,b,I(b)*b,d,I(d)*d)){
  if(small&&a<W+W/32&&b>W-W/32&&c<W+W/16&&d>W-W/16){
   int m=(a+b)/2,n=(c+d)/2;
   if(2*(b-a)>=d-c)return panel(f,a,m,c,d,small)&&panel(f,m,b,c,d,small);
   return panel(f,a,b,c,n,small)&&panel(f,a,b,n,d,small);
  }
  if(DIAG)printf("FAIL CORNER %d %d %d %d\n",a,b,c,d);
  return false;
 }
 int m=(a+b)/2,n=(c+d)/2;
 bool tt=solve(f,m,I(a)*b,c,I(c)*c)&&solve(f,m,I(a)*b,d,I(d)*d);
 bool ll=solve(f,a,I(a)*a,n,I(c)*d)&&solve(f,b,I(b)*b,n,I(c)*d);
 if(tt&&ll&&solve(f,m,I(a)*b,n,I(c)*d))return true;
 bool cut=(!tt&&ll)||((tt==ll)&&2*(b-a)>=d-c);
 if(d-c<=2)cut=true;else if(b-a<=2)cut=false;
 if(cut&&b-a>2)return panel(f,a,m,c,d,small,depth+1)&&panel(f,m,b,c,d,small,depth+1);
 if(!cut&&d-c>2)return panel(f,a,b,c,n,small,depth+1)&&panel(f,a,b,n,d,small,depth+1);
 if(DIAG)printf("MINIMUM PANEL %d %d %d %d\n",a,b,c,d);
 return false;
}
static void tree(const Buf&f,const Coord&C,int dep){
 CHECK(dep<=depthLimit);
 nodes++;if(nodes%50000==0){printf("%lld %lld %.2f\n",nodes,solves,clock()/double(CLOCKS_PER_SEC));fflush(stdout);}if(dep>deepest)deepest=dep;
 if(outside(C)){pruned++;return;}
 bool small=true;
 for(auto&p:C.p)for(I v:p)if(llabs(v)>5*U/64)small=false;
 int fail=-1;
 for(int j=0;j<N;j++){
   if(!panel(f.b[j][0],0,2*W,0,2*W,small)){fail=j;break;}
 }
 if(fail<0){leaves++;return;}
 int a=0,b=0;Z len=0;
 for(int i=0;i<4;i++)for(int j=i+1;j<4;j++){
    Z l=0;for(int k=0;k<3;k++){Z x=C.p[i][k]-C.p[j][k];l+=x*x;}
    if(l>len){len=l;a=i;b=j;}
 }
 if(dep>=50){
    for(auto&p:C.p)printf("%.8f %.8f %.8f\n",p[0]/double(5*U),p[1]/double(5*U),p[2]/double(5*U));
    DIAG=true;panel(f.b[fail][0],0,2*W,0,2*W,small);fflush(stdout);bad(__LINE__);
 }
 if(!tmp[dep])tmp[dep]=(Buf*)malloc(sizeof(Buf));
 for(int j=0;j<2;j++){
    Coord D=C;int p=j?b:a;
    for(int k=0;k<3;k++)D.p[p][k]=mid(C.p[a][k],C.p[b][k]);
    CHECK(tmp[dep]);split(f,*tmp[dep],p,j?a:b);tree(*tmp[dep],D,dep+1);
 }
}
int main(int argc,char**argv){
 FILE*fp=fopen("maps.bin","rb");CHECK(fp&&fread(maps,sizeof(maps),1,fp)==1);fclose(fp);
 for(auto&block:maps)for(auto&p:block){
    CHECK(p[0]>=0&&p[0]<=8);int total=0;
    for(int i=0;i<=p[0];i++){CHECK(p[1+2*i]>=0&&p[1+2*i]<N&&p[2+2*i]>=0);total+=p[2+2*i];}
    CHECK(total==(1<<p[0]));
 }
 Buf*f=(Buf*)malloc(sizeof(Buf));CHECK(f);
 for(int sign=-1;sign<=1;sign+=2){
    fp=fopen(sign==1?"int1.bin":"int-1.bin","rb");CHECK(fp);
    for(int angle=0;angle<=32;angle++){
     CHECK(fread(f,sizeof(Buf),1,fp)==1);


     for(auto&row:f->b)for(auto&b:row)for(auto&m:b.M)for(I x:m.a)CHECK(x>=-64*S&&x<=64*S);
     Coord C={{{0,0,0},{8*U*sign,0,0},{0,8*U,0},{0,0,8*U}}};
     tree(*f,C,0);
     printf("OK sign %d angle %d cumulative nodes %lld checks %lld leaves %lld pruned %lld depth %d solves %lld panels %lld time %.2f\n",sign,angle,nodes,checked,leaves,pruned,deepest,solves,panels,clock()/double(CLOCKS_PER_SEC));fflush(stdout);
    }
    fclose(fp);
 }
}
