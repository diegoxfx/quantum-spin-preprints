// Verification of the annulus. No floating-point arithmetic in the proof.
// The clock readings in the progress messages are diagnostics only.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <time.h>
using I=long long;
using Z=__int128;
constexpr int N=165,depthLimit=58;
constexpr I U=1ll<<40,S=1ll<<48,margin=1ll<<23;
constexpr int COLUMNS=13;
struct Mat{I a[16];};
struct Vec{I x,y;};
struct Basis{Mat M[15];};
struct Buf{Basis b[N][COLUMNS];};
struct Coord{I p[4][3];};
struct Border{I t,u,b,d;};
struct Params{I m,g,h;};
struct Fac{I w[15];};
static_assert(sizeof(I)==8 && sizeof(int)==4 && sizeof(Z)==16, "unsupported integer sizes");
static_assert(sizeof(Buf)==165*15*16*8*COLUMNS && (-1LL>>1)==-1, "layout and signed shift");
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
    for(int col=0;col<COLUMNS;col++) for(int k=0;k<15;k++)for(int l=0;l<16;l++){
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
 return lo>20*Z(U)*U||1025*hi<25*Z(U)*U;
}
static inline int index(int i,int j){return 4+2*((i==0?0:i==1?3:5)+j-i-1);}
static inline Vec elem(const Mat&A,int i,int j){
 if(i==j)return {A.a[i],0};
 if(i>j){int k=index(j,i);return {A.a[k],-A.a[k+1]};}
 int k=index(i,j);return {A.a[k],A.a[k+1]};
}
static inline I safe(Z x){CHECK(x<(Z(1)<<61)&&x>-(Z(1)<<61));return I(x);}
static inline void positive(Mat A){
 constexpr int d[4]={3,1,2,0};
 for(int i=0;i<4;i++)A.a[i]-=margin;
 for(int j=0;j<4;j++){
    const int p=d[j];const I den=A.a[p];CHECK(den>0);
    for(int k=0;k<4;k++){
        if(k==p||A.a[k]<=-(1ll<<62))continue;
        Vec u=elem(A,k,p);
        Z a=Z(u.x)*u.x+Z(u.y)*u.y;
        A.a[k]=safe(Z(A.a[k])-a/den-8);
        CHECK(A.a[k]>0);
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
}
static Fac factors(const Border&B,const Params&q,int j){
 I t=j/2==0?B.t:j/2==1?B.u:mid(B.t,B.u);
 I b=j%2?B.d:B.b;
 I m=B.b==0?B.d:mid(B.b,B.d);
 if(m<U/64)m=U/64;
 I z=I(Z(2*m-b)*U*U/(Z(m)*m));
 I d=b;
 I t2=I((j/2==2?Z(B.t)*B.u:Z(t)*t)/U);
 I tb=I(Z(t)*b/U),te=I(Z(t)*(z-2*U+d)/U);
 I gh=I((Z(q.g)*q.g+Z(q.h)*q.h)/U);
 CHECK(llabs(te)<=170*U);
 return {{U,t,t2,te,q.m,q.g,q.h,gh,b,tb,I(Z(b)*t2/U),I(Z(b)*q.m/U),
         I(Z(b)*q.g/U),I(Z(b)*q.h/U),I(Z(b)*gh/U)}};
}
static void verify(const Buf&f,const Border&B,Params q){
 CHECK(q.m>=0&&q.m<=U&&llabs(q.g)<=U&&llabs(q.h)<=U);
 for(int j=0;j<6;j++){
    Fac a=factors(B,q,j);
    for(int k=0;k<N;k++)for(int col=0;col<COLUMNS;col++){
        Mat A;
        for(int l=0;l<16;l++){
            Z v=0;
            for(int i=0;i<15;i++)v+=Z(a.w[i])*f.b[k][col].M[i].a[l];
            A.a[l]=safe(v>>40);
        }
        checked++;positive(A);
    }
 }
}
// The three multipliers in a leaf are supplied as signed integers in units 1/U.
static I param(){
 I z=0;CHECK(fscanf(cert,"%lld",&z)==1 && z>=-U && z<=U);
 return z;
}
static void readtree(const Buf&f,const Coord&C,Border B,int depth){
 CHECK(depth<=depthLimit);
 if(depth>deepest)deepest=depth;
 nodes++;
 if(nodes%50000==0){printf("node %lld checks %lld time %.2f\n",nodes,checked,clock()/double(CLOCKS_PER_SEC));fflush(stdout);}
 char c=0;CHECK(fscanf(cert," %c",&c)==1);
 if(c=='P'){CHECK(outside(C));pruned++;return;}
 if(c=='L'){Params q={param(),param(),param()};verify(f,B,q);leaves++;return;}
 if(c=='S'){
    int a,b;CHECK(fscanf(cert,"%d%d",&a,&b)==2&&a>=0&&a<4&&b>=0&&b<4&&a!=b);
    if(!tmp[depth])tmp[depth]=(Buf*)malloc(sizeof(Buf));
    for(int j=0;j<2;j++){
        Coord D=C;int p=j?b:a;
        for(int k=0;k<3;k++)D.p[p][k]=mid(C.p[a][k],C.p[b][k]);
        CHECK(tmp[depth]!=nullptr);
        split(f,*tmp[depth],p,j?a:b);readtree(*tmp[depth],D,B,depth+1);
    }
 }else{
    Border B1=B,B2=B;
    if(c=='T')B1.u=B2.t=mid(B.t,B.u);
    else{CHECK(c=='B');B1.d=B2.b=mid(B.b,B.d);}
    readtree(f,C,B1,depth+1);readtree(f,C,B2,depth+1);
 }
}
int main(){
 FILE*fp=fopen("maps.bin","rb");CHECK(fp&&fread(maps,sizeof(maps),1,fp)==1);fclose(fp);
 for(auto&block:maps)for(auto&p:block){
    CHECK(p[0]>=0&&p[0]<=8);int total=0;
    for(int i=0;i<=p[0];i++){CHECK(p[1+2*i]>=0&&p[1+2*i]<N&&p[2+2*i]>=0);total+=p[2+2*i];}
    CHECK(total==(1<<p[0]));
 }
 Buf*f=(Buf*)malloc(sizeof(Buf));CHECK(f);
 for(int sign=1;sign>=-1;sign-=2){
    fp=fopen(sign==1?"int1.bin":"int-1.bin","rb");CHECK(fp&&fread(f,sizeof(Buf),1,fp)==1);fclose(fp);
    for(auto&row:f->b)for(auto&b:row)for(auto&m:b.M)for(I x:m.a)CHECK(x>=-24*S&&x<=24*S);
    cert=fopen(sign==1?"tree1.txt":"tree-1.txt","r");CHECK(cert);
    Coord C={{{0,0,0},{8*U*sign,0,0},{0,8*U,0},{0,0,8*U}}};
    readtree(*f,C,{0,U*41/32,0,U*13/8},0);char ch;CHECK(fscanf(cert," %c",&ch)==EOF && feof(cert) && !ferror(cert));fclose(cert);cert=nullptr;
    printf("OK sign %d, cumulative nodes %lld checks %lld leaves %lld pruned %lld depth %d time %.2f\n",sign,nodes,checked,leaves,pruned,deepest,clock()/double(CLOCKS_PER_SEC));fflush(stdout);
 }
}
