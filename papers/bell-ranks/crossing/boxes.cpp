// Floating point only orders trials. All acceptance decisions use integer bounds.
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
using I=int64_t;
using H=__int128;
static constexpr I L=48,S=I(1)<<L, CAP=I(1)<<61;
static H ab(H x){return x<0?-x:x;}
static I pos(I x){return x<0?-x:x;}
static bool ok=true;
// (c+x*u+y*v+z*w+[-r,r])/S with three shared symbols in [-1,1].
struct F {
 I c,x,y,z,r;
 F(int v=0):c(S*v),x(0),y(0),z(0),r(0){}
 static F make(H a,H x,H y,H z,H r){
    F t;
    if(ab(a)+ab(x)+ab(y)+ab(z)+r>=CAP || r<0){ok=false;return t;}
    t.c=a;t.x=x;t.y=y;t.z=z;t.r=r;return t;
 }
 I rad() const {return pos(x)+pos(y)+pos(z)+r;}
 I top() const {return c+rad();}
 I bot() const {return c-rad();}
};
static F operator+(F a,F b){return F::make(a.c+b.c,a.x+b.x,a.y+b.y,a.z+b.z,a.r+b.r);}
static F operator-(F a,F b){return F::make(a.c-b.c,a.x-b.x,a.y-b.y,a.z-b.z,a.r+b.r);}
static F operator*(F a,F b){
    H x=a.c,y=b.c;
    H R=ab(x)*b.r+ab(y)*a.r+H(a.rad())*b.rad();
    return F::make(x*y/S,(x*b.x+y*a.x)/S,(x*b.y+y*a.y)/S,(x*b.z+y*a.z)/S,(R+S-1)/S+4);
}
// e=1-ab. Bound the remainder after 1+e by R^2/(1-R).
static F inverse(F a){
    if(a.bot()<=0){ok=false;return 0;}
    F b=F::make(H(S)*S/a.c,0,0,0,0);
    F e=F(1)-a*b;
    I r=pos(e.c)+e.rad();
    if(r>=S){ok=false;return 0;}
    F rem=F::make(0,0,0,0,(H(r)*r+S-r-1)/(S-r));
    return b*(F(1)+e+rem);
}
static F operator/(F a,F b){return a*inverse(b);}
static F dec(int k){return F::make(H(S)*k/1000,0,0,0,1);}
static F sq(F a){return a*a;}
struct Out {F a,b,c,d;};
static Out operator+(Out x,Out y){return {x.a+y.a,x.b+y.b,x.c+y.c,x.d+y.d};}
struct Ang {F x,y,g,b,a;};
static Ang frame(F h,F j,F w){
    F i=inverse(1+h*h),v=inverse(1+w*w);
    F a=w*2*v,k=(1-w*w)*v/(1+j*j);
    return {(1+2*h-h*h)*i,(1-2*h-h*h)*i,(1+2*j-j*j)*k,(1-2*j-j*j)*k,a};
}
static Out cost(Ang o,F t,F s,F u,F v){
    if(t.bot()<=0||s.bot()<=0||o.g.bot()<=0||o.b.bot()<=0){ok=false;return {};}
    auto [X,Y,G,B,A]=o;
    F m=A*u,n=A*v, H=1+2*sq(m),K=1+2*sq(n);
    F z1=G*(t-B*(1+s)*u),z2=B*(G*(1+t)*v-s);
    F z3=A*(B*s*u+G*t*v-G*B*u*v);
    F Z=z2*n-z1*m-2*m*n*z3;
    F c0=sq(X*Y)*H*K+2*sq(sq(X)*Z/(G*t))/K;
    F c1=sq(Y*G*t)*K+sq(X)*(sq(z1)+sq(z2)+2*sq(z3));
    F c2=sq(X*B*s)*H,c3=sq(G*t*B*s);
    F den=8*sq(inverse((1+t)*(1+s)));
    return {c0*den,c1*den,c2*den,c3*den};
}
static Out middle(Ang o,F h,F j,F w,int e){
    auto [X,Y,G,B,A]=o;F T=sq(A);
    F t=X/G*(1+(dec(106)-dec(620)*T-dec(280)*h-dec(46)*j)*T+dec(e*555)*A);
    F s=Y/B*(1+(dec(702)+dec(510)*T+dec(133)*h+dec(39)*j)*T+dec(e*555)*A);
    F u=(1-T*(dec(780)-dec(14)*h-dec(9)*j-dec(28)*T))*t/(B*(1+s));
    F v=(1-T*(dec(757)+dec(28)*h+dec(14)*j+dec(250)*T)*t)*s/(G*(1+t));
    return cost(o,t,s,u,v);
}
static bool passes(Out a){return ok&&a.a.top()<S&&a.b.top()<S&&a.c.top()<S&&a.d.top()<S;}
// Two quadruples (t,s,u,v) per row. Divide all entries by 1000.
static const int choices[][8]={
{260,63,564,-6,258,64,561,9},
{673,456,609,255,2403,1724,793,192},
{256,6153,196,2000,482,10000,240,2000},
{3076,3690,0,395,3076,3690,0,395},
{2901,20,2000,45,2901,20,2000,44},
{829,1792,568,745,805,1740,563,733},
{871,1058,281,483,2122,2713,228,532},
{1319,530,858,230,1316,528,856,229},
{1510,706,493,479,3211,1553,451,542},
{2568,456,357,424,10000,2636,-165,786},
{481,1335,207,897,482,1338,207,898},
{1001,659,830,271,1189,785,915,294},
{606,2015,201,559,1561,5985,150,609},
{991,642,509,337,2727,2108,401,398},
{1045,974,198,461,3327,3822,40,626},
{642,874,528,319,2074,3190,493,274},
{1031,917,311,476,2506,2356,239,536},
{696,1314,301,455,1913,4070,245,486},
{1969,731,869,460,1941,721,862,458},
{1912,259,1160,183,4197,1066,1043,347},
{512,2154,292,930,703,2990,309,1084},
{1093,448,689,264,3093,1769,495,357},
{778,808,766,334,1354,1420,972,402},
{645,1484,166,590,1359,3207,139,645},
{741,1064,356,419,2043,3230,306,439},
{809,720,494,338,2343,2322,455,342},
{716,1080,286,845,728,1098,288,853},
{1105,761,379,408,2974,2436,235,514},
{1317,881,523,699,1474,985,553,731},
{893,872,373,414,2336,2482,314,456},
};
static constexpr int N=sizeof(choices)/sizeof(choices[0]);
static Out trial(Ang o,const int *k){return cost(o,dec(k[0]),dec(k[1]),dec(k[2]),dec(k[3]));}
static double peak(Ang o,const int *k,double *d){
    double X=double(o.x.c)/S,Y=double(o.y.c)/S,G=double(o.g.c)/S,B=double(o.b.c)/S,A=double(o.a.c)/S;
    double t=k[0]*.001,s=k[1]*.001,u=k[2]*.001,v=k[3]*.001,m=A*u,n=A*v,H=1+2*m*m,K=1+2*n*n;
    double z1=G*(t-B*(1+s)*u),z2=B*(G*(1+t)*v-s),z3=A*(B*s*u+G*t*v-G*B*u*v),Z=z2*n-z1*m-2*m*n*z3;
    double den=8/((1+t)*(1+s)*(1+t)*(1+s));
    d[0]+=den*(X*X*Y*Y*H*K+2*X*X*X*X*Z*Z/(G*t*G*t)/K);
    d[1]+=den*(Y*Y*G*G*t*t*K+X*X*(z1*z1+z2*z2+2*z3*z3));
    d[2]+=den*X*X*B*B*s*s*H;d[3]+=den*G*G*t*t*B*B*s*s;
    return fmax(fmax(d[0],d[1]),fmax(d[2],d[3]));
}
static I hits[5]={},nodes=0;
static int farthest=0;
static void cover(I x,I y,I z,I r,int dep){
    nodes++;if(dep>farthest)farthest=dep;
    if((pos(x)-r)*1000>415*S||(pos(y)-r)*1000>350*S||(z-r)*1000>580*S){hits[0]++;return;}
    if(pos(x)+r<=S/32768 && pos(y)+r<=S/32768 && z+r<=S/32768){hits[1]++;return;}
    if(dep>=4){
        ok=true;
        F h=F::make(x,r,0,0,0),j=F::make(y,0,r,0,0),w=F::make(z,0,0,r,0);
        Ang o=frame(h,j,w);
        F gb=o.g*o.b;
        if(ok&&gb.top()<=S/4){hits[2]++;return;}
        if(ok&&o.b.bot()>0&&o.g.bot()>0){
            if(pos(x)*1000<=203*S&&pos(y)*1000<=203*S&&z*1000<=347*S){
                if(passes(middle(o,h,j,w,1)+middle(o,h,j,w,-1))){hits[3]++;return;}
            }else{
                double best=1e25;int who=0;
                for(int i=0;i<N;i++){
                    double d[4]={};peak(o,choices[i],d);
                    double p=peak(o,choices[i]+4,d);
                    if(p<best){best=p;who=i;}
                }
                if(passes(trial(o,choices[who])+trial(o,choices[who]+4))){hits[4]++;return;}
            }
        }
    }
    if(dep>=25){
        printf("Need finer h j w %.12f %.12f %.12f (r %.9g) at node %lld\n",double(x)/S,double(y)/S,double(z)/S,double(r)/S,(long long)nodes);exit(1);
    }
    r/=2;
    for(int a=-1;a<=1;a+=2)for(int b=-1;b<=1;b+=2)for(int c=-1;c<=1;c+=2)
       cover(x+a*r,y+b*r,z+c*r,r,dep+1);
}
int main(){
    cover(0,0,S/2,S/2,0);
    printf("OK nodes %lld maxdepth %d (outside, centre, direct, two signs, menu)",(long long)nodes,farthest);
    for(I n:hits)printf(" %lld",(long long)n);puts("");
}
