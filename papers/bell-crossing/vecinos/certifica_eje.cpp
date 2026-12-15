// Certificado racional del anexo de vecinos, apartados 5 y 6. Compilar con zig c++ -std=c++17 -O3 -ffp-contract=off -nostdlib++ -fno-exceptions certifica_eje.cpp -o eje0.exe
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
#include <setjmp.h>
static jmp_buf jump;
// Intervalos cerrados de extremos enteros divididos por 2^39.
// Un fallo numérico devuelve falso al verificador, nunca valida la caja.
using Z=int64_t;
using L=__int128;
constexpr Z one=Z(1)<<39;
constexpr Z cap=Z(1)<<61;

Z check(L x){
 if(x>cap || x< -cap)longjmp(jump,1);
 return (Z)x;
}
Z lower(double x){
 double a=x*one;
 if(!(a>=-cap&&a<=cap))longjmp(jump,1);
 return (Z)floor(a);
}
struct I{
 Z l,u;
 I():l(0),u(0){}
 I(double x):l(lower(x)),u(-lower(-x)){}
 I(double x,double y):l(lower(x)),u(-lower(-y)){}
 static I make(L a,L b){I z;z.l=check(a);z.u=check(b);return z;}
};
double low(double a){return a;}
double low(I a){return (double)a.l/one;}
I operator+(I a,I b){return I::make(a.l+b.l,a.u+b.u);}
I operator-(I a,I b){return I::make(a.l-b.u,a.u-b.l);}
I operator-(I a){return I::make(-a.u,-a.l);}
double mi(double x,double y){return x<y?x:y;}
L mn(L x,L y){return x<y?x:y;}
L mx(L x,L y){return x>y?x:y;}
I operator*(I a,I b){
 L a0=L(a.l)*b.l,a1=L(a.l)*b.u,a2=L(a.u)*b.l,a3=L(a.u)*b.u;
 return I::make(mn(mn(a0,a1),mn(a2,a3))/one-1,mx(mx(a0,a1),mx(a2,a3))/one+1);
}
I operator/(I a,I b){
 if(b.l<=0)longjmp(jump,1);
 return I::make(L(a.l)*one/(a.l<0?b.l:b.u)-1,L(a.u)*one/(a.u<0?b.u:b.l)+1);
}
double rt(double x){return sqrt(x);}
Z root_int(Z a){
 if(a<0)longjmp(jump,1);
 L y=L(a)*one;
 Z b=(Z)sqrt((double)y);
 while(L(b)*b>y)--b;
 while(L(b+1)*(b+1)<=y)++b;
 return b;
}
I rt(I a){return I::make(root_int(a.l),root_int(a.u)+1);}

// Función y derivadas parciales con valores de intervalo.
struct D{
 I a,d,e;
 D():a(0),d(0),e(0){}
 D(double x):a(x),d(0),e(0){}
 D(I x,I y,I z):a(x),d(y),e(z){}
};
double low(D a){return low(a.a);}
D operator+(D a,D b){return D(a.a+b.a,a.d+b.d,a.e+b.e);}
D operator-(D a,D b){return D(a.a-b.a,a.d-b.d,a.e-b.e);}
D operator-(D a){return D(-a.a,-a.d,-a.e);}
D operator*(D a,D b){return D(a.a*b.a,a.d*b.a+a.a*b.d,a.e*b.a+a.a*b.e);}
D operator/(D a,D b){I c=a.a/b.a;return D(c,(a.d-c*b.d)/b.a,(a.e-c*b.e)/b.a);}
D rt(D a){I c=rt(a.a);return D(c,a.d/(2*c),a.e/(2*c));}
int mode,zone;
template <typename T> T sq(T x){return x*x;}
// t, H and scale, split at |H|=t
template <typename T> void param(T u,T w,T &t,T &h,T &ts,T &hs){
 if(zone==0){ts=1;hs=w;t=u;h=u*w;}
 else {ts=w;hs=zone;t=u*w;h=u*zone;}
}
double threshold(double x){return 1e-3;} double threshold(I x){return 0;} double threshold(D x){return 0;}
void fail(double x){} void fail(I x){longjmp(jump,1);} void fail(D x){longjmp(jump,1);}

// Las dos diferencias de la desigualdad dual divididas por u^2.
template<typename T> void test(T u,T w,double U,double j,T *out){
 T t,h,ts,hs;param(u,w,t,h,ts,hs);
 T t2=t*t, dt=1-t2,dp=1+t2,X=2/dt,Y=dp/dt,xi=2*t/dp,iv=1/Y;
 T v0=20/(dp*(29+13*sq(xi)));
 T v=mode==0?T(1):(mode>0?1+t*v0:1/(1+t*v0));
 T v1=mode==0?T(0):(mode>0?v0:-v0*v);
 T db=mode?T(0):T(60)/(sq(dp)*(1000+600*sq(xi)));
 T r=sq(1+h),g=sq(1-h);
 T C=T(U)-2+t*j,A=t*U,B=t*C,F=U/v,G=v*C;
 T rad=1-sq(A)-sq(iv*B);
 if(low(rad)<=threshold(u)){fail(u);out[0]=out[1]=-100+rad;return;}
 T root=rt(rad),z=iv*(root-xi*B);
 if(low(z)<=threshold(u)){fail(u);out[0]=out[1]=-100+z;return;}
 T ZM,zm;
 if(low(t)>.12){
   ZM=z*A*(t*X+B)/(1-z);
   zm=(ZM-1)/t2;
 }else{
   T V=X+C;
   T R=T(U)*U+V*V;
   T T0=2*X*V-V*V-Y*Y*U*U;
   T p=X*V+T0/(1+Y*root);
   // 1-z=t^2 R/(2+t^2 p), M=UV(2+t^2 p)/R
   zm=(U*V*(p-R)-sq(j+t*X))/R;
   ZM=1+t2*zm;
 }
 if(low(ZM)<=threshold(u)){fail(u);out[0]=out[1]=-100+ZM;return;}
 T n=rt(ZM);
 for(int i=0;i<2;i++){
   int a=i?1:-1;
   T gr=(1+a*t)/(1-a*t),f=r*gr-a*g*t*F,l=r+a*g*t*G;
   if(low(f)<=threshold(u)||low(l)<=threshold(u)){fail(u);out[i]=-100+(low(f)<low(l)?f:l);continue;}
   T Q=f*l;
   if(low(t)>.12){
     out[i]=(g*n+rt(Q)-2*(1+t2*db)*(1-h*h))/(u*u);
   }else{
     T b=2/(1-a*t),J=j+v1*(C+U/v);
     T qm=ts*a*r*(8*hs+ts*(r*a*b+g*(J+a*b*G)))-g*g*ts*ts*F*G;
     out[i]=4*hs*hs-2*db*ts*ts*(1-h*h)+g*ts*ts*zm/(1+n)+qm/(rt(Q)+r);
   }
 }
}
struct point{double a,b,f;};

// El optimizador solo propone U,j. El certificado usa los intervalos.
struct Search{
 double u,w,t,h;
 point best;
 point eval(double a,double b){
   double out[2];test(u,w,a,b,out);
   double z0=mi(out[0],out[1]);
   if(z0>0){
     double xi=2*t/(1+t*t),v0=1+10*xi/(29+13*xi*xi),v=mode==0?1:mode>0?v0:1/v0;
     double r=sq((1+h)/(1-h)),x=2*t/(1-t*t),g=(1+t)/(1-t);
     double A=a*t,B=t*(a-2+t*b),Y=(1+t*t)/(1-t*t);
     double c=mi(1-A*A-sq(B/Y),mi(1-fabs(v*B)/r,mi(1-A/(r*g*v),1+g*A/(r*v))));
     z0=mi(z0,2*c);
   }
   point z={a,b,z0};
   if(z.f>best.f)best=z;
   return z;
 }
 void run(double a,double b,double dx,double dy,int num){
   point A=eval(a,b),B=eval(a+dx,b),C=eval(a,b+dy);
   for(int k=0;k<num;k++){
    if(B.f>A.f){auto T=B;B=A;A=T;}
    if(C.f>B.f){auto T=B;B=C;C=T;}
    if(B.f>A.f){auto T=B;B=A;A=T;}
    double x=(A.a+B.a)/2,y=(A.b+B.b)/2;
    auto D=eval(2*x-C.a,2*y-C.b);
    if(D.f>A.f){auto E=eval(3*x-2*C.a,3*y-2*C.b);C=(E.f>D.f?E:D);}
    else if(D.f>B.f)C=D;
    else{
      if(D.f>C.f)C=D;
      D=eval((x+C.a)/2,(y+C.b)/2);
      if(D.f>C.f)C=D;
      else{B=eval((A.a+B.a)/2,(A.b+B.b)/2);C=eval((A.a+C.a)/2,(A.b+C.b)/2);}
    }
   }
 }
 point go(double a,double b,point prior){
    u=a;w=b;double ts,hs;param(u,w,t,h,ts,hs);
    best={0,0,-1.e100};
    double xi=2*t/(1+t*t),v0=1+10*xi/(29+13*xi*xi),v=mode==0?1:mode>0?v0:1/v0;
    double r=sq((1+h)/(1-h)),x=2*t/(1-t*t),g=(1+t)/(1-t);
    if(prior.f>0){
      eval(prior.a,prior.b);
      if(best.f>0)run(prior.a,prior.b,.03,.05,14);
      if(best.f>.02)return best;
    }
    run(1.2,h<0?1:-1,.2,.4,35);
    double A=mi(.6,mi(1.3*t,.6*r*g*v)),B=mi(x*.7,r*.6/v);
    for(double k=0;k<=1;k++){
      double U=A/t,j=(2-U-k*B/t)/t;
      run(U,j,.09*U,mi(1.,.2*r/v/t/t),42);
    }
    if(best.f<=0){
      for(int i=1;i<=8;i++){
        double U=mi(.95/t,mi(2.,.95*r*g*v/t))*i/8;
        for(double f=0;f<1;f+=.25)run(U,(2-U-1.3*f*B/t)/t,.02,.03,50);
      }
    }
    return best;
 }
};
long long count=0,leaves=0;
// Prueba directa o por el teorema del valor medio.
bool certify(double l,double r,double a,double b,point p){
 if(setjmp(jump))return false;
 I x(l,r),y(a,b),val[2],cen[2];
 double u=(l+r)/2,w=(a+b)/2;
 test(x,y,p.a,p.b,val);
 if(val[0].l>0&&val[1].l>0)return true;
 test(I(u),I(w),p.a,p.b,cen);
 D diff[2];test(D(x,1,0),D(y,0,1),p.a,p.b,diff);
 for(int i=0;i<2;i++){
    I z=cen[i]+diff[i].d*(x-u)+diff[i].e*(y-w);
    if(!(z.l>0))return false;
 }
 return true;
}

// Dos testigos analíticos para las colas en h.
bool quick(double l,double r,double a,double b){
 if(setjmp(jump))return false;
 I t,h,ts,hs;param(I(l,r),I(a,b),t,h,ts,hs);
 I Y=(1+t*t)/(1-t*t),X=2*t/(1-t*t),g=sq(1-h),p=sq(1+h);
 if(low(g*rt(3/(16*Y))+p/rt(Y+X)-(I(203)/100)*(1-h*h))>0)return true;
 return low(p- g*(5*(Y+X)+1.25*X))>0;
}
void rec(double l,double r,double a,double b,point prior,int depth){
 count++;
 double u=(l+r)/2,w=(a+b)/2;
 if(quick(l,r,a,b)){leaves++;return;}
 if(prior.f>0&&certify(l,r,a,b,prior)){leaves++;return;}
 Search s;point p=s.go(u,w,prior);
 if(p.f>0&&certify(l,r,a,b,p)){leaves++;return;}
 if(depth>38||p.f<-.00001||count>1000000){
  printf("FAIL m%d z%d box %.12g %.12g %.12g %.12g t%.12g h%.12g A%.12g j%.12g val%.12g n%lld\n",mode,zone,l,r,a,b,s.t,s.h,p.a,p.b,p.f,count);
  exit(1);
 }
 if((r-l)>(b-a)*.6){
  rec(l,u,a,b,p,depth+1);rec(u,r,a,b,p,depth+1);
 }else{
  rec(l,r,a,w,p,depth+1);rec(l,r,w,b,p,depth+1);
 }
}

// Comprobación unidimensional del promedio.
bool avg(double l,double r){
 if(setjmp(jump))return false;
 I x(l,r),k=10/(29+13*x*x),v=1+x*k,n=2*k+x*k*k,j=11/(50+25*x*x);
 I A=n*n,B=2*n*(1+v*v),C=1+sq(v*v),E=(200+x*x)/10000;
 if(low(120/(1000+600*x*x)-2*j*j-E*sq(1+x*j))<=0)return false;
 auto check=[&](I w){
     I h=B*w-A-C*w*w;
     return low(h-E*sq(1+x*w))>0 && low(h-E*sq(v*v*(1-x*w)))>0;
 };
 if(!check(j))return false;
 if(3*l<=1 && !check(1))return false;
 if(3*r>=1 && !check(rt((27*x-5)/(27*sq(x)*(1+x)))))return false;
 return true;
}
void avg_cover(double l,double r,int depth){
 count++;
 if(avg(l,r))return;
 if(depth>30){printf("FAIL average\n");exit(1);}
 double m=(l+r)/2;
 avg_cover(l,m,depth+1);avg_cover(m,r,depth+1);
}
int main(){
 avg_cover(0,1,0);printf("average %lld\n",count);
 for(mode=-1;mode<=1;mode++){
 for(zone=-1;zone<=1;zone++){
   count=leaves=0;
   rec(0,0.962890625,zone?0:-1,1,{0,0,-1},0);
   printf("m%d z%d %lld %lld\n",mode,zone,count,leaves);fflush(stdout);
 }}
}
