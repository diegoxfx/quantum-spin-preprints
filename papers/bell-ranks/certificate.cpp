// Exact dyadic check of the six-real-variable lemma. Use -O2 or -O3.
// All sign tests are integer tests. No floating-point arithmetic is used.
#include <stdio.h>
using U = unsigned long long;
using S = long long;
constexpr U B=1ull<<24;
constexpr U MAXU=~0ull;
static_assert(sizeof(U)>=8 && sizeof(S)>=8, "Need 64-bit integer types");
struct Box{U lo[6],hi[6];};
struct Report{U visited,empty,closed,depth,aborted;Box last;S margin;};
struct Calc{
 bool safe=true;
 U mn(U a,U b){return a<b?a:b;}
 U mx(U a,U b){return a>b?a:b;}
 U pos(U a,U b){return a>b?a-b:0;}
 U gap(U a,U b,U c){return pos(b,a)+pos(a,c);} // a to [b,c]
 U mul(U a,U b,U extra){
   if(b&&a>(MAXU-extra)/b){safe=false;return 0;}
   return a*b+extra;
 }
 U l(U a,U b){return mul(a,b,0)/B;}
 U h(U a,U b){return mul(a,b,B-1)/B;}
 U sq(U x){return h(x,x);}
 U sqlo(U x){return l(x,x);}
 U dn(U a,U b){if(!b){safe=false;return 0;}return mul(a,B,0)/b;}
 U up(U a,U b){if(!b){safe=false;return 0;}return mul(a,B,b-1)/b;}
 // A lower bound for the parallel sum x*y/(x+y).
 U par(U x,U y){return x+y?mul(x,y,0)/(x+y):0;}
 static constexpr S EMPTY=99999999999ll;
 S score(const Box& box){
   const U* a=box.lo;const U* b=box.hi;
   // The six coordinates in Appendix A, in order. The bounds use u1 <= u2.
   U s=mx(a[0],2*a[1]),S0=b[0]; if(s>S0)return EMPTY;
   U x=mx(a[1],pos(s,2*B)),X=mn(b[1],(S0+1)/2);
   U y=mx(pos(s,X),s/2),Y=mn(2*B,pos(S0,x));
   if(x>X||y>Y)return EMPTY;
   U J=mn(h(X,Y),(sq(S0)+3)/4), m=a[2],M=b[2];
   U G=sqlo(gap(B,s,S0));
   if(G>h(2*J,B-m))return EMPTY;
   if(J)M=mn(M,pos(B,dn(G,2*J)));
   if(m>M)return EMPTY;
   X=mn(X,pos(2*B,2*l(m,y)));Y=mn(Y,pos(2*B,2*l(m,x)));
   if(x>X||y>Y)return EMPTY;
   J=mn(J,h(X,Y));
   U z=a[3],Z=b[3],w[2]={a[4],B-b[4]},W[2]={b[4],B-a[4]};
   U u[2]={x,y},v[2]={X,Y};
   U D=a[5],D0=b[5],L=B-D0,L0=B-D;
   for(int i=0;i<2;i++){U c=l(w[i],u[i]);D=mx(D,dn(c,B+c));}
   if(D>D0)return EMPTY;
   L0=B-D;
   U k=(5*B-2*Z)/4,K=(5*B-2*z+3)/4;
   U t=l(m,k),T=h(M,K),r=2*l(m,z),R=2*h(M,Z);
   U bigR=mn(B,h(J,R));
   U E0=2*l(z,l(k,pos(B,sq(M))))+dn(l(B/4,l(sqlo(gap(B,2*z,2*Z)),pos(2*B,(Z+1)/2))),K);
   U wm=mn(l(w[0],B-w[0]),l(w[1],B-w[1])),wM=B/4;
   U wr=mx(w[0],w[1]);if(wr>B/2)wM=h(wr,B-wr);
   // Here F1,fs scale the two losses of the compact inequality. Both use the factor 17/16 below.
   U F1=0,fs=0,E3=0,loss=0,hh[2];
   U invalid=0;
   for(int i=0;i<2;i++){
     int j=1-i; U wi=w[i],Wi=W[i];
     U left=l(L,l(wi,u[i])),right=h(L0,h(Wi,v[i]));
     if(left>D0)return EMPTY;
     U hmin=pos(D,right),hmax=pos(D0,left);
     U c=D0?dn(left,D0):0,C=D?mn(B,up(right,D)):B;
     U ly=h(T,Wi),eta=h(ly,v[i]+h(R,v[j])),l2=h(sq(ly),bigR);
     if(eta>=2*B)invalid+=eta-2*B+1;
     if(l2>=B)invalid+=l2-B+1;
     U a0=pos(2*B,eta),a1=pos(B,l2);
     U E=l(L,l(t,wi))+l(hmin,a0);
     hh[i]=E;
     // Optimize a constant correction throughout the box.
     U coeff=0,contribution=0;
     U denom=l(L,wi),num=h(R,hmax);
     U den=l(L,l(l(t,wi),a1))+l(a0,hmin);
     if(denom>num&&den>0){
       U A=up(num,denom);
       U F=hmax+h(L0,h(sq(ly),v[i]));
       U AF=up(h(A,F),den);
       coeff=AF?mn(B/4,dn(pos(B,A),20*AF)):B/4;
       contribution=2*l(l(wi,coeff),pos(pos(B,A),10*h(AF,coeff)));
     }
     E3+=contribution;
     U norm=mn(pos(2*B,2*l(m,u[j])),v[i]+2*h(B-m,v[j]));
     if(v[i])norm=mn(norm,pos(pos(2*B,2*l(m,u[j])),dn(sqlo(gap(B,u[j],v[j])),v[i])));
     U absq=mn(2*B,(v[i]+norm+1)/2);
     U cap=absq<=B?C+h(B-C,absq):c+h(B-c,absq);
     fs+=h(B+coeff,cap);
     U one=h(L0,Wi)+h(hmax,norm);
     U alt=h(L0,mx(C+h(2*absq,B-C),c+h(2*absq,B-c)));
     alt=h(Wi,alt)+h(hmax,h(norm,B-c));
     F1+=h(Wi,mn(one,alt));
     U part=h(bigR,h(sq(Wi),B-c));
     U cu=B/4;
     if(C<=B/2)cu=h(C,B-C);else if(c>=B/2)cu=h(c,B-c);
     loss+=part+h(J,h(wM,h(sq(B+coeff),cu)));
   }
   U pe=pos(B,(h(sq(T),loss)+3)/4);
   if(!pe)invalid+=B;
   if(invalid)return -S(20*B+invalid);
   U F2=(17*h(T,h(wM,sq(fs)))+63)/64;
   U A=l(pe,E0+E3),C=F2;
   U D2=l(pe,l(L,l(t,wm))/2+(4*par(hh[0],hh[1]))/5),D3=(17*h(T,F1)+63)/64;
   U gain=l(L,pos(A,C))+l(r,pos(D2,D3));
   U cost=h(L0,pos(C,A))+h(R,pos(D3,D2));
   return S(gain)-S(cost);
 }
 S check(const Box& box){safe=true;S s=score(box);return safe?s:-S(100*B);}
};
struct Tree{
 Report *out; U limit;
 Calc c;
 bool walk(Box& box,unsigned n,S val){
   auto& r=*out; r.visited++;if(n>r.depth)r.depth=n;
   if(val>=0){if(val==Calc::EMPTY)r.empty++;else r.closed++;return true;}
   int best=-1;S quality=-S(100000*B),left=0,right=0;
   if(n<95 && r.visited<limit)for(int k=0;k<6;k++){
       auto a=box.lo[k],b=box.hi[k],mid=(a+b)/2;if(mid==a)continue;
       box.hi[k]=mid;S l=c.check(box);box.hi[k]=b;
       box.lo[k]=mid;S h=c.check(box);box.lo[k]=a;
       S q=(l<0?l:0)+(h<0?h:0)+S(b-a)/30;
       if(q>quality){best=k;left=l;right=h;quality=q;}
   }
   if(best<0){r.aborted++;r.last=box;r.margin=val;return false;}
   int k=best;auto a=box.lo[k],b=box.hi[k],mid=(a+b)/2;
   box.hi[k]=mid;bool ok=walk(box,n+1,left);box.hi[k]=b;
   if(ok){box.lo[k]=mid;ok=walk(box,n+1,right);box.lo[k]=a;}
   return ok;
 }
};
void prove(Report* result,U limit){
 *result=Report{};
 Tree t{result,limit,{}};
 Box root{{B/2,0,0,0,0,0},{7*B/2,7*B/4,B,B,B,B}};
 t.walk(root,0,t.c.check(root));
}
int main(){
  Report r;prove(&r,10000000);
  printf("visited %llu empty %llu verified %llu open %llu max depth %llu\n",
      r.visited,r.empty,r.closed,r.aborted,r.depth);
  return r.aborted!=0;
}
