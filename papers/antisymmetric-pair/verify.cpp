// Integer kernel for Bernstein bounds. All divisions use truncation toward zero.
using I=long long;
using W=__int128;
#ifdef _WIN32
#define EXPORT __declspec(dllexport)
#else
#define EXPORT
#endif
constexpr W Q=W(1)<<39;
constexpr I L=I(1)<<30;
constexpr I margin=1024; // > 3 * 2^30 * (entry error + 2^-30)
static inline I truncate(W x,unsigned k){
 return I(x>=0?x>>k:-((-x)>>k));
}
extern "C" EXPORT I verify(int ns,int np,int nt,int cols,const I *D,const I *P,const I *R,const I *T) {
 // Arrays D[ns,3,cols], P[np,6,cols], R[np,cols], T[nt,2,cols]
 const int ts[6]={0,0,1,0,1,0},ds[6]={0,1,1,2,2,2};
 I z[6][64];
 I count=0;
 for(int p=0;p<np;p++)for(int q=0;q<np;q++)for(int t=0;t<nt;t++){
    for(int a=0;a<6;a++)for(int k=0;k<cols;k++)
      z[a][k]=truncate(W(P[(p*6+a)*cols+k])*R[q*cols+k]*T[(t*2+ts[a])*cols+k],78);
    for(int s=0;s<ns;s++){
       I h[6];
       for(int a=0;a<6;a++){
          const I *y=D+(3*s+ds[a])*cols;
          W r=0;
          for(int k=0;k<cols;k++)r+=W(y[k])*z[a][k];
          h[a]=truncate(r,48);
          if(h[a]<-256*L||h[a]>256*L)return -1;
       }
       // For s=0 the entire first row vanishes analytically.
       if(!s&&(h[0]||h[1]||h[2]))return -2;
       W a=s?-h[0]-margin:1,b=-h[1],c=-h[2],d=-h[3]-margin,e=-h[4],f=-h[5]-margin;
       if(a<=0||a*d<=b*b||(a*d-b*b)*f+2*b*c*e-d*c*c-a*e*e<=0)return -3-count;
       count++;
    }
 }
 return count;
}
