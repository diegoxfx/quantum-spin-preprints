/*
  Synthetic tests for the four finite protocols, C++17, no external dependencies.
  The deterministic generator is ONLY for tests. This file has no network,
  authentication, physical measurements, or production cryptography.
  It outputs counts and status, never the simulated strings.
  Build with an ordinary C++17 compiler and -O3. Run without arguments.
*/
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

static void require_ok(bool ok, const char *reason) {
    if (!ok) { fprintf(stderr,"Test failed: %s\n",reason); exit(1); }
}
static uint64_t seed=UINT64_C(0x4d595df4d0f33173);
static uint64_t rnd() {
    uint64_t z=(seed+=UINT64_C(0x9e3779b97f4a7c15));
    z=(z^(z>>30))*UINT64_C(0xbf58476d1ce4e5b9);
    z=(z^(z>>27))*UINT64_C(0x94d049bb133111eb);
    return z^(z>>31);
}
static double uniform() { return (rnd()>>11)*0x1p-53; }
static const int MAXD=1<<18, MAXT=145;
static int lg[MAXD], pw[2*MAXD], order, field;
static void init_field(int r) {
    field=1<<r;
    order=field-1;
    require_ok(field<=MAXD,"field size");
    int poly;
    for(poly=field+1; poly<2*field; poly+=2) {
        memset(lg,-1,sizeof(int)*field);
        int x=1, i=0;
        while(i<order && x && lg[x]<0) {
            lg[x]=i; pw[i]=pw[i+order]=x;
            x<<=1;
            if(x&field) x^=poly;
            i++;
        }
        if(i==order && x==1) break;
    }
    require_ok(poly<2*field,"primitive polynomial");
    printf("GF(2^%d) primitive polynomial 0x%x\n",r,poly);
}
static int mul(int x,int y) { return x&&y ? pw[lg[x]+lg[y]] : 0; }
static int divide(int x,int y) {
    require_ok(y!=0,"zero divisor");
    return x ? pw[lg[x]+order-lg[y]] : 0;
}
// Columns at nonzero points alpha_i = g^i. Only odd moments are public.
static void syndrome(const uint8_t *a,int n,int t,int *s) {
    memset(s,0,sizeof(int)*t);
    for(int i=0;i<n;i++) if(a[i]) {
        int e=i, step=(2*i)%order;
        for(int j=0;j<t;j++) {
            s[j]^=pw[e];
            e+=step;
            if(e>=order) e-=order;
        }
    }
}
// Berlekamp--Massey, inverse-root search and mandatory syndrome recheck.
static bool decode(const int *odd,int n,int t,uint8_t *err) {
    int S[2*MAXT]={}, C[2*MAXT+1]={1}, B[2*MAXT+1]={1};
    for(int j=1;j<=2*t;j++) {
        int x=(j&1)?0:S[j/2-1];
        S[j-1]=(j&1)?odd[j/2]:mul(x,x);
    }
    int L=0,shift=1,prev=1;
    for(int j=0;j<2*t;j++) {
        int delta=S[j];
        for(int i=1;i<=L;i++) delta^=mul(C[i],S[j-i]);
        if(!delta) { ++shift; continue; }
        int tmp[2*MAXT+1];
        memcpy(tmp,C,sizeof(C));
        int f=divide(delta,prev);
        for(int i=shift;i<=2*t;i++) C[i]^=mul(f,B[i-shift]);
        if(2*L<=j) {
            L=j+1-L;
            if(L>t) return false;
            memcpy(B,tmp,sizeof(B)); prev=delta; shift=1;
        } else ++shift;
    }
    int count=0;
    for(int i=0;i<n;i++) {
        int y=C[L];
        for(int j=L-1;j>=0;j--) y=mul(y,pw[order-i])^C[j];
        err[i]=uint8_t(y==0); count+=err[i];
    }
    if(count!=L) return false;
    int actual[MAXT];
    syndrome(err,n,t,actual);
    return memcmp(odd,actual,sizeof(int)*t)==0;
}
static uint64_t window(const uint64_t *v,int k) {
    int b=k&63;
    return (v[k/64]>>b) ^ (b ? v[k/64+1]<<(64-b):0);
}
static int parity(uint64_t x) {
    x^=x>>32; x^=x>>16; x^=x>>8; x^=x>>4;
    return (0x6996>>(x&15))&1;
}
// T_{i,j} = seed[rows-1-i+j]. The transpose also has uniform nonzero images.
static void toeplitz(const uint8_t *a,int n,int rows,const uint64_t *s,uint8_t *out) {
    const int words=(n+63)/64;
    uint64_t *bits=(uint64_t*)calloc(words,sizeof(uint64_t));
    for(int j=0;j<n;j++) bits[j/64]|=uint64_t(a[j])<<(j&63);
    for(int i=0;i<rows;i++) {
        uint64_t z=0;
        for(int j=0;j<words;j++) z^=bits[j]&window(s,rows-1-i+64*j);
        out[i]=uint8_t(parity(z));
    }
    free(bits);
}
static bool hash_equal(const uint8_t *a,const uint8_t *b,int n,int rows) {
    int words=(rows+n+63)/64+2;
    uint64_t *s=(uint64_t*)malloc(sizeof(uint64_t)*words);
    for(int j=0;j<words;j++) s[j]=rnd();
    uint8_t left[1024],right[1024];
    require_ok(rows<=1024,"hash length");
    toeplitz(a,n,rows,s,left);
    toeplitz(b,n,rows,s,right);
    for(int i=0;i<rows;i+=rows/5+1) {
        int z=0;
        for(int j=0;j<n;j++) {
            int k=rows-1-i+j;
            z^=a[j] & int((s[k/64]>>(k&63))&1);
        }
        require_ok(z==left[i],"packed vs direct Toeplitz calculation");
    }
    free(s);
    return memcmp(left,right,rows)==0;
}
static void decoder_tests(int m,int t) {
    uint8_t *a=(uint8_t*)calloc(m,1),*b=(uint8_t*)calloc(m,1);
    int w[]={0,1,t/2,t-1,t,t+1};
    for(unsigned k=0;k<sizeof(w)/sizeof(w[0]);k++) {
        memset(a,0,m);
        for(int j=0;j<w[k];) {
            int idx=j==0?0:(j==1?m-1:int(rnd()%m));
            if(!a[idx]) {a[idx]=1; j++;}
        }
        int s[MAXT]; syndrome(a,m,t,s);
        bool ok=decode(s,m,t,b);
        if(w[k]<=t) require_ok(ok && memcmp(a,b,m)==0,"correctable vector");
        else if(ok) require_ok(!hash_equal(a,b,m,60),"undetected synthetic discrepancy");
    }
    memset(a,0,m); memset(b,0,m); a[m-1]=1;
    require_ok(!hash_equal(a,b,m,60),"single-bit tag test");
    free(a); free(b);
    puts("decoder vectors and Toeplitz spot checks passed");
}
struct Design {
    double k,t,c,cut;
    int nx,ny,n0,rounds,quota[5],r,tau,ell;
    int clicks;
};
static void run(const Design &d) {
    int m=d.quota[d.rounds-1];
    init_field(d.r);
    require_ok(m<field && 2*m>=field && d.tau<=MAXT,"parameters");
    decoder_tests(m,d.tau);
    double s=sqrt(2.),A=2-s,V=cosh(s*d.t),b=exp(2*d.k*d.t)*cosh(d.t);
    double D=V+1+2*b, p=V/D, q=2*b/D, x=tanh(d.t), u=tanh(s*d.t);
    if(d.clicks) {
        double alpha=4.*(s-1)*(s-1);
        double pm=alpha*(p*(1-u)/2+q*(1-x)/(2*s)+1/(4*D));
        require_ok(pm>0 && pm<1,"local click probability");
        int z=0;
        for(int i=0;i<d.nx;i++) z+=uniform()<pm;
        printf("N=%d clicks=%d limit=%d\n",d.nx+d.n0,z,d.clicks);
        require_ok(z<=d.clicks,"synthetic click threshold");
    } else {
        double r0=1-p-q/2, rminus=(A+q*(1/s-x)+s*p*(1-u)-A*r0)/4;
        require_ok(rminus>=0 && r0+rminus<1,"POVM probabilities");
        int neg=0,zero=0,yes=0;
        for(int i=0;i<d.nx;i++) {
            double w=uniform();
            if(w<rminus) ++neg;
            else if(w<rminus+r0) ++zero;
        }
        for(int i=0;i<d.ny;i++) yes+=uniform()<q;
        double score=(4.*neg+A*zero)/d.nx+(d.c-1/s)*yes/d.ny;
        printf("N=%d score=%.9f cut=%.9f\n",d.nx+d.ny+d.n0,score,d.cut);
        require_ok(score<=d.cut,"synthetic score outside acceptance region");
    }
    // Use one byte per raw pair. Two low bits are Alice's and Bob's outcomes.
    int count=d.n0;
    uint8_t *ab=(uint8_t*)malloc(count);
    require_ok(ab!=NULL,"pair storage");
    for(int i=0;i<count;i++) {
        int ai=int(rnd()&1), bi=ai^(uniform()>=q);
        ab[i]=uint8_t(ai+2*bi);
    }
    for(int r=0;r<d.rounds;r++) {
        int kept=0;
        for(int i=0;i+1<count;i+=2) {
            int reports=ab[i]^ab[i+1];
            if(reports==0 || reports==3) ab[kept++]=ab[i];
        }
        count=d.quota[r];
        printf("round %d accepted %d quota %d\n",r+1,kept,count);
        require_ok(kept>=count,"synthetic shortfall");
    }
    uint8_t *a=(uint8_t*)malloc(m),*bstr=(uint8_t*)malloc(m),*err=(uint8_t*)malloc(m);
    int errors=0;
    for(int j=0;j<m;j++) { a[j]=ab[j]&1; bstr[j]=ab[j]>>1; errors+=a[j]!=bstr[j]; }
    free(ab);
    int h1[MAXT],h2[MAXT];
    syndrome(a,m,d.tau,h1); syndrome(bstr,m,d.tau,h2);
    for(int i=0;i<d.tau;i++) h2[i]^=h1[i];
    require_ok(decode(h2,m,d.tau,err),"synthetic decode failure");
    for(int j=0;j<m;j++) bstr[j]^=err[j];
    require_ok(hash_equal(a,bstr,m,60),"verification tag");
    require_ok(memcmp(a,bstr,m)==0,"synthetic recovery");
    require_ok(hash_equal(a,bstr,m,d.ell),"privacy hash agreement");
    printf("errors %d corrected, %d output bits agree\n",errors,d.ell);
    free(a);free(bstr);free(err);
}
int main() {
    const Design designs[]={
        {.16,3.678,.966,.5702,1500000,300000,1200000,4,{306600,83800,27700,12000,0},14,90,512,0},
        {.119,2.,.948,.58185,30000000,5000000,65000000,5,{16477000,4349000,1306500,509500,244000},18,145,1024,0},
        {.16,3.678,0.,0.,240000,0,510000,4,{129000,34900,11400,4900,0},13,48,512,330},
        {.16,3.678,0.,0.,300000,0,700000,4,{177500,48000,15650,6700,0},13,63,512,608}
    };
    for(const auto &d:designs) run(d);
    puts("PASS (synthetic tests only)");
    return 0;
}
