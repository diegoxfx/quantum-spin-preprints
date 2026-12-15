/* Fixed-horizon certificate for the two linear constraints in statistics.tex.
   C++17, standard headers only. No simulation or floating-point decisions. */
#include <stdint.h>
#include <stdio.h>

using Tick = uint64_t;
constexpr Tick S = 1000000000000ULL;
constexpr Tick size_limit = S / 100;
constexpr Tick power_target = S * 95 / 100;
constexpr int max_n = 7800;
constexpr int width = max_n + 10;
static_assert(UINT64_MAX / S >= 6350000ULL, "integer range insufficient");
static_assert(310103 + 689897 == 1000000);
static_assert(2139897 + 4140412 + 69691 == 6350000);
static_assert(3*2139897-69691 == 6350000);
static_assert(20LL*(2139897LL*1000000-310103LL*6350000) == 49LL*69691*1000000);
static Tick risk[2][width], power[2][width];
static Tick larger(Tick x, Tick y) {return x > y ? x : y;}

static int check(int n, int k, int penalty, Tick size_lo, Tick size_hi,
                 Tick pow_lo, Tick pow_hi) {
    Tick a=risk[n%2][k], b=power[n%2][k];
    printf("n=%d k=%d loss=%d, risk [%llu,%llu], power [%llu,%llu] in 1e-12 units\n",
           n,k,penalty,(unsigned long long)a,(unsigned long long)(a+n),
           (unsigned long long)b,(unsigned long long)(b+n));
    return size_lo<a && a+n<size_hi && a+n<=size_limit &&
           pow_lo<b && b+n<pow_hi && b>=power_target;
}

static bool run(int penalty, int horizon) {
    for(int i=0;i<2;++i)
        for(int j=0;j<width;++j) risk[i][j]=power[i][j]=(j==0?S:0);
    for(int n=1;n<=horizon;++n) {
        const Tick* old=risk[(n-1)%2];
        const Tick* prev=power[(n-1)%2];
        Tick* next=risk[n%2];
        Tick* alt=power[n%2];
        // j<=0 is accepting. No positive score increment exceeds one.
        // Entries above n have never been set and remain zero.
        for(int j=1;j<=n;++j) {
            Tick x=old[j-1], y=old[j];
            Tick z=penalty<0?0:old[j+penalty]; // -1 forbids every wrong answer
            Tick first=(310103*x+689897*y)/1000000;
            Tick second=(2139897*x+4140412*y+69691*z)/6350000;
            Tick third=(x+z)/2;
            next[j]=larger(first,larger(second,third));
            alt[j]=(prev[j-1]+2*prev[j])/3;
            if(n<6440 && penalty<0 && next[j]<=size_limit && alt[j]+n>=power_target) {
                printf("Threshold not excluded: n=%d j=%d\n",n,j);
                return false;
            }
        }
        if(n==6440 && penalty==8 &&
           !check(n,2085,penalty,9997000000ULL,9999000000ULL,950100000000ULL,950110000000ULL))
            return false;
        if(n==6600 && penalty==3 &&
           !check(n,2137,penalty,9975000000ULL,9976000000ULL,951610000000ULL,951620000000ULL))
            return false;
        if(n==7800 && penalty==3 &&
           !check(n,2517,penalty,9755000000ULL,9756000000ULL,977770000000ULL,977780000000ULL))
            return false;
    }
    return true;
}
// Conditional perturbations of at most 1/1000 under each hypothesis.
constexpr int NN=15000, offset=3*NN+5;
static Tick bad[2][NN+5], good[2][4*NN+10];
static_assert(2146247+4140412+63341==6350000);
static_assert(3LL*2146247-63341==1004LL*6350);
static_assert(20LL*(2146247LL*1000000-313553LL*6350000)==49LL*63341*1000000);
static bool perturbed() {
    bad[0][0]=bad[1][0]=good[0][offset]=S;
    for(int n=1;n<=NN;++n) {
        const Tick* a=bad[(n-1)%2];
        const Tick* b=good[(n-1)%2]+offset;
        Tick* t=bad[n%2];
        Tick* v=good[n%2]+offset;
        for(int j=1;j<=n;++j) {
            Tick x=a[j-1], y=a[j], z=a[j+3];
            t[j]=larger((313553*x+686447*y)/1000000,
                    larger((2146247*x+4140412*y+63341*z)/6350000,(501*x+499*z)/1000));
        }
        // For the comparison law there is no option to abstain forever.
        // Compute thresholds down to -3n, including paths that drop below zero.
        v[-3*n]=S;
        for(int j=-3*n+1;j<=-3*n+3;++j)
            v[j]=(2997*S+3*b[j+3])/3000;
        for(int j=-3*n+4;j<=n;++j)
            v[j]=(997*b[j-1]+2000*b[j]+3*b[j+3])/3000;
    }
    Tick a=bad[NN%2][4838], b=good[NN%2][offset+4838];
    printf("Perturbed n=%d k=4838, risk <= %llu and power >= %llu in 1e-12 units\n",
           NN,(unsigned long long)(a+NN),(unsigned long long)b);
    return a+NN<9943000000ULL && b>958650000000ULL;
}
int main() {
    if(!perturbed() || !run(-1,6439) || !run(8,6440) || !run(3,7800)) return 1;
    puts("All shorter horizons excluded for the monotone count-test class in the relaxed model.");
    return 0;
}
