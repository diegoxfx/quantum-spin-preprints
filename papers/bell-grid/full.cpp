// Exact dynamic program for integer local effects in rotating bases.
// Compile with a C++17 compiler, no external libraries required.
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <ctime>
#include <cstdio>
#include <cstdlib>
#include <map>
#include <vector>
#include <unordered_map>
#include <utility>
#include <limits>

using namespace std;
using ll = long long;
using ID = uint16_t;
using Key = uint64_t;
#include <cmath>

// For 1 <= depth <= 3, all four-site determinant rewards are in
// Z[sqrt(2),sqrt(3)]. Only their two conjugate square norms are
// needed to compare them. The large sign computations use 128 bits.
struct Weight {
    ll a,b,c,d;
    Weight(ll x=0,ll y=0,ll z=0,ll t=0):a(x),b(y),c(z),d(t){}
    Weight operator+(const Weight &w) const {
        return {a+w.a,b+w.b,c+w.c,d+w.d};
    }
    Weight operator-(const Weight &w) const {
        return {a-w.a,b-w.b,c-w.c,d-w.d};
    }
    Weight operator*(const Weight &w) const {
        return {a*w.a+2*b*w.b+3*c*w.c+6*d*w.d,
                b*w.a+a*w.b+3*d*w.c+3*c*w.d,
                c*w.a+a*w.c+2*d*w.b+2*b*w.d,
                d*w.a+a*w.d+b*w.c+c*w.b};
    }
    static int simple(ll x,ll y){
        if(!x&&!y)return 0;
        if(x>=0&&y>=0)return 1;
        if(x<=0&&y<=0)return -1;
        return ((__int128)x*x>2*(__int128)y*y)==(x>0)?1:-1;
    }
    int sign() const{
        int x=simple(a,b), y=simple(c,d);
        if(!x)return y;
        if(!y||x==y)return x;
        return x*simple(a*a+2*b*b-3*c*c-6*d*d,2*a*b-6*c*d);
    }
    bool operator<(const Weight& w)const{return (*this-w).sign()<0;}
    double value()const{return a+b*sqrt(2.)+c*sqrt(3.)+d*sqrt(6.);}
};

using Node = array<ID,4>;
using Digits = array<int,4>;
using Action = pair<ID,ID>;
int depth=2, method=1, family=2;
int root, minusGraph, plusGraph;
ll edges=0, folds=0;
struct Rad {
    ll a,b;
    Rad(ll x=0,ll y=0):a(x),b(y){}
    Rad operator+(const Rad& t)const{return {a+t.a,b+t.b};}
    Rad operator-(const Rad& t)const{return {a-t.a,b-t.b};}
    Rad operator*(const Rad& t)const{return {a*t.a+2*b*t.b,a*t.b+b*t.a};}
    bool nonneg()const{
        if(a>=0)return b>=0 || a*a>=2*b*b;
        return b>=0 && a*a<=2*b*b;
    }
    bool operator<(const Rad& t)const {return a!=t.a?a<t.a:b<t.b;}
    bool zero() const {return !a&&!b;}
};
using Mat = array<array<Rad,4>,4>;
Mat minusM(const Mat& e,const Mat& f){
    Mat h;
    for(int i=0;i<4;++i)for(int j=0;j<4;++j)h[i][j]=e[i][j]-f[i][j];
    return h;
}

inline Rad det3(const Mat& a,int i,int j,int k,int p,int q,int r){
    return a[i][p]*(a[j][q]*a[k][r]-a[j][r]*a[k][q])
          -a[i][q]*(a[j][p]*a[k][r]-a[j][r]*a[k][p])
          +a[i][r]*(a[j][p]*a[k][q]-a[j][q]*a[k][p]);
}
bool psd(const Mat& a){
    for(int i=0;i<4;++i)if(!a[i][i].nonneg())return false;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)
        if(!(a[i][i]*a[j][j]-a[i][j]*a[j][i]).nonneg())return false;
    for(int i=0;i<4;++i)for(int j=i+1;j<4;++j)for(int k=j+1;k<4;++k)
        if(!det3(a,i,j,k,i,j,k).nonneg())return false;
    return (a[0][0]*det3(a,1,2,3,1,2,3)-a[0][1]*det3(a,1,2,3,0,2,3)
           +a[0][2]*det3(a,1,2,3,0,1,3)-a[0][3]*det3(a,1,2,3,0,1,2)).nonneg();
}
const Rad trig[8]={{0,1},1,0,-1,{0,-1},-1,0,1};
Rad cs(int k){return trig[(k+32)&7];}
Rad sn(int k){return cs(k-2);}
int eps(int g){return (g&8)?-1:1;}
int turn(int g,int k){return (g+eps(g)*k+16)&7;}
// Four times the effect. Columns are (u, +/-v)/sqrt(2) and
// (u_perp, +/-v_perp)/sqrt(2), where u and v have angles k*pi/4,l*pi/4.
Mat effect(int k,int l,const Digits& n) {
    Mat a{};
    for(int j=0;j<4;++j){
        int p=k+(j&2),q=l+(j&2)+4*(j&1);
        Rad v[4]={cs(p),sn(p),cs(q),sn(q)};
        for(int u=0;u<4;++u)for(int w=0;w<4;++w)
            a[u][w]=a[u][w]+v[u]*v[w]*n[j];
    }
    return a;
}
struct Local{
    int k,l,tr,rank;
    Digits n;
    Mat e;
    ID sym[16][16], mind[16], mask[16], best, rev, flat;
    Weight pay=1;
    vector<Action> actions;
};
vector<Local> site(1);
map<Mat,ID> idx;
ID lookup(int k,int l,Digits d){
    auto f=idx.find(effect(k,l,d));
    assert(f!=idx.end());
    return f->second;
}
Weight payout(int a,int b){
    if(method==0)return a+b; // twice the arithmetic mean
    if(method==2)return min(a,b); // local correction to equal weights
    switch(a*b) {
        case 1:return 1;
        case 2:return {0,1};
        case 3:return {0,0,1};
        case 4:return 2;
        case 6:return {0,0,0,1};
        case 9:return 3;
        default:abort();
    }
}
void states(){
    int base=depth+1;
    // The first two chart angles range over the axes modulo pi,
    // and exchanging both axes simultaneously only reorders columns.
    for(int k=0;k<2;++k)for(int l=0;l<4;++l)
    for(int code=1;code<base*base*base*base;++code){
        int t=code,tr=0,rank=0;
        Digits n;
        for(auto& x:n){x=t%base;t/=base;tr+=x;rank+=(x>0);}
        if(n[0]+n[1]==0 || n[2]+n[3]==0)continue;
        Mat m=effect(k,l,n);
        if(!idx.emplace(m,(ID)site.size()).second)continue;
        site.push_back({k,l,tr,rank,n,m});
    }
    assert(site.size()<1800);
    for(int i=1;i<(int)site.size();++i){
        auto &s=site[i];
        s.rev=lookup(s.l,s.k,s.n);s.best=i;s.flat=i;
        if(s.rank==2){
            s.pay=payout(s.n[0]+s.n[1],s.n[2]+s.n[3]);
            Digits d=s.n;
            for(auto& x:d)x=x>0;
            s.flat=lookup(s.k,s.l,d);
        }
        for(int g=0;g<16;++g){
            s.mind[g]=65535;s.mask[g]=0;
            for(int h=0;h<16;++h){
                Digits d=s.n;
                if(eps(g)!=eps(h))swap(d[2],d[3]);
                ID j=lookup(turn(g,s.k),turn(h,s.l),d);
                s.sym[g][h]=j;
                if(j<s.mind[g])s.mind[g]=j,s.mask[g]=0;
                if(j==s.mind[g])s.mask[g]|=(1<<h);
                s.best=min(s.best,j);
            }
        }
        assert(s.sym[0][0]==i);
    }
    root=lookup(0,0,{depth,depth,depth,depth});
    minusGraph=lookup(0,0,{0,1,0,1});
    plusGraph=lookup(0,0,{1,0,1,0});
    assert(site[root].best==root);
}
int graphMap[65536];
vector<vector<unsigned char>> dom;

using Choices=array<ID,6>;
vector<vector<Choices>> extra;
ll nb_ext[7];
void extend(const Local&s, int rep,const vector<ID>&pool, Choices picked, int len, int tr,const Mat &rem){
    // With >= 3 live children no term may leave a live complement.
    // Else its complement is a smaller parent and a binary step suffices.
    for (int i=0;i<(int)pool.size();++i) {
        ID ch=pool[i];
        const auto &q=site[ch];
        int next=tr-q.tr;
        if (len<2 && next<2*(2-len)) continue;
        if (next<0) continue;
        Mat r=minusM(rem,q.e);
        if (!psd(r)) continue;
        if (idx.count(minusM(s.e,q.e))) continue;
        picked[len]=ch;
        bool bad=false;
        for(int j=0;j<len && !bad;++j){
            Mat sum{};
            for(int p=0;p<4;++p)for(int t=0;t<4;++t)
                sum[p][t]=q.e[p][t]+site[picked[j]].e[p][t];
            if(idx.count(sum))bad=true; // handled by a smaller number of children
        }
        if(bad) continue;
        if(len>=2){
            ++nb_ext[len+1];
            extra[rep].push_back(picked);
        }
        if(next>=2){
            vector<ID> smaller;
            for(int j=i;j<(int)pool.size();++j)
                if(site[pool[j]].tr<=next && psd(minusM(r,site[pool[j]].e)))
                    smaller.push_back(pool[j]);
            if(!smaller.empty())extend(s,rep,smaller,picked,len+1,next,r);
        }
        picked[len]=0;
    }
}

void split_lists(){
    int n=(int)site.size();
    int orbs=0,maxcount=0,splitcount=0,uniq=0,nb=0;
    extra.resize(n);
    dom.assign(n,vector<unsigned char>(n));dom[0][0]=1;
    for(int i=1;i<n;++i){
        auto &s=site[i];dom[i][0]=1;
        if(s.rank==2){
            int g=0;
            while(g<16 && s.sym[0][g]!=plusGraph)++g;
            if(i==s.flat)assert(g<16);
            graphMap[i]=g;
        }
        for(int j=1;j<n;++j)if(site[j].tr<=s.tr)
            dom[i][j]=psd(minusM(s.e,site[j].e));
    }
    for(int i=1;i<n;++i){
        auto &s=site[i];
        if(s.best!=i)continue;
        orbs++;
        if(s.rank==2)continue;
        vector<Action> acts;
        vector<ID> subs;
        for(int j=1;j<n;++j)if(j!=i && dom[i][j])subs.push_back(j);
        if(i==root)printf("Proper live subeffects of the initial local effect: %zu\n",subs.size());
        for(ID j:subs){
            Mat residual=minusM(s.e,site[j].e);
            auto it=idx.find(residual);
            if(it!=idx.end()){
                if(j<=it->second)acts.emplace_back(j,it->second);
                continue;
            }
            if(!family){
                acts.emplace_back(j,0);
                continue;
            }
            // If the other child can be made live, the singleton
            // action is dominated. We remove all dominated pairs below.
            bool found=false;
            for(ID k:subs)if(site[k].tr+site[j].tr<=s.tr &&
                   psd(minusM(residual,site[k].e))){
                if(j<=k)acts.emplace_back(j,k);
                found=true;
            }
            if(!found)acts.emplace_back(j,0);
        }
        auto total=[](Action a){return (a.first?site[a.first].tr:0)+(a.second?site[a.second].tr:0);};
        sort(acts.begin(),acts.end(),[&](Action a,Action b){return total(a)>total(b);});
        for(auto [j,k]:acts){
            bool skip=false;
            for(auto [a,b]:s.actions){
                if((dom[a][j]&&dom[b][k])||(dom[a][k]&&dom[b][j])){
                    skip=true;break;
                }
            }
            if(!skip)s.actions.emplace_back(j,k);
        }
        uniq+=s.actions.size();
        if(family==2) extend(s,i,subs,Choices{},0,s.tr,s.e);
    }
    for(int i=1;i<n;++i){
        auto &s=site[i];
        if(s.rank==2)continue;
        auto &o=site[s.best];
        if(s.best!=i) {
            int g=0;
            while(o.sym[g/16][g%16]!=i)++g;
            assert(g<256);
            for(auto u:extra[s.best]){
                for(auto&z:u)if(z)z=site[z].sym[g/16][g%16];
                extra[i].push_back(u);
            }
            for(auto [j,k]:o.actions)
                s.actions.emplace_back(site[j].sym[g/16][g%16],k?site[k].sym[g/16][g%16]:0);
        }
        splitcount+=s.actions.size();
        maxcount=max(maxcount,(int)s.actions.size());
        for(auto [j,k]:s.actions){
            if(!k)continue;
            Mat rem=minusM(minusM(s.e,site[j].e),site[k].e);
            assert(psd(rem));
            nb+=site[j].tr+site[k].tr<s.tr;
        }
    }
    printf("Additional representative actions of arity 3 to 6: %lld %lld %lld %lld\n",nb_ext[3],nb_ext[4],nb_ext[5],nb_ext[6]);
    printf("Local alphabet %d, orbits %d, binary/single actions %d, orbit representatives %d, max actions %d, pairs with slack %d\n",n-1,orbs,splitcount,uniq,maxcount,nb);
}
struct Canon {
    Key best=numeric_limits<Key>::max();
    int k;
    ID seq[4];
    // Lexicographic minimization along an oriented polygon.
    inline void visit(int i,int g,int g0,Key pref){
        auto &s=site[seq[i]];
        if(i+1==k){
            best=min(best,pref|s.sym[g][g0]);return;
        }
        int shift=16*(k-i-1);
        Key next=pref|(Key(s.mind[g])<<shift);
        if(next>=best)return;
        unsigned m=s.mask[g];
        do {
            int h=__builtin_ctz(m);m &= m-1;
            visit(i+1,h,g0,next);
        } while(m);
    }
    Key run(Node &v,int n){
        k=n;
        // A reversal transposes every graph.
        if(n==1){
            auto &s=site[v[0]],&t=site[s.rev];
            for(int g=0;g<16;++g)best=min(best,Key(min(s.sym[g][g],t.sym[g][g])));
        }else{
            ID first=65535;
            for(int i=0;i<n;++i){
                first=min(first,site[v[i]].best);
                first=min(first,site[site[v[i]].rev].best);
            }
            for(int i=0;i<n;++i)for(int rev=0;rev<=1;++rev){
                ID a=rev?site[v[i]].rev:v[i];
                if(site[a].best!=first)continue;
                for(int j=0;j<n;++j)
                    seq[j]=rev?site[v[(i+n-j)%n]].rev:v[(i+j)%n];
                for(int g=0;g<16;++g)if(site[a].mind[g]==first)visit(0,g,g,0);
            }
        }
        Key x=best;
        for(int i=k-1;i>=0;--i){v[i]=ID(x&65535);x>>=16;}
        return best;
    }
};
unordered_map<Key, Weight> memo;
ll counts[5], trials[5];
Weight solve(Node v,int n);
inline Weight child(Node v,int n,int i,ID j){
    if(j==0)return 0;
    auto &s=site[j];
    if(s.rank==2){
        if(n==1)return s.flat==minusGraph?s.pay:0;
        int g=graphMap[s.flat];
        assert(g>=0&&g<16);
        int k=(i+1)%n;
        v[k]=site[v[k]].sym[g][0];
        for(int a=i;a+1<n;++a)v[a]=v[a+1];
        return s.pay*solve(v,n-1);
    }
    v[i]=j;
    return solve(v,n);
}
Weight solve(Node v,int n){
    ++folds;
    Canon co;
    Key q=co.run(v,n);
    auto it=memo.find(q);
    if(it!=memo.end())return it->second;
    ++counts[n];
    Weight best=0;
    // Every child has strictly smaller total trace over the open sites.
    static Weight cache[49][1800];
    static unsigned char done[49][1800];
    int t=0;
    for(int i=0;i<n;++i)t+=site[v[i]].tr;
    assert(t>0&&t<=48);
    fill_n(done[t],site.size(),0);
    auto get=[&](int i,ID j)->Weight {
        if(done[t][j]!=i+1){
            cache[t][j]=child(v,n,i,j);
            done[t][j]=i+1;
        }
        return cache[t][j];
    };
    for(int i=0;i<n;++i){
        for(auto a:extra[v[i]]){
            Weight bill;
            for(auto ch:a){if(!ch)break;bill=bill+get(i,ch);}
            best=max(bill,best);
            ++edges;
            ++trials[n];
        }
        for(auto [j,k]:site[v[i]].actions){
            Weight bill=get(i,j)+get(i,k);
            best=max(bill,best);
            ++edges;
            ++trials[n];
        }
    }
    memo[q]=best;
    if((memo.size()%1000000)==0)printf("computed %zu stages, %lld calls\n",memo.size(),folds);
    return best;
}
int main(int argc,char** argv){
    setbuf(stdout,nullptr);
    if(argc>=2)depth=atoi(argv[1]);
    if(argc>=3)method=atoi(argv[2]);
    if(argc>=4)family=atoi(argv[3]);
    if(depth<1||depth>3||method<0||method>2||family<0||family>2)return 2;
    states();
    split_lists();
    if(argc>=5)return 0;
    Node v;
    v.fill(root);
    ll den=32;
    for(int t=0;t<4;++t)den*=(method==0?2:1)*depth;
    if(depth==3)memo.reserve(30000000);
    Weight num=solve(v,4);
    printf("Mesh %d, method %d, family %d\n",depth,method,family);
    for(int i=1;i<=4;++i)printf("Open sites %d: %lld states, %lld actions\n",i,counts[i],trials[i]);
    printf("Total %zu states, %lld actions, %lld calls\n",memo.size(),edges,folds);
    printf("Payoff (%lld + %lld sqrt2 + %lld sqrt3 + %lld sqrt6)/%lld = %.13f\n",
            num.a,num.b,num.c,num.d,den,num.value()/den);
    if(num<Weight(den/4)||Weight(den)<num)return 3;
    if(method!=0 && (num-Weight(den/4)).sign())return 5;
    return 0;
}
