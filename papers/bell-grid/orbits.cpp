// Independent orbit count by Burnside's formula, using the same alphabet.
// Compile beside full.cpp. No search or memoization is performed here.
#define main grid_main
#include "full.cpp"
#undef main

int mul(int g,int h){return turn(g,h)+((g^h)&8);}
void orbit_count(){
 static ll fixed[2][16][16];
 for(int rev=0;rev<2;++rev)for(int a=0;a<16;++a)for(int b=0;b<16;++b){
   for(int i=1;i<(int)site.size();++i)if(site[i].rank>2){
     auto& s=site[rev?site[i].rev:i];
     if(s.sym[a][b]==i)++fixed[rev][a][b];
   }
 }
 printf("Open: %lld\n",fixed[0][0][0]);
 for(int n=1;n<=4;++n){
   ll total=0;
   for(int k=0;k<n;++k)for(int rev=0;rev<2;++rev)for(int word=0;word<(1<<(4*n));++word){
      int g[5]={};
      for(int i=0;i<n;++i)g[i]=(word>>(4*i))&15;
      g[n]=g[0];
      bool done[4]={};
      ll ways=1;
      for(int i=0;i<n;++i)if(!done[i]){
         int a=0,b=0,r=0,j=i;
         do{
           done[j]=true;
           a=mul(a,g[j+r]);
           b=mul(b,g[j+1-r]);
           r^=rev;
           j=(k+(rev?n-j:j))%n;
         }while(j!=i);
         ways*=fixed[r][a][b];
      }
      total+=ways;
   }
   int cardinal=2*n*(1<<(4*n));
   assert(total%cardinal==0);
   printf("Open sites %d, upper orbit count %lld\n",n,total/cardinal);
 }
}

int main(int argc,char** argv){
    if(argc>1)depth=atoi(argv[1]);
    if(depth<1||depth>3)return 2;
    states();
    orbit_count();
    return 0;
}
