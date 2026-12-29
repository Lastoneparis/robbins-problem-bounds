// sim12.cpp -- simulation of the modified problem of note.tex (M1)-(M5), written from the text and not from the program.
// The player uses the centre table (DUMP output of low13, stdin) of the current step.  Its mean loss is >= E v(0,empty) >= the lower bound.
// usage: DUMP=1 ../lower/low13 LOSS K N W rnum D0 T nsub 2>&1 >/dev/null | ./sim12 LOSS K N W rnum D0 T paths seed [p]
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <random>
#include <string>
#include <algorithm>
#include <unordered_map>
using namespace std;
int main(int c,char**a){int LOSS=atoi(a[1]),K=atoi(a[2]),N=atoi(a[3]);double W=atof(a[4]),r=atof(a[5])/1024,D0=atof(a[6]),T=atof(a[7]);long np=atol(a[8]);double PP=c>10?atof(a[10]):1;mt19937_64 g(atol(a[9]));
  double be=LOSS?3:2,ga=LOSS?2:1;int J=ceil(T/-log(r));vector<unordered_map<unsigned long,double>> h(J+1);
  auto key=[&](vector<int> b){sort(b.begin(),b.end());unsigned long k=1;for(int x:b)k=k*41+x;return k;};
  static char line[4096];while(fgets(line,4096,stdin)){if(line[0]!='T')continue;char*p=line+1;int j=strtol(p,&p,10),m=strtol(p,&p,10);vector<int> b(m);for(int&x:b)x=strtol(p,&p,10);while(*p!='|')p++;h[j][key(b)]=strtod(p+1,0);}
  vector<double> top(K+1);for(int i=0;i<=K;i++)top[i]=W*pow(r,K-i);auto bin=[&](double y){int i=0;while(i<K&&y>top[i])i++;return i;};
  uniform_real_distribution<double> U(0,1);auto cost=[&](double s,int n,double z){double G=s*n+z;return G*G-s*(s-1)*n+z+be*G+ga;};auto sj=[&](int j){return max(1.,pow((pow(r,-(j+1))-1)/D0,PP));};
  double S1=0,S2=0;long early=0,late=0;for(long t=0;t<np;t++){struct L{double y;int b;};vector<L> x;double loss=-1;auto bs=[&](){vector<int> b;for(auto&l:x)b.push_back(l.b);return b;};
    for(int j=0;j<J&&loss<0;j++){double s=sj(j);int n=poisson_distribution<int>(W*(1-r))(g);vector<double> v(n);for(double&q:v)q=U(g)*(1-r);sort(v.begin(),v.end());
      for(double vv:v){double y=W*U(g),q=1-vv;int i=bin(y),ch=0;for(auto&l:x)if(l.b<i||(i&&l.b==i&&l.y<y))ch++;double C=cost(s,ch,q*y);
        // list after keeping
        vector<L> z=x;z.push_back({y,i});if((int)z.size()>N){int hb=0;for(auto&l:x)hb=max(hb,l.b);if(i>=hb)z=x;else{vector<int> id;for(int k=0;k<(int)x.size();k++)if(x[k].b==hb)id.push_back(k);z.erase(z.begin()+id[(size_t)(U(g)*id.size())]);}}
        vector<int> bz;for(auto&l:z)bz.push_back(l.b);double V=h[j][key(bz)]/s+(1-1/s)*h[j][key(bs())];if(C<=V){loss=C;break;}if(U(g)<1/s)x=z;}
      if(loss>=0)break;
      double st=cost(s,x.size(),r*W);if(st<=h[j][key(bs())]){loss=st;early++;break;}
      for(auto&l:x){l.y*=r;l.b=max(0,l.b-1);}
      double w=top[K]-top[K-1];int nb=poisson_distribution<int>((pow(r,-(j+1))-1)*w)(g);for(int k=0;k<nb;k++)if(U(g)<1/s&&(int)x.size()<N)x.push_back({W-w*U(g),K});
      double s2=j+1<=J?sj(j+1):s;if(s2>s){vector<L> z;for(auto&l:x)if(U(g)<s/s2)z.push_back(l);x=z;}}
    if(loss<0){late++;double s=sj(J),e=ga;for(size_t k=0;k<x.size();k++){e+=(1+be)*s*exp(-top[x[k].b]);for(size_t l=0;l<k;l++)e+=2*s*s*exp(-top[max(x[k].b,x[l].b)]);}loss=min(e,cost(s,x.size(),W));}
    S1+=loss;S2+=loss*loss;}
  S1/=np;S2/=np;printf("simulated loss of the table rule in the modified problem %.4f +- %.4f  (%ld paths; stopped by M5 %.3f, by M1 %.3f)\n",S1,sqrt((S2-S1*S1)/np),np,early/(double)np,late/(double)np);}
