// independent check: n iid uniforms, thresholds curve in log-time, final rank by counting
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <random>
#include <chrono>
#include <algorithm>
using namespace std;int main(int c,char**v){int seed=atoi(v[1]);double t[]={0,.1,.2,.35,.5,.75,1,1.4,1.9,2.5,3.5,5},b[]={2.209,2.316,2.414,2.546,2.659,2.804,2.916,3.023,3.078,3.078,3.078,3.078};
mt19937_64 g(seed);exponential_distribution<double>E(1);uniform_real_distribution<double>U;double S=0,Q=0,S2=0,Q2=0;long N=0;auto t0=chrono::steady_clock::now();
while(chrono::steady_clock::now()-t0<chrono::seconds(30)){for(int rep=0;rep<1000;rep++){
 // planar Poisson in log-time: hits at hazard b; generate atoms with height x<A in original scale
 double s=E(g)/1.0;int i=upper_bound(t,t+12,s)-t-1;double bb=i>=11?b[11]:b[i]+(b[i+1]-b[i])*(s-t[i])/(t[i+1]-t[i]);double H=0;for(int j=0;j<i;j++)H+=(b[j]+b[j+1])/2*(t[j+1]-t[j]);H+=(b[i]+bb)/2*(s-t[i]);double wt=bb*exp(-H+s);if(s>12){N++;continue;}double x=bb*U(g)*exp(s),T=1-exp(-s);
 // earlier atoms below x: Poisson process on [0,T]x[0,x], conditioned to be above curve
 double A=0;long k=0;double y=0;for(;;){y+=E(g)/x;if(y>=T)break;double h=x*U(g),a=-log1p(-y);int j=upper_bound(t,t+12,a)-t-1;double B=j>=11?b[11]:b[j]+(b[j+1]-b[j])*(a-t[j])/(t[j+1]-t[j]);if(h*(1-y)>B)k++;}
 double y2=T;for(;;){y2+=E(g)/x;if(y2>=1)break;k++;}
 double R=k+1;double f=wt*R*(R+1);S+=f;S2+=f*f;Q+=wt;Q2+=wt*wt;N++;}}
printf("%ld %.10g %.10g %.10g %.10g\n",N,S,S2,Q,Q2);}
