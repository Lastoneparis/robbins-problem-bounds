// low13.cpp -- certified version of low12: lower bounds for Robbins' problem, losses r(r+1) and r^2 (note.tex, Section "Second lower bound").
// usage: low13 LOSS K N W rnum D0 T nsub p [threads [checkpoint-file]]      LOSS 1: r(r+1), 0: r^2;  r = rnum/1024;  T fixes the number of steps J only.
// compile: clang++ -std=c++20 -O3 -mcpu=apple-m1 -frounding-math -ffp-contract=off low13.cpp -o low13        (arm64, IEEE 754 binary64)
//
// ROUNDING.  The whole program runs with rounding towards +infinity (each thread sets the mode; it is tested before and after every piece of work).
//  type I : enclosure of a real number, stored as (-lo,hi); every operation rounds both parts upwards.
//  type U : upper bound of a nonnegative real number; only + * max min sqrt and division by a positive LOWER bound are used.
//  type D : a double, taken as an exact real number: a free choice (h, kappa, E, bc, A*, kappa_*, S, places x near the roots, end points of substeps,
//           weights s_j), or an entry of the tables g,u,R (a true upper bound) and L (a true lower bound).
//  up(x), lo(x), hi(x) leave the types; dn_* are lower bounds, computed as negatives of quantities rounded upwards.
//  Names ending in _ap are approximations; they are used for free choices and for branches between valid bounds only.
// Tables: v = h+P+z, P = sum kappa_a xi_a;  -g <= E z <= u;  ||z|| <= R;  v >= L.  Time path in a substep: h(t) = chord - 4t(d-t)/d^2 E +- e2, kappa(t) = chord - 4t(d-t)/d^2 KE,
//  g,u,R(t) <= start value + slope*t (slopes pg,pu,pR), L(t) >= chord.
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <cstring>
#include <cfenv>
#include <vector>
#include <algorithm>
#include <thread>
#include <mutex>
#include <condition_variable>
#include <atomic>
#include <functional>
#include <string>
#include <unistd.h>
#include <arm_neon.h>
#pragma STDC FENV_ACCESS ON
using std::min; using std::max; using std::vector;
typedef double D;
#ifndef FAULT
#define FAULT 0            // tests only. 1: rounding to nearest, 2: downwards (11,12: the same without the test of the mode); 3..8: an error term with the wrong sign
#endif
static const int RMODE = FAULT==1||FAULT==11?FE_TONEAREST:FAULT==2||FAULT==12?FE_DOWNWARD:FE_UPWARD;
static inline D sgn(int f){return FAULT==f?-1.:1.;}                     // 1 in the real program
[[noreturn]] static void die(const char*s){fprintf(stderr,"FATAL: %s\n",s);fflush(stderr);_exit(3);}
static void rcheck(){ // the mode is upward for scalars and vectors
  volatile D one=1,tiny=0x1p-80,three=3;volatile D a=one+tiny,b=-one-tiny,c=one/three,e=-one/three,f=sqrt(three*one);
  volatile D x=one,y=tiny;float64x2_t v=vaddq_f64(vdupq_n_f64(x),vdupq_n_f64(y)),w=vaddq_f64(vdupq_n_f64(-x),vdupq_n_f64(-y));
  bool ok=a>1&&b==-1&&c>-e&&f*f>=3&&vgetq_lane_f64(v,0)>1&&vgetq_lane_f64(v,1)>1&&vgetq_lane_f64(w,0)==-1&&vgetq_lane_f64(w,1)==-1&&fegetround()==FE_UPWARD;
  if(!ok&&FAULT<10)die("rounding mode is not upward");}
static void rset(){if(fesetround(RMODE))die("fesetround");rcheck();}

// ---------- intervals
struct I{float64x2_t v;};
static inline I mk(D l,D h){float64x2_t t={-l,h};return{t};}
static inline I pt(D x){return mk(x,x);}
static inline D lo(I a){return -vgetq_lane_f64(a.v,0);}
static inline D hi(I a){return vgetq_lane_f64(a.v,1);}
static inline D nl(I a){return vgetq_lane_f64(a.v,0);}                                     // -lo
static inline float64x2_t sw(float64x2_t v){return vextq_f64(v,v,1);}
static inline I operator+(I a,I b){return{vaddq_f64(a.v,b.v)};}
static inline I operator-(I a){return{sw(a.v)};}
static inline I operator-(I a,I b){return{vaddq_f64(a.v,sw(b.v))};}
static inline I&operator+=(I&a,I b){a=a+b;return a;}
static inline I mulp(I a,D x){return{vmulq_n_f64(a.v,x)};}                                   // x>=0
static inline I operator*(I a,D x){return{vmaxq_f64(vmulq_n_f64(a.v,x),vmulq_n_f64(sw(a.v),-x))};} // any x: for x>=0 the first product is the larger one, for x<0 the second
static inline I operator*(D x,I a){return a*x;}
static inline I operator*(I a,I b){D bh=hi(b),bl=lo(b);float64x2_t s=sw(a.v);
  return{vmaxq_f64(vmaxq_f64(vmulq_n_f64(a.v,bh),vmulq_n_f64(a.v,bl)),vmaxq_f64(vmulq_n_f64(s,-bh),vmulq_n_f64(s,-bl)))};}
static inline I nn(I a){return{vminq_f64(a.v,(float64x2_t){0,INFINITY})};}                     // the real number is known to be >=0: lo:=max(lo,0)
static inline I pp(I a,I b){float64x2_t t={lo(b),hi(b)};return{vmulq_f64(a.v,t)};}             // both lower ends >=0
static inline I div(I a,I b){D bl=lo(b),bh=hi(b);if(!(bl>0))die("division");return{vmaxq_f64(vdivq_f64(a.v,vdupq_n_f64(bl)),vdivq_f64(a.v,vdupq_n_f64(bh)))};}
static inline I div(I a,D b){if(!(b>0))die("division");return{vdivq_f64(a.v,vdupq_n_f64(b))};}
static inline I sqr(I a){D l=lo(a),h=hi(a);if(l>=0)return pp(a,a);if(h<=0){I b=-a;return pp(b,b);}D m=max(-l,h);return mk(0,m*m);}
static inline D sab(I a){return max(max(nl(a),hi(a)),0.);}                                     // sup |a|
static inline I hull(I a,I b){return{vmaxq_f64(a.v,b.v)};}
// ---------- upper bounds of nonnegative numbers
struct U{D x;U():x(0){}explicit U(D y):x(y){}};
static inline U operator+(U a,U b){return U(a.x+b.x);} static inline U operator*(U a,U b){return U(a.x*b.x);}
static inline U&operator+=(U&a,U b){a.x+=b.x;return a;}
static inline U umax(U a,U b){return a.x>b.x?a:b;} static inline U umin(U a,U b){return a.x<b.x?a:b;}
static inline U usqrt(U a){return U(sqrt(a.x));}
static inline U pos(D x){if(x!=x)die("NaN");return U(x>0?x:0.);} // upper bound of x^+
static inline U up(I a){return pos(hi(a));}
static inline U udiv(U a,D low){if(!(low>0))die("udiv");return U(a.x/low);}
static inline D dn_mul(D a,D b){return -((-a)*b);} static inline D dn_add(D a,D b){return -((-a)-b);} static inline D dn_sub(D a,D b){return -(b-a);} static inline D dn_div(D a,D b){return -((-a)/b);}
static inline D dn_sqrt(D a){if(!(a>0))return 0;D s=sqrt(a);if(s*s<=a)return s;return nextafter(s,0.);}  // s>=sqrt(a) is the least such double; s*s<=a (rounded up) only if exact
static inline U absdiff(D a,D b){return U(max(max(a-b,b-a),0.));}

// ---------- parameters and tables of constants
static const int MN=10,MK=40,N1=MN+1,K1=MK+1,NV=8;
static int K,N,nsub,NT=1,J,LOSS; static D be,ga,W,r,D0,Tend,pw_;
static long C[110][44],off[N1+1],sz[N1+1],S;
static I g_[K1],a_[K1],h_[K1]; static U hU[K1]; static D hL[K1];   // ends, widths of the bins
static D s; static I is,js; static U isU,jsU; static D isL,jsL;       // weight, 1/s, 1-1/s
struct Q{D h,g,u,R,L;}; struct P{D E,e2,pg,pu,pR;};
static Q*X,*Y; static P*Pt; static D*KX,*KY,*KE;
static I FULL[N1+4][N1+4][3];                  // int_0^1 x^k pmf(n,j)(x) dx
static I TH[N1][3][N1][5];                     // int over the part [pr/3,(pr+1)/3] of w^k pmf(n,j)(x) dx,  x=(pr+w)/3
static D THa[N1][3][N1][5];
static I BB[NV][NV],CC[NV];                    // int int min(x,x')-xx' over parts;  int x(1-x)/2
static U PMAX[N1][N1][NV],PMODE[N1][N1]; static D PMID[N1][N1][NV],Cd[24][24];

static I ipow(I a,int n){I t=pt(1);while(n-->0)t=pp(t,a);return t;}  // a>=0
static I expneg1(D x){ // exp(-x), x>=0 exact: Taylor polynomial at x/2^k <= 1/8 (alternating, decreasing terms), then squaring
  int k=0;D y=x;while(y>.125){y*=.5;k++;}
  I t=pt(1),sum=pt(1);for(int i=1;i<=14;i++){t=div(mulp(t,y),(D)i);if(i==14){sum=hull(sum,sum+t);break;}sum=i&1?sum-t:sum+t;}  // remainder after the odd power 13 is in [0,term 14]
  sum=nn(sum);while(k--)sum=pp(sum,sum);return sum;}
static I expneg(I x){D l=max(lo(x),0.),h=max(hi(x),0.);return mk(lo(expneg1(h)),hi(expneg1(l)));}
static I pmfI(int n,int j,I x){return mulp(pp(ipow(x,j),ipow(nn(pt(1)-x),n-j)),Cd[n][j]);}   // 0<=x<=1
static void constants(){
  for(int n=0;n<110;n++){C[n][0]=1;for(int j=1;j<44;j++)C[n][j]=n?min(C[n-1][j-1]+C[n-1][j],1L<<61):0;}
  for(int n=0;n<24;n++)for(int j=0;j<24;j++)Cd[n][j]=(D)C[n][j];
  for(int n=0;n<N1+4;n++)for(int j=0;j<=n;j++){D num=1,den=n+1;FULL[n][j][0]=div(pt(1),den);for(int k=1;k<3;k++){num*=j+k;den*=n+1+k;FULL[n][j][k]=div(pt(num),den);}}  // small integers: exact
  long Lc=360360; // lcm(1..15)
  for(int n=0;n<=MN;n++)for(int pr=0;pr<3;pr++)for(int j=0;j<=n;j++){ // C(n,j) (pr+w)^j (3-pr-w)^(n-j) / 3^n * dw/3, integer coefficients
    __int128 p[MN+2]={0};p[0]=C[n][j];int dg=0;for(int q=0;q<n;q++){long c0=q<j?pr:3-pr,c1=q<j?1:-1;for(int l=dg+1;l>=0;l--)p[l]=p[l]*c0+(l?p[l-1]*c1:0);dg++;}
    __int128 den=Lc;for(int q=0;q<=n;q++)den*=3;
    for(int k=0;k<5;k++){__int128 t=0;for(int l=0;l<=n;l++)t+=p[l]*(Lc/(k+l+1));if(t<0||t>den||den>((__int128)1<<53))die("moments");TH[n][pr][j][k]=div(pt((D)(long)t),(D)(long)den);THa[n][pr][j][k]=hi(TH[n][pr][j][k]);}}
  for(int a=0;a<NV;a++){D l=a/8.,u=(a+1)/8.;CC[a]=div(pt(u*u)-pt(l*l),4.)-div(pt(u*u*u)-pt(l*l*l),6.);
    for(int b=0;b<NV;b++){D ua=(a+.5)/8,ub=(b+.5)/8;BB[a][b]=mulp((a==b?pt(ua)-div(pt(.125),6.):pt(min(ua,ub)))-pt(ua*ub),1/64.);}} // the doubles here are exact (few bits)
  for(int n=0;n<=MN;n++)for(int j=0;j<=n;j++){I mo=n?div(pt(j),(D)n):pt(0);PMODE[n][j]=up(pmfI(n,j,mk(max(lo(mo),0.),min(hi(mo),1.))));
    for(int z=0;z<NV;z++){D l=z/8.,u=(z+1)/8.;PMAX[n][j][z]=j*8>=z*n&&j*8<=(z+1)*n?PMODE[n][j]:umax(up(pmfI(n,j,pt(l))),up(pmfI(n,j,pt(u))));PMID[n][j][z]=hi(pmfI(n,j,pt((z+.5)/8)));}}}
static inline U pmfmax(int n,int j,D a,D b){if(!n)return U(1);if((D)j<=n*b+1e-9&&(D)j>=n*a-1e-9)return PMODE[n][j];return umax(up(pmfI(n,j,pt(a))),up(pmfI(n,j,pt(b))));} // max over [a,b]
static inline D pmfmin(int n,int j,D a,D b){if(!n)return 1;return max(0.,min(lo(pmfI(n,j,pt(a))),lo(pmfI(n,j,pt(b)))));}   // unimodal: the least value is at an end

// ---------- lists (as in low12): k[0]<=k[1]<=..., rank within the length by the colexicographic order
static inline long rk(const int*k,int m){long t=off[m];for(int j=0;j<m;j++)t+=C[k[j]+j][j+1];return t;}
static inline void nextl(int*k,int m){int j=0;while(j<m-1&&k[j]==k[j+1])j++;k[j]++;for(int i=0;i<j;i++)k[i]=0;}
static inline long irk(const int*k,int m,int i){int kk[MN+2],p=0;while(p<m&&k[p]<=i){kk[p]=k[p];p++;}kk[p]=i;for(int j=p;j<m;j++)kk[j+1]=k[j];return rk(kk,m<N?m+1:N);} // full: the highest lump is dropped
static void ranks(const int*k,int m,long at,long*u){
  if(m<N){long suf[MN+2];suf[m]=0;for(int j=m-1;j>=0;j--)suf[j]=suf[j+1]+C[k[j]+j+1][j+2];long A=0;int p=0;for(int i=0;i<=K;i++){while(p<m&&k[p]<=i){A+=C[k[p]+p][p+1];p++;}u[i]=off[m+1]+A+C[i+p][p+1]+suf[p];}}
  else for(int i=0;i<=K;i++)u[i]=i>=k[m-1]?at:irk(k,m,i);}
// Blocks of consecutive ranks. Groups are done one after the other, the blocks of a group in parallel. Full lists: a block has fixed k[2..N-1] (N>=3; else single lists);
// c+i (i below the highest bin) lies in the same block with smaller rank, or in a block with smaller sum of the fixed entries.
struct Blk{long at,n;int m;signed char k[MN];}; static vector<vector<Blk>> G;
static void blocks(){G.clear();
  {vector<vector<Blk>> lv(N*K+1);int k[MN+2]={0},f=N>=3?2:0;Blk b;b.n=0;for(long i=0;i<sz[N];i++){if(i)nextl(k,N);bool nw=i==0||f==0;if(f){nw=nw||(k[0]==0&&k[1]==0);}
      if(nw){if(b.n){int t=0;for(int a=f;a<N;a++)t+=b.k[a];lv[t].push_back(b);}b.at=off[N]+i;b.n=0;b.m=N;for(int a=0;a<N;a++)b.k[a]=k[a];}b.n++;}
    int t=0;for(int a=f;a<N;a++)t+=b.k[a];lv[t].push_back(b);for(auto&v:lv)if(!v.empty())G.push_back(v);}
  for(int m=N-1;m>=0;m--){vector<Blk> v;int k[MN+2]={0};for(long i=0;i<sz[m];i++){if(i)nextl(k,m);if(i%128==0){Blk b;b.at=off[m]+i;b.n=min(128L,sz[m]-i);b.m=m;for(int a=0;a<m;a++)b.k[a]=k[a];v.push_back(b);}}G.push_back(v);}}
// ---------- threads
static vector<std::thread> pool; static std::mutex mx_; static std::condition_variable cv_,cd_; static long gen_=0; static int busy_=0; static bool stop_=false;
static std::atomic<long> next_; static const vector<Blk>*cur_; static std::function<void(const Blk&)> job_;
static void work(){rcheck();const long n=cur_->size(),ch=max(1L,min(16L,n/(8*NT)));for(;;){long a=next_.fetch_add(ch);if(a>=n)break;for(long b=a;b<min(n,a+ch);b++)job_((*cur_)[b]);}rcheck();}
static void worker(){rset();long seen=0;for(;;){{std::unique_lock<std::mutex> l(mx_);cv_.wait(l,[&]{return stop_||gen_!=seen;});if(stop_)return;seen=gen_;}work();{std::lock_guard<std::mutex> l(mx_);if(--busy_==0)cd_.notify_one();}}}
static void group(const vector<Blk>&v){cur_=&v;next_=0;if(NT>1){{std::lock_guard<std::mutex> l(mx_);busy_=NT-1;gen_++;}cv_.notify_all();}work();if(NT>1){std::unique_lock<std::mutex> l(mx_);cd_.wait(l,[]{return busy_==0;});}}
template<class F> static void all(F f){job_=[&](const Blk&b){int k[MN+2]={0};for(int a=0;a<b.m;a++)k[a]=b.k[a];for(long i=0;i<b.n;i++){if(i)nextl(k,b.m);f(b.at+i,b.m,k);}};for(auto&v:G)group(v);}

static I cost(int n,I z){I G_=pt(s)*pt(n)+z;return sqr(G_)-pt(s)*(pt(s)-pt(1))*pt(n)+z+mulp(G_,be)+pt(ga);}    // C_s(n,z)
static inline U norm12(const D*k,int m){D t=0;for(int a=0;a<m;a++)t+=k[a]*k[a];return usqrt(udiv(U(t),12));}   // || sum k_a xi_a ||

// ---------- stopping option: v := min(v,Ga)  (Lemma mean (c) with constant S, Lemma norm (a))
static void cap(long at,int m,I Ga){Q&x=X[at];if(!(x.g>=0&&x.u>=0&&x.R>=0&&x.L>=0&&x.h==x.h))die("cap: NaN or sign");D*kp=KX+at*N;const U Rv=U(x.R)+norm12(kp,m);const D Gl=lo(Ga),Gh=hi(Ga);  // Rv >= ||v-h||
  const I e=pt(x.h)-Ga;const D S_=max(max(sqrt(hi(e)*hi(e)+Rv.x*Rv.x),sab(e)),1e-30);               // S_>=|e|
  const I low=pt(x.h)-div(sqr(e+pt(S_)),4*S_)-nn(mulp(pt(1)-div(e,S_),.5))*x.g-div(pt(Rv.x)*pt(Rv.x),4*S_);
  D nh,nR;
  if(x.h<=Gl){nh=x.h;D pm=0;for(int a=0;a<m;a++)pm+=.5*fabs(kp[a]);const D room=dn_sub(Gl,x.h);                  // |P'| <= Ga-h needed
    if(pm<=room)nR=x.R;
    else{D f=max(0.,room/pm*(1-1e-14)),kn[MN],q=0,t=0;for(int a=0;a<m;a++){kn[a]=kp[a]*f;q+=.5*fabs(kn[a]);}if(!(q<=room))for(int a=0;a<m;a++)kn[a]=0;
      for(int a=0;a<m;a++){U c=absdiff(kp[a],kn[a]);t+=c.x*c.x;kp[a]=kn[a];}nR=(U(x.R)+usqrt(udiv(U(t),12))).x;}}
  else{nh=Gl;for(int a=0;a<m;a++)kp[a]=0;U th(1);if(x.h>x.L)th=umin(th,udiv(pos(Gh-x.L),dn_sub(x.h,x.L)));nR=(th*Rv+U(Gh-Gl)).x;}
  const D ng=up(pt(nh)-low).x,nu=pos(min(x.h+x.u,Gh)-nh).x;
  x.h=nh;x.g=ng;x.u=nu;x.R=nR;x.L=min(x.L,Gl);}
// ---------- L <= v <= cp
static void clip(Q&x,int m,D cp,const D*kp){const D h=x.h,l=x.L;x.g=max(0.,min(x.g,h-l));if(!(cp>l&&h>=l&&cp>=h))return;
  const I A=sqr(pt(h)-pt(l)),df=sqr(pt(cp)-pt(h))-A,q=div(df,pt(cp)-pt(l));  // chord of (x-h)^2 on [l,cp], at the mean of v
  const D t=hi(q)>0?min(h+x.u,cp)-l:dn_sub(min(dn_sub(h,x.g),cp),l);const I b2=A+q*pt(max(0.,t));
  x.R=min(x.R,(usqrt(up(b2))+norm12(kp,m)).x);}

// ---------- change of weight s1 -> s (each lump kept with probability s/s1), bin by bin, in place: shorter lists are done later
static void thin(D s1){I rr=div(pt(s),s1),rc=nn(pt(1)-rr);static I pb[N1][N1];for(int b=0;b<=N;b++)for(int g=0;g<=b;g++)pb[b][g]=mulp(pp(ipow(rr,g),ipow(rc,b-g)),Cd[b][g]);
  for(int nd=0;nd<=K;nd++)all([&](long at,int m,const int*k){int a=0,b=0;while(a<m&&k[a]<nd)a++;while(a+b<m&&k[a+b]==nd)b++;if(!b)return;
    int kk[MN+2];I h=pt(0),ky[MN];U g_1,u_1,R_1;D L_1=0;for(int q=0;q<m;q++)ky[q]=pt(0);
    for(int g=0;g<=b;g++){const I p=pb[b][g];const U pu=up(p);for(int q=0;q<a+g;q++)kk[q]=k[q];for(int w=a+b;w<m;w++)kk[w-b+g]=k[w];const long ii=g==b?at:rk(kk,m-b+g);const Q&B=X[ii];const D*kb=KX+ii*N;
      for(int q=0;q<a;q++)ky[q]+=p*kb[q];if(g){I pg=g==b?p:div(mulp(p,(D)g),(D)b);for(int q=a;q<a+b;q++)ky[q]+=pg*kb[a];}for(int q=a+b;q<m;q++)ky[q]+=p*kb[q-b+g];
      h+=p*B.h;g_1+=pu*U(B.g);u_1+=pu*U(B.u);R_1+=pu*U(B.R);L_1=dn_add(L_1,dn_mul(max(lo(p),0.),B.L));}
    D*kx=KX+at*N,t=0;for(int q=0;q<m;q++){kx[q]=hi(ky[q]);D c=sab(ky[q]-pt(kx[q]));t+=c*c;}
    const D h1=hi(h);const U dl(sab(h-pt(h1)));X[at]={h1,(g_1+dl).x,(u_1+dl).x,(R_1+dl+usqrt(udiv(U(t),12))).x,L_1};});}

// ---------- step boundary (Lemma batch): the batch of density De enters the top bin
static void batch(I De){const I lam=pp(De,h_[K]),la=pp(lam,is),lb=pp(la,js);I pw[N1+1],pb[N1+1],bi[N1+1][N1+1];pw[0]=expneg(la);pb[0]=expneg(lb);
  for(int n=1;n<=N;n++){pw[n]=div(pp(pw[n-1],la),(D)n);pb[n]=div(pp(pb[n-1],lb),(D)n);}
  for(int n=0;n<=N;n++)for(int i=0;i<=n;i++)bi[n][i]=mulp(pp(ipow(is,i),ipow(js,n-i)),Cd[n][i]);
  static I PH[N1][N1][N1],WW[N1][N1]; // PH[Jm][n][l] = P(second number, cut at Jm, is l | first is n);  WW[Jm][n]: law of the number cut at Jm
  for(int Jm=0;Jm<=N;Jm++){I tl=pt(1);for(int n=0;n<Jm;n++){WW[Jm][n]=pw[n];tl=tl-pw[n];I t=pt(1);for(int l=0;l<Jm;l++){I x=pt(0);for(int i=0;i<=min(n,l);i++)x+=pp(bi[n][i],pb[l-i]);PH[Jm][n][l]=x;t=t-x;}PH[Jm][n][Jm]=nn(t);}WW[Jm][Jm]=nn(tl);}
  const U c_vb=udiv(up(lam)*isU*isU,12);U sq12[N1];for(int n=0;n<=N;n++)sq12[n]=usqrt(udiv(U(n),12));
  all([&](long at,int m,const int*k){int kk[2*MN+2];for(int a=0;a<m;a++)kk[a]=k[a]?k[a]-1:0;const int Jm=N-m;const I*ww=WW[Jm];const Q*q[N1];const D*kq[N1];
    I A0=pt(0),ky[MN];U A1,A2,R2;D Lm=INFINITY;for(int a=0;a<m;a++)ky[a]=pt(0);
    for(int n=0;n<=Jm;n++){if(n)kk[m+n-1]=K;const long ii=rk(kk,m+n);q[n]=X+ii;kq[n]=KX+ii*N;const U w=up(ww[n]);A0+=ww[n]*q[n]->h;A1+=w*U(q[n]->g);A2+=w*U(q[n]->u);R2+=w*U(q[n]->R)*U(q[n]->R);Lm=min(Lm,q[n]->L);
      for(int a=0;a<m;a++)if(k[a]>1)ky[a]+=ww[n]*kq[n][a];}
    D*kn=KY+at*N,t0=0;for(int a=0;a<N;a++)kn[a]=0;for(int a=0;a<m;a++)if(k[a]>1){kn[a]=hi(ky[a]);D c=sab(ky[a]-pt(kn[a]));t0+=c*c;}
    const D h0=hi(A0),ka=.5*(A2.x-A1.x);const U dl(sab(A0-pt(h0))),dk=usqrt(udiv(U(t0),12));
    I var=pt(0),sf=pt(0),sk[MN];U cr;for(int a=0;a<m;a++)sk[a]=pt(0);
    for(int n=0;n<=Jm;n++){I w;if(n<Jm){I x=pt(0);for(int l=0;l<=Jm;l++)x+=PH[Jm][n][l]*(pt(q[l]->h)-A0);w=ww[n]*x;sf+=w;}else w=-sf;  // w = P(n)(ph_n-mean), sum over n = 0
      D t=0;for(int a=0;a<m;a++){if(k[a]<=1)continue;I y;if(n<Jm){I x=pt(0);for(int l=0;l<=Jm;l++)x+=PH[Jm][n][l]*(pt(kq[l][a])-ky[a]);y=ww[n]*x;sk[a]+=y;}else y=-sk[a];
        const D c=sab(y);t+=c*c;var+=div(y*(pt(kq[n][a])-pt(kn[a])),12.);}
      var+=w*(pt(q[n]->h)-pt(h0));cr+=up(w)*pos(q[n]->u-ka)+up(-w)*pos(q[n]->g+ka)+usqrt(udiv(U(t),12))*U(q[n]->R);}
    U vb,cb,kt;for(int n=1;n<=Jm;n++){const U c(fabs(kq[n][m+n-1]));kt=umax(kt,c);cb+=up(ww[n])*U(q[n]->R)*sq12[n];vb+=(up(pw[n-1])+(n==Jm?up(ww[n]):U(0)))*c*c;}
    vb=vb*c_vb;cb=cb*isU*kt;
    Y[at]={h0,(A1+dl).x,(A2+dl).x,(usqrt(R2+up(var)+U(2*sgn(6))*cr+vb+U(2)*cb)+dl+dk).x,Lm};});
  std::swap(X,Y);std::swap(KX,KY);}

// ---------- one cell: C~(j,x) = c0+x(c1+x c2), j own lumps below, x in [0,1] the place in the cell
struct Cf{I c0[N1],c1[N1],c2;D a0[N1],a1[N1],a2;                               // a*: approximations
  inline I at(int j,D x)const{return c0[j]+mulp(c1[j]+mulp(c2,x),x);} inline D ap(int j,D x)const{return a0[j]+x*(a1[j]+x*a2);}};
// truncated moments M_k = int_0^x t^k pmf(n,j)(t)dt = const*P(Bin(n+k+1,x) >= j+k+1)
static void momI(int n,int j,D x,I*M){if(x<=0){M[0]=M[1]=M[2]=pt(0);return;}if(x>=1){for(int k=0;k<3;k++)M[k]=FULL[n][j][k];return;}
  I px[N1+4],py[N1+4];const I y=pt(1)-pt(x);px[0]=py[0]=pt(1);for(int a=1;a<=n+3;a++){px[a]=mulp(px[a-1],x);py[a]=pp(py[a-1],y);}
  for(int k=0;k<3;k++){const int nn_=n+k+1;I t=pt(0);for(int a=j+k+1;a<=nn_;a++)t+=mulp(pp(px[a],py[nn_-a]),Cd[nn_][a]);M[k]=pp(t,FULL[n][j][k]);}}
static void momD(int n,int j,D x,D*M){if(x<=0){M[0]=M[1]=M[2]=0;return;}if(x>=1){for(int k=0;k<3;k++)M[k]=hi(FULL[n][j][k]);return;}
  D px[N1+4],py[N1+4],y=1-x;px[0]=py[0]=1;for(int a=1;a<=n+3;a++){px[a]=px[a-1]*x;py[a]=py[a-1]*y;}
  for(int k=0;k<3;k++){const int nn_=n+k+1;D t=0;for(int a=j+k+1;a<=nn_;a++)t+=px[a]*py[nn_-a]*Cd[nn_][a];M[k]=t*hi(FULL[n][j][k]);}}
static inline D root_ap(D c0,D c1,D c2,D V){if(c0>=V)return 0;if(c0+c1+c2<=V)return 1;const D dd=V-c0;return min(1.,max(0.,2*dd/(c1+sqrt(c1*c1+4*c2*dd))));}
static D Fap(const Cf&f,int n,D V,D*rt){D F=0;for(int j=0;j<=n;j++){const D x=rt[j]=root_ap(f.a0[j],f.a1[j],f.a2,V);if(n==0)F+=x*(f.a0[0]+x*(f.a1[0]/2+x*f.a2/3))+V*(1-x);else{D M[3];momD(n,j,x,M);F+=f.a0[j]*M[0]+f.a1[j]*M[1]+f.a2*M[2]+V*(hi(FULL[n][j][0])-M[0]);}}return F;}
// residual at the place x used for the root: the root is exact for the cost moved by at most this constant
static inline U resid(I c,D V_lo,D V_hi,D x){if(!(x>=0&&x<=1))die("place");U e;if(x>0)e=umax(e,pos(hi(c)-V_lo));if(x<1)e=umax(e,pos(V_hi-lo(c)));return e;}
// E min(C~,V) over the cell and the own lumps, with places rt; err >= largest residual.   Value without error is an upper bound, minus err a lower bound.
static I Fcert(const Cf&f,int n,I V,const D*rt,U&err){I F=pt(0);err=U(0);
  for(int j=0;j<=n;j++){const D x=rt[j];const I&c0=f.c0[j],&c1=f.c1[j];err=umax(err,resid(f.at(j,x),lo(V),hi(V),x));
    if(n==0)F+=mulp(c0+mulp(mulp(c1,.5)+mulp(div(f.c2,3.),x),x),x)+V*(pt(1)-pt(x));
    else{I M[3];momI(n,j,x,M);F+=c0*M[0]+c1*M[1]+f.c2*M[2]+V*nn(FULL[n][j][0]-M[0]);}}
  return F-mk(0,err.x);}
// Kink: excess of E min(C~,V) over its chord is in [klo,khi]*4t(d-t)/d^2 for chord data, up to 2 err (see note).
static void kinkI(const Cf&f,const Cf&g,int n,I V0,I V1,const D*r0,const D*r1,U err,D&klo,U&khi){klo=0;khi=U(0);const U dc2(.25*sab(g.c2-f.c2));
  for(int j=0;j<=n;j++){if(r0[j]==r1[j])continue;const D a=min(r0[j],r1[j]),b=max(r0[j],r1[j]);
    const D sh=max(hi(f.c1[j]+mulp(f.c2,2*b)),hi(g.c1[j]+mulp(g.c2,2*b)));D sl=min(lo(f.c1[j]+mulp(f.c2,2*a)),lo(g.c1[j]+mulp(g.c2,2*a)));U ex;if(!(sh>0))die("slope");
    if(b>=1){ex+=udiv(U(max(sab(V0-f.at(j,1)),sab(V1-g.at(j,1))))+err,sh);sl=0;}
    if(a<=0){ex+=udiv(U(max(sab(V0-f.at(j,0)),sab(V1-g.at(j,0))))+err,sh);sl=0;}
    const D ba=dn_sub(b,a);const U bu(b-a),l=bu+ex;
    const U dl=U(max(sab((V1-g.at(j,a))-(V0-f.at(j,a))),sab((V1-g.at(j,b))-(V0-f.at(j,b)))))+dc2+U(2)*err;
    khi+=pmfmax(n,j,a,b)*umin(U(sh)*l*l*U(.125),bu*dl*U(.25));if(sl>0)klo=dn_add(klo,dn_mul(dn_mul(pmfmin(n,j,a,b),sl),dn_mul(ba,ba)*.125));}}
static void kinkD(const Cf&f,const Cf&g,int n,D V0,D V1,const D*r0,const D*r1,D&klo,D&khi){klo=khi=0;
  for(int j=0;j<=n;j++){if(r0[j]==r1[j])continue;D a=min(r0[j],r1[j]),b=max(r0[j],r1[j]),shi=max(f.a1[j]+2*f.a2*b,g.a1[j]+2*g.a2*b),slo=min(f.a1[j]+2*f.a2*a,g.a1[j]+2*g.a2*a),ex=0;
    if(b>=1){ex+=max(fabs(V0-f.ap(j,1)),fabs(V1-g.ap(j,1)))/shi;slo=0;}if(a<=0){ex+=max(fabs(V0-f.ap(j,0)),fabs(V1-g.ap(j,0)))/shi;slo=0;}
    D wh=1,wl=1;if(n){auto pm=[&](D x){D t=Cd[n][j];for(int q=0;q<j;q++)t*=x;for(int q=j;q<n;q++)t*=1-x;return t;};D mo=(D)j/n;wl=min(pm(a),pm(b));wh=mo>a&&mo<b?pm(mo):max(pm(a),pm(b));}
    D l=b-a+ex,dl=max(fabs((V1-g.ap(j,a))-(V0-f.ap(j,a))),fabs((V1-g.ap(j,b))-(V0-f.ap(j,b))))+.25*fabs(g.a2-f.a2);khi+=wh*min(shi*l*l/8,(b-a)*dl/4);klo+=wl*slo*(b-a)*(b-a)/8;}}
static inline U scarf(D e,U R){ // >= (sqrt(e^2+R^2)-e)/2, e>=0 (decreasing in e, increasing in R)
  const U a=U(.5)*R;const D den=dn_add(dn_sqrt(dn_add(dn_mul(e,e),dn_mul(R.x,R.x))),e);if(!(den>0))return a;return umin(a,udiv(a*R,den));}
// x' <= -(W-sig)x+al+a1 t, al=G0+b, a1=(G1-G0)/d, x(0)<=x0: slope of a linear bound on [0,d]; returns a bound of x(d). All arguments are taken as exact.
static D solve(D x0,D sig,D G0,D G1,D b,D d,D&slope){if(!(x0>=0&&sig>=0&&G0>=0&&G1>=0&&b>=0))die("solve: NaN or sign");const I w=nn(pt(W)-pt(min(sig,W))),al=pt(G0)+pt(b),da=pt(G1)-pt(G0),wx=mulp(w,x0),wd=mulp(w,d),f=al-wx;
  slope=max(hi(f),hi(div(al+da-wx,pt(1)+wd)));const I y2=da-wd*f,c1=pt(1)-div(wd,3.),chi=nn(hull(c1,c1+div(pp(wd,wd),12.)));   // y2 = d*(a1-w f)
  return max(0.,hi(pt(x0)+mulp(f,d)+mulp(y2*chi,.5*d)));}

// ---------- tables of one substep: scale q0..q1
struct Sub{D q0,q1,d;I T0[2][K1][N1],T1[2][K1][N1],T2[2][K1],FM[2][K1][N1][N1],CN[2][K1][N1][NV+1],DN[2][K1][N1][NV+1],H0[2][K1][N1][3],H1[2][K1][N1][3],H2[2][K1];D FMa[2][K1][N1][N1];U dcy[K1];};
static Sub SB;
static void subtable(D q0,D q1){Sub&B=SB;B.q0=q0;B.q1=q1;{I x=pt(q1)-pt(q0);if(lo(x)!=hi(x))die("substep length not exact");B.d=hi(x);}
  for(int i=0;i<=K;i++){I yt=mulp(g_[i],B.d);B.dcy[i]=up(mulp(sqr(yt),.25));
    for(int e=0;e<2;e++){const I q=pt(e?q1:q0),z0=pp(q,a_[i]),z1=pp(q,h_[i]);B.T2[e][i]=pp(z1,z1);B.H2[e][i]=div(B.T2[e][i],9.);
      for(int c=0;c<=N;c++){B.T0[e][i][c]=cost(c,z0);B.T1[e][i][c]=(mulp(pt(s)*pt(c)+z0,2)+pt(1+be))*z1;
        for(int z=0;z<=NV;z++){const I y=z0+mulp(z1,z/8.);B.CN[e][i][c][z]=cost(c,y);B.DN[e][i][c][z]=pt(s)*(mulp(pt(s)*pt(c),2)+mulp(y,2)+pt(1+be));}   // C_s(c+1,y)-C_s(c,y)
        for(int pr=0;pr<3;pr++){const I u0=div(pt(pr),3.);B.H0[e][i][c][pr]=B.T0[e][i][c]+u0*(B.T1[e][i][c]+u0*B.T2[e][i]);B.H1[e][i][c][pr]=div(B.T1[e][i][c]+mulp(u0*B.T2[e][i],2),3.);}}
      for(int p=0;p<=N;p++)for(int n=0;n+p<=N;n++){I t=pt(0);for(int j=0;j<=n;j++)t+=B.T0[e][i][p+j]*FULL[n][j][0]+B.T1[e][i][p+j]*FULL[n][j][1]+B.T2[e][i]*FULL[n][j][2];B.FM[e][i][p][n]=t;B.FMa[e][i][p][n]=hi(t);}}}}

struct Cell{int p,n;long up;bool self,built;I kv[2];U kve,kpos;Cf f[2];};
static void build(Cell&c,int i){if(c.built)return;c.built=true;for(int e=0;e<2;e++){Cf&f=c.f[e];f.c2=SB.T2[e][i];f.a2=hi(f.c2);for(int j=0;j<=c.n;j++){f.c0[j]=SB.T0[e][i][c.p+j]+mulp(c.kv[e],.5);f.c1[j]=SB.T1[e][i][c.p+j]-c.kv[e];f.a0[j]=hi(f.c0[j]);f.a1[j]=hi(f.c1[j]);}}}

// ---------- one list, one substep (Lemma tables)
static void onestep(long at,int m,const int*k){
  const Sub&B_=SB;const D d=B_.d;long up_[K1];ranks(k,m,at,up_);const Q A=X[at];const bool full=m==N;
  const D*k0=KX+at*N;D*k1=KY+at*N,*kE=KE+at*N;Cell c[K1];D rt[2][K1][N1],V0a[K1],V1a[K1],F0a[K1],F1a[K1],kla[K1],kha[K1],cmn[2][K1],cmx[2][K1];
  const D isa=isU.x,jsa=jsU.x;int p=0;
  for(int i=0;i<=K;i++){int n=0;while(p+n<m&&k[p+n]==i)n++;Cell&q=c[i];q.p=i?p:0;q.n=i?n:0;q.up=up_[i];q.self=up_[i]==at;q.built=false;p+=n;   // arrivals of bin 0 are not charged for bin 0; p: place of the arrival in the new list
    q.kv[0]=q.kv[1]=pt(0);q.kve=U(0);q.kpos=U(0);
    if(!q.self&&i){const D x=KX[q.up*N+p],z=KY[q.up*N+p];const U w=isU*U(fabs(KE[q.up*N+p]));if(x<=0&&z<=0){q.kv[0]=is*x;q.kv[1]=is*z;q.kve=w;}else q.kpos=isU*U(max(fabs(x),fabs(z)))+w;}
    for(int e=0;e<2;e++){cmn[e][i]=hi(B_.T0[e][i][q.p])+.5*hi(q.kv[e]);cmx[e][i]=hi(B_.CN[e][i][q.p+q.n][NV])-.5*hi(q.kv[e]);}}
  // ----- centre (free choices Pn,E,bc; approximations)
  auto Fa=[&](int e,int i,D V){Cell&q=c[i];if(cmn[e][i]>=V){for(int j=0;j<=q.n;j++)rt[e][i][j]=0;return V;}if(cmx[e][i]<=V){for(int j=0;j<=q.n;j++)rt[e][i][j]=1;return B_.FMa[e][i][q.p][q.n];}build(q,i);return Fap(q.f[e],q.n,V,rt[e][i]);};
  D F0s=0;for(int i=0;i<=K;i++){V0a[i]=isa*X[c[i].up].h+jsa*A.h;F0a[i]=Fa(0,i,V0a[i]);F0s+=hU[i].x*F0a[i];}
  const D h0=F0s-W*A.h;D Pn=max(0.,A.h+d*h0),E=0,bc=0;
  for(int it=0;it<12;it++){const D last=Pn;D F1=0;const D ob=bc;for(int i=0;i<=K;i++){Cell&q=c[i];const D V=V1a[i]=isa*(q.self?last:Y[q.up].h)+jsa*last;F1a[i]=Fa(1,i,V);F1+=hU[i].x*F1a[i];
      bool same=true;for(int j=0;j<=q.n;j++)same=same&&rt[0][i][j]==rt[1][i][j];if(same)kla[i]=kha[i]=0;else{build(q,i);kinkD(q.f[0],q.f[1],q.n,V0a[i],V,rt[0][i],rt[1][i],kla[i],kha[i]);}}
    E=d/8*(F1-W*last-h0);bc=W*E;for(int i=0;i<=K;i++){const Cell&q=c[i];if(F1a[i]>=V1a[i])bc-=hU[i].x*(isa*(q.self?E:Pt[q.up].E)+jsa*E);else bc+=.5*hU[i].x*(kla[i]+kha[i]);}
    Pn=max(0.,(A.h+.5*d*(h0+F1)+2./3*d*bc)/(1+.5*d*W));if(it>1&&fabs(Pn-last)<=1e-11*Pn&&fabs(bc-ob)<=1e-6*fabs(bc)+1e-12)break;}
  // ----- enclosures from here on
  const U e2=U(.0642)*U(d)*U(fabs(bc)),WU(W);      // .0642 rounded up or down by the compiler: true constant .06415
  U dev=WU*e2;                                       // terms of a(t) and -a(t) beside chords
  // pointwise lower table: L' = al+bt t-w L, with own values bounded below by Lse in the crossing cells; needs Lse <= L <= Lmx
  D Lnew=0,Lse=0;{D l0[K1],l1[K1];for(int i=0;i<=K;i++){const Cell&q=c[i];l0[i]=q.self?0:dn_mul(isL,X[q.up].L);l1[i]=q.self?0:dn_mul(isL,Y[q.up].L);if(l1[i]<l0[i])l0[i]=l1[i];}
    for(int tr=0;tr<5;tr++){static const D dn[3]={.98,.9,.7},ux[5]={1.02,1.15,1.6,4,INFINITY};Lse=tr<3?dn_mul(dn[tr],A.L):dn_mul(A.L,max(0.,dn_sub(1,W*d)));const D Lmx=ux[tr]*(A.L+1e-9);D L0=0,L1=0,Lg=0;U ec;
      for(int i=0;i<=K;i++){const Cell&q=c[i];const D ls=q.self?1:jsL;const I&cm=B_.T0[0][i][q.p];
        if(tr<4&&lo(cm)>=max(l0[i],l1[i])+ls*Lmx){L0=dn_add(L0,dn_mul(hL[i],l0[i]));L1=dn_add(L1,dn_mul(hL[i],l1[i]));Lg=dn_add(Lg,dn_mul(hL[i],ls));continue;}
        const D ow=dn_mul(ls,Lse),v[2]={dn_add(l0[i],ow),dn_add(l1[i],ow)};D fl[2];ec+=hU[i]*B_.dcy[i];
        for(int e=0;e<2;e++){if(hi(B_.CN[e][i][q.p][NV])<=v[e])fl[e]=lo(B_.FM[e][i][q.p][0]);else if(lo(B_.T0[e][i][q.p])>=v[e])fl[e]=v[e];
          else{Cf f;f.c0[0]=B_.T0[e][i][q.p];f.c1[0]=B_.T1[e][i][q.p];f.c2=B_.T2[e][i];const D x=root_ap(hi(f.c0[0]),hi(f.c1[0]),hi(f.c2),v[e]);U er;fl[e]=lo(Fcert(f,0,pt(v[e]),&x,er));}}
        L0=dn_add(L0,dn_mul(hL[i],max(0.,fl[0])));L1=dn_add(L1,dn_mul(hL[i],max(0.,fl[1])));}
      const D w=max(0.,W-Lg),al=dn_sub(L0,sgn(7)*ec.x),ae=dn_sub(L1,sgn(7)*ec.x);const I f=pt(al)-pt(w)*pt(A.L),wd=pt(w)*pt(d);I y2=(pt(ae)-pt(al))-wd*f;y2=mk(min(lo(y2),0.),min(hi(y2),0.)); // d*(bt-w f), bt lowered to make it <=0: L concave
      const I c1=pt(1)-div(wd,3.),chi=nn(hull(c1,c1+div(pp(wd,wd),12.)));const D z=lo(pt(A.L)+mulp(f,d)+mulp(y2*chi,.5*d));
      if(tr==4||(min(z,A.L)>=Lse&&A.L+pos(hi(f)).x*d<=Lmx)){Lnew=max(0.,z);break;}}}
  // ----- cells: data at both ends; cls 0: accept, 1: crossing, 2: wait (for all places, lumps and times)
  I V[2][K1],F[2][K1],sgI[2][K1];U Ep[K1],Em[K1],dC[K1],er[K1],sge[K1],R0_[K1];D Vx[K1],Vn[K1],lt[K1],sga[2][K1];int cls[K1];D ks[MN]={0};U ss;
  I bp=pt(bc)-pt(W)*pt(E),bn=-bp,a0=pt(0),a1=pt(0);I bpg=bp;   // factors of 4t(d-t)/d^2 in a and -a;  bpg: bp without the credit of the kinks
  for(int i=0;i<=K;i++){Cell&q=c[i];const Q&B=X[q.up];const I&h=h_[i];
    V[0][i]=is*B.h+js*A.h;V[1][i]=is*(q.self?Pn:Y[q.up].h)+js*Pn;const I Ei=is*(q.self?E:Pt[q.up].E)+js*E;const U Eq=isU*(q.self?e2:U(Pt[q.up].e2))+jsU*e2;
    Ep[i]=up(Ei)+Eq;Em[i]=up(-Ei)+Eq;dev+=hU[i]*Eq;dC[i]=B_.dcy[i]+U(.5)*q.kve;Vx[i]=max(hi(V[0][i]),hi(V[1][i]))+Em[i].x;Vn[i]=dn_sub(min(lo(V[0][i]),lo(V[1][i])),Ep[i].x);
    lt[i]=dn_add(dn_mul(isL,q.self?Lse:min(B.L,Y[q.up].L)),dn_mul(jsL,Lse));lt[i]=dn_sub(dn_add(lt[i],.5*min(lo(q.kv[0]),lo(q.kv[1]))),.5*q.kve.x);
    D cm=INFINITY,cM=0;for(int e=0;e<2;e++){cm=min(cm,lo(B_.T0[e][i][q.p]+mulp(q.kv[e],.5)));cM=max(cM,hi(B_.CN[e][i][q.p+q.n][NV]-mulp(q.kv[e],.5)));}
    cls[i]=dn_sub(cm,dC[i].x)>=Vx[i]?2:cM+.5*q.kve.x<=Vn[i]?0:1;er[i]=U(0);sge[i]=U(0);sgI[0][i]=sgI[1][i]=pt(cls[i]==2);
    const I hE=h*Ei;
    if(cls[i]==2){F[0][i]=V[0][i];F[1][i]=V[1][i];bp+=hE;bpg+=hE;bn=bn-hE;}
    else if(cls[i]==0){for(int e=0;e<2;e++)F[e][i]=B_.FM[e][i][q.p][q.n];const I t=pt((hU[i]*dC[i]).x);bp+=t;bpg+=t;bn+=pt((U(.5)*hU[i]*q.kve).x);}
    else{build(q,i);U er0,er1;for(int e=0;e<2;e++)Fap(q.f[e],q.n,hi(V[e][i]),rt[e][i]);F[0][i]=Fcert(q.f[0],q.n,V[0][i],rt[0][i],er0);F[1][i]=Fcert(q.f[1],q.n,V[1][i],rt[1][i],er1);er[i]=umax(er0,er1);
      D kl;U kh;kinkI(q.f[0],q.f[1],q.n,V[0][i],V[1][i],rt[0][i],rt[1][i],er[i],kl,kh);const I t=pt((hU[i]*umax(up(Ei),dC[i])).x);bp+=t;bpg+=t;bp=bp-pt(dn_mul(hL[i],kl));
      bn+=pt((hU[i]*(kh+umax(up(-Ei),U(.5)*q.kve))).x);dev+=U(2)*hU[i]*er[i];
      if(q.n==0){const D x0=rt[0][i][0],x1=rt[1][i][0],l=min(x0,x1),b=max(x0,x1);sgI[0][i]=pt(1)-pt(x0);sgI[1][i]=pt(1)-pt(x1);const D mn=min(lo(q.f[0].c1[0]),lo(q.f[1].c1[0]));if(!(mn>0))die("slope");
        U t1(b-l);if(l>0&&b<1){const D sl=min(lo(q.f[0].c1[0]+mulp(q.f[0].c2,2*l)),lo(q.f[1].c1[0]+mulp(q.f[1].c2,2*l))),sh=max(hi(q.f[0].c1[0]+mulp(q.f[0].c2,2*b)),hi(q.f[1].c1[0]+mulp(q.f[1].c2,2*b)));
          if(sl>0)t1=umin(t1,udiv(U(.25)*t1*pos(sh-sl),sl));}
        sge[i]=umin(U(1),t1+udiv(Ep[i]+Em[i]+dC[i]+er[i],mn));}}
    sga[0][i]=hi(sgI[0][i]);sga[1][i]=hi(sgI[1][i]);a0+=h*F[0][i];a1+=h*F[1][i];
    // own positions (Lemma norm (c)): A* = as, kappa_* = ks, both free
    if(q.n&&cls[i]!=2){const int n=q.n;D as[NV],ca=0;U dv[NV];
      auto Ct=[&](int e,int j,int z){return B_.CN[e][i][j][z]-q.kv[e]*(z/8.-.5);};   // C~
      for(int z=0;z<NV;z++){D uu[N1],ll[N1],md=0,sp=0;
        for(int j=0;j<n;j++){const int cj=q.p+j;const D L1=max(hi(B_.DN[0][i][cj][z+1]),hi(B_.DN[1][i][cj][z+1])),L0=min(lo(B_.DN[0][i][cj][z]),lo(B_.DN[1][i][cj][z]));
          const D cl=dn_sub(min(lo(Ct(0,cj,z)),lo(Ct(1,cj,z))),dC[i].x),ch=max(hi(Ct(0,cj,z+1)),hi(Ct(1,cj,z+1)))+.5*q.kve.x;
          uu[j]=min(L1,pos(Vx[i]-cl).x);ll[j]=max(0.,min(dn_sub(L0,dC[i].x),max(0.,dn_sub(Vn[i],ch))));const D w=PMID[n-1][j][z];md+=w*.5*(uu[j]+ll[j]);sp+=w;}
        md/=sp;as[z]=md;ca+=hi(CC[z])*md;U t;for(int j=0;j<n;j++){const U x=umax(pos(uu[j]-md),pos(md-ll[j]));t+=PMAX[n-1][j][z]*x*x;}dv[z]=usqrt(t);}
      const D kst=-12*hU[i].x*ca;I xx=pt(0),cA=pt(0);U yy;for(int z=0;z<NV;z++){cA+=mulp(CC[z],as[z]);I t=pt(0);U u;for(int y=0;y<z;y++){t+=mulp(BB[z][y],as[y]);u+=up(BB[z][y])*dv[y];}
        xx+=mulp(mulp(t,2)+mulp(BB[z][z],as[z]),as[z]);yy+=dv[z]*(U(2)*u+up(BB[z][z])*dv[z]);}
      const I vr=pp(h,h)*xx+(h*cA)*(2*kst)+div(pt(kst)*pt(kst),12.);const U rr=usqrt(up(vr))+hU[i]*usqrt(yy);ss+=U(n)*rr*rr;for(int a=0;a<m;a++)if(k[a]==i)ks[a]=kst;}}
  // defect of the centre at both ends: a = h'-sum h F+W h
  {const I av=div(pt(Pn)-pt(A.h),d)-div(mulp(pt(bc),2),3.),de=div(mulp(pt(E),4),d);a0=av-de-a0+pt(W)*pt(A.h);a1=av+de-a1+pt(W)*pt(Pn);}
  const U aup=umax(up(a0),up(a1))+dev,aun=umax(up(-a0),up(-a1))+dev;
  const U abar=aup+up(bp),aund=aun+up(bn),abg=aup;     // abg: for the mean; the factor bpg is added below
  // ----- linear part kappa: transported with the share sg of the cell where the player waits
  U kerr;int nt=0;while(nt<m&&k[m-1-nt]==k[m-1])nt++;I sig0=pt(0),sig1=pt(0);U PN0[K1],PN1[K1],PM_[K1],xd_[K1],xe_[K1];
  {I q0a[MN],q1a[MN],eb[MN],muT=is;const int top=m?k[m-1]:0;for(int a=0;a<m;a++){q0a[a]=q1a[a]=pt(ks[a]);eb[a]=pt(0);}
   if(full)muT=nt<2?pt(0):div(mulp(is,(D)(nt-1)),(D)nt);
   for(int i=0;i<=K;i++){const Cell&q=c[i];const D*x0=KX+q.up*N,*x1=KY+q.up*N,*xe=KE+q.up*N;const I sf=q.self?pt(1):js;
     const bool act=cls[i]==2||(cls[i]==1&&q.n==0);const I w0=pp(h_[i],nn(sgI[0][i])),w1=pp(h_[i],nn(sgI[1][i])),wm=mulp(w0+w1,.5);if(act){sig0+=pp(w0,nn(sf));sig1+=pp(w1,nn(sf));}
     if(!q.self&&act)for(int a=0;a<m;a++){if(!k[a])continue;int p_=k[a]<=i?a:a+1;I mua=is;if(full&&k[a]==top){mua=muT;p_=m-1;if(nt<2)continue;}
       const I w=nn(mua);q0a[a]+=pp(w0,w)*x0[p_];q1a[a]+=pp(w1,w)*x1[p_];eb[a]+=pp(wm,w)*xe[p_];}}
   const D s1a=hi(sig1);const I si=mulp(sig0+sig1,.5),Wi=pt(W);D rf=0,rg=0;
   for(int a=0;a<N;a++){if(a>=m||!k[a]){k1[a]=kE[a]=0;continue;}const I Q0=q0a[a]-(Wi-sig0)*k0[a];k1[a]=(k0[a]+.5*d*(hi(Q0)+hi(q1a[a])))/(1+.5*d*(W-s1a));const I Q1=q1a[a]-(Wi-sig1)*k1[a];kE[a]=d/8*(hi(Q1)-hi(Q0));
     const I av=div(pt(k1[a])-pt(k0[a]),d),de=div(mulp(pt(kE[a]),4),d);const D e0=sab(av-de-Q0),e1=sab(av+de-Q1),em=max(e0,e1);rg+=em*em;   // defect at the ends
     const D df=sab(eb[a]-(Wi-si)*kE[a]);rf+=df*df;}
   kerr+=usqrt(udiv(U(rf),12))+usqrt(udiv(U(rg),12));
   // norms of P without the arrival
   for(int i=0;i<=K;i++){const Cell&q=c[i];const D*x0=KX+q.up*N,*x1=KY+q.up*N,*xe=KE+q.up*N;const I sf=q.self?pt(1):js;const U sfU=q.self?U(1):jsU;D n0=0,n1=0,ne=0,nd=0,mx=0;
     for(int a=0;a<m;a++){if(!k[a])continue;I y0=sf*k0[a],y1=sf*k1[a];D ye=sfU.x*fabs(kE[a]);
       if(!q.self){int p_=k[a]<=i?a:a+1;I w=is;bool z=true;if(full&&k[a]==top){w=muT;p_=m-1;z=nt>=2;}if(z){y0+=w*x0[p_];y1+=w*x1[p_];ye+=hi(w)*fabs(xe[p_]);}}
       const D b0=sab(y0),b1=sab(y1),bd=sab(y1-y0);n0+=b0*b0;n1+=b1*b1;ne+=ye*ye;nd+=bd*bd;mx+=.5*max(b0,b1)+.5*ye;}
     xe_[i]=usqrt(udiv(U(ne),12));xd_[i]=usqrt(udiv(U(nd),12));PN0[i]=usqrt(udiv(U(n0),12))+xe_[i]+q.kpos;PN1[i]=usqrt(udiv(U(n1),12))+xe_[i]+q.kpos;PM_[i]=U(mx)+q.kpos;}}
  // ----- second moment
  U aR0,aR1,bR,sR;
  for(int i=0;i<=K;i++){const Cell&q=c[i];const U h=hU[i],pmx=umax(PN0[i],PN1[i]);const D mx=PM_[i].x;const Q&B=X[q.up];const int cn=q.p+q.n;U t0(1),t1(1),phi;const D ed=.5*q.kve.x,l=lt[i];
    bool split=cls[i]!=1||q.n==0;
    if(split&&mx>0){U f;for(int z=0;z<NV;z++){const D wl=z/8.-.5,wr=(z+1)/8.-.5;D l_=INFINITY,h__=-INFINITY;for(int e=0;e<2;e++){l_=min(l_,lo(V[e][i]-B_.CN[e][i][cn][z+1]+q.kv[e]*wr));h__=max(h__,hi(V[e][i]-B_.CN[e][i][q.p][z]+q.kv[e]*wl));}
        D me=l_>0?l_:h__<0?-h__:0;me=max(0.,dn_sub(me,Ep[i].x+Em[i].x+dC[i].x));f+=pos(1-dn_div(me,mx))*U(.125);}phi=umin(U(1),f);}
    if(cls[i]!=2){I cc[2][NV+1];for(int e=0;e<2;e++)for(int z=0;z<=NV;z++)cc[e][z]=B_.CN[e][i][cn][z]-q.kv[e]*(z/8.-.5);
      const bool low=cls[i]==1&&!(dn_sub(min(lo(V[0][i]),lo(V[1][i])),Ep[i].x)>=l);
      auto theta=[&](D sh,U&r0,U&r1){r0=r1=U(1);if(low)return;const D Va=dn_sub(lo(V[0][i]),Ep[i].x+sh),Vb=dn_sub(lo(V[1][i]),Ep[i].x+sh);D pa=0,pb=0,s0=0,s1=0;
        auto th=[&](D C_,D V_){return C_<=l?0.:V_<=l?2.:(C_-l)/dn_sub(V_,l);};
        // if w>l on the substep, the quotient (n(t)-l)^+/(w(t)-l), n and w affine between the doubles Na,Nb and Va,Vb, is monotone, and convex if w falls and it grows;
        // otherwise 0 if n<=l throughout (then C~<=l<=v and C~<=V: no difference), else 1
        for(int z=0;z<=NV;z++){const D Na=hi(cc[0][z])+ed,Nb=hi(cc[1][z])+ed;D ta=th(Na,Va),tb=th(Nb,Vb);if(!(Va>l&&Vb>l))ta=tb=max(Na,Nb)>l?2.:0.;else if(!(Vb<=Va&&(Nb>=Na||(Nb>l&&Vb>l&&dn_div(dn_sub(Nb,l),Vb-l)>=ta))))ta=tb=max(ta,tb);
          if(z){if(ta>1||tb>1){s0+=.125;s1+=.125;}else{s0+=.0625*(ta*ta+pa*pa);s1+=.0625*(tb*tb+pb*pb);}}pa=ta;pb=tb;}
        r0=umin(U(1),usqrt(U(s0)));r1=umin(U(1),usqrt(U(s1)));if(s0>1||s1>1)r0=r1=U(1);};
      U b0(1),b1(1);theta(0,t0,t1);if(split){theta(mx,b0,b1);const D RR=A.R+isa*B.R;if(cls[i]==0&&(b0.x+b1.x)*RR+2*phi.x*pmx.x>(t0.x+t1.x)*(RR+pmx.x))split=false;else{t0=b0;t1=b1;}}}   // accept cells: the better of the two
    if(split){kerr+=h*(q.kpos+sge[i]*pmx+U(.25)*U(max(sab(sgI[1][i]-sgI[0][i]),0.))*(xd_[i]+U(4)*xe_[i]));bR+=h*phi*pmx;}
    else{aR0+=h*t0*PN0[i];aR1+=h*t1*PN1[i];bR+=U(.25)*h*absdiff(t1.x,t0.x)*absdiff(PN1[i].x,PN0[i].x);}
    const U tm=umax(t0,t1);if(q.self)sR+=h*tm;else{const U R1=pos(B.R+d*Pt[q.up].pR),RB(B.R);aR0+=h*t0*isU*RB;aR1+=h*t1*isU*R1;bR+=U(.25)*h*isU*absdiff(t1.x,t0.x)*absdiff(R1.x,RB.x);sR+=h*jsU*tm;}}
  P pn;pn.E=E;pn.e2=e2.x;Q y;y.h=Pn;y.R=solve(A.R,sR.x,aR0.x,aR1.x,(bR+usqrt(ss)+kerr+U(sgn(4))*umax(abar,aund)).x,d,pn.pR);
  // ----- gap g and excess u of the mean
  U g0,g1,gb,sg,u0,u1,su;
  for(int i=0;i<=K;i++){const Cell&q=c[i];const U h=hU[i];const Q&B=X[q.up];const U RA1=pos(A.R+d*pn.pR),Rz0=isU*U(B.R)+jsU*U(A.R),Rz1=q.self?RA1:isU*pos(B.R+d*Pt[q.up].pR)+jsU*RA1,R0=Rz0+PN0[i],R1=Rz1+PN1[i],Rx=umax(R0,R1);
    const U dc=dC[i];U rg0,rg1;
    if(cls[i]==2){const D ea=max(0.,lo(B_.T0[0][i][q.p]+mulp(q.kv[0],.5)-V[0][i])),eb=max(0.,lo(B_.T0[1][i][q.p]+mulp(q.kv[1],.5)-V[1][i]));U s0=scarf(ea,R0),s1=scarf(eb,R1);const D pm=PM_[i].x,ne=pm+Em[i].x+dc.x;
      if(ea>ne&&eb>ne){U x=scarf(dn_sub(ea,pm),Rz0),z=scarf(dn_sub(eb,pm),Rz1);if(x.x+z.x<s0.x+s1.x){s0=x;s1=z;}}
      g0+=h*s0;g1+=h*s1;gb+=U(.5)*h*(Em[i]+dc);rg0=rg1=U(1);}
    else{U bb0(1e300),bb1,xb;I kb=pt(0);const D CM0=hi(B_.CN[0][i][q.p+q.n][NV]-mulp(q.kv[0],.5))+.5*q.kve.x,CM1=hi(B_.CN[1][i][q.p+q.n][NV]-mulp(q.kv[1],.5))+.5*q.kve.x,CM=max(CM0,CM1),l=lt[i];
      if(cls[i]==0){if(2*CM<=dn_add(Vn[i],l)){if(CM<=l)bb0=bb1=U(0);else{const D v_=dn_sub(Vn[i],l);bb0=bb1=udiv(udiv(pos(CM-l),v_),v_)*Rx*Rx;}}
        const D ea=dn_sub(lo(V[0][i]),Ep[i].x+CM0),eb=dn_sub(lo(V[1][i]),Ep[i].x+CM1);if(ea>0&&eb>0){U x=udiv(R0*R0,4*ea),z=udiv(R1*R1,4*eb);if(x.x+z.x<bb0.x+bb1.x){bb0=x;bb1=z;}}}
      if(cls[i]==1||bb0.x>.02*Rx.x){ // form (c): S constant on thirds of the cell, S >= |e|
        const int n=q.n;const U dvt=Ep[i]+Em[i]+dc;D sm[3][N1],q1[2][3][N1],q2[2][3][N1],qd[3][N1],e0a[2][3][N1],e1a[2][3][N1];
        for(int pr=0;pr<3;pr++)for(int j=0;j<=n;j++){const D*M=THa[n][pr][j];D t=0;for(int e=0;e<2;e++){const D kv=hi(q.kv[e]),x0=hi(V[e][i])-hi(B_.H0[e][i][q.p+j][pr])+kv*(pr/3.-.5),x1=-hi(B_.H1[e][i][q.p+j][pr])+kv/3,x2=-hi(B_.H2[e][i]);
              e0a[e][pr][j]=x0;e1a[e][pr][j]=x1;t=max(t,max(fabs(x0),fabs(x0+x1+x2)));q1[e][pr][j]=x0*M[0]+x1*M[1]+x2*M[2];q2[e][pr][j]=x0*x0*M[0]+2*x0*x1*M[1]+(x1*x1+2*x0*x2)*M[2]+2*x1*x2*M[3]+x2*x2*M[4];}
            sm[pr][j]=(t+dvt.x)*(1+1e-9)+1e-12;
            const D x0=e0a[1][pr][j]-e0a[0][pr][j],x1=e1a[1][pr][j]-e1a[0][pr][j];qd[pr][j]=x0*x0*M[0]+2*x0*x1*M[1]+x1*x1*M[2];}
        const D gl=isa*B.g+jsa*A.g;D best=bb0.x+bb1.x+(rg0.x+rg1.x)*gl;D kpb=-1;
        for(int tr=0;tr<3;tr++){const D kp=Rx.x*(tr==0?.35:tr==1?.7:1.3)+1e-9*(1+Vx[i]);D w0=0,w1=0,r0=0,r1=0,s0=0,s1=0,kk=0,smin=INFINITY;
          for(int pr=0;pr<3;pr++)for(int j=0;j<=n;j++){const D S_=max(kp,sm[pr][j]),m0=THa[n][pr][j][0],i2=.5/S_;smin=min(smin,S_);const D a=q1[0][pr][j],b=q1[1][pr][j],A2=q2[0][pr][j]*i2,B2=q2[1][pr][j]*i2;
            w0+=.5*(A2+a)+.25*S_*m0;w1+=.5*(B2+b)+.25*S_*m0;r0+=.5*m0-a*i2;r1+=.5*m0-b*i2;s0+=.25*m0-a*i2+A2*i2;s1+=.25*m0-b*i2+B2*i2;kk+=qd[pr][j]*i2*.5;}
          // here A2 = E e^2/2S: (e+S)^2/4S = (A2+e)/2+S/4,  rho = 1/2-e/2S
          const D de=dvt.x/(2*smin),v=max(0.,hi(F[0][i])-hi(V[0][i])+w0)+sqrt(max(0.,s0-r0*r0))*R0.x+R0.x*R0.x/(4*smin)+max(0.,hi(F[1][i])-hi(V[1][i])+w1)+sqrt(max(0.,s1-r1*r1))*R1.x+R1.x*R1.x/(4*smin)+(r0+r1+2*de)*gl+2*(de*Rx.x+(2./3)*((cls[i]==0?max(0.,Ep[i].x-dc.x):0.)-kk/4));
          if(v<best){best=v;kpb=kp;}}
        if(cls[i]==1&&kpb<0)kpb=Rx.x+1e-9*(1+Vx[i]);
        if(kpb>=0){I w0=pt(0),w1=pt(0),r0=pt(0),r1=pt(0),s0=pt(0),s1=pt(0),kk=pt(0);D smin=INFINITY;
          for(int pr=0;pr<3;pr++)for(int j=0;j<=n;j++){I x[2][3];U t;const I*M=TH[n][pr][j];const I u0=div(pt(pr),3.)-pt(.5);
              for(int e=0;e<2;e++){x[e][0]=V[e][i]-B_.H0[e][i][q.p+j][pr]+q.kv[e]*u0;x[e][1]=div(q.kv[e],3.)-B_.H1[e][i][q.p+j][pr];x[e][2]=-B_.H2[e][i];t=umax(t,U(max(sab(x[e][0]),sab(x[e][0]+x[e][1]+x[e][2]))));}  // e is monotone on the part
              const D S_=max(kpb,max(sm[pr][j],(t+dvt).x)),S2=2*S_;smin=min(smin,S_);
              auto m1=[&](const I*a){return a[0]*M[0]+a[1]*M[1]+a[2]*M[2];};
              auto m2=[&](const I*a){return sqr(a[0])*M[0]+mulp(a[0]*a[1],2)*M[1]+(sqr(a[1])+mulp(a[0]*a[2],2))*M[2]+mulp(a[1]*a[2],2)*M[3]+sqr(a[2])*M[4];};
              const I a=m1(x[0]),b=m1(x[1]),A2=div(nn(m2(x[0])),S2),B2=div(nn(m2(x[1])),S2),mS=mulp(M[0],.25*S_),am=div(a,S2),bm=div(b,S2),hm=mulp(M[0],.5),qm=mulp(M[0],.25),dx[3]={x[1][0]-x[0][0],x[1][1]-x[0][1],x[1][2]-x[0][2]};
              w0+=mulp(A2+a,.5)+mS;w1+=mulp(B2+b,.5)+mS;r0+=hm-am;r1+=hm-bm;s0+=qm-am+div(A2,S2);s1+=qm-bm+div(B2,S2);kk+=mulp(div(nn(m2(dx)),S2),.5);}
          // loss = F-(V-E(e+S)^2/4S) + sd(rho) R + R^2/4S
          r0=nn(r0);r1=nn(r1);const U sd0=usqrt(up(s0-pp(r0,r0))),sd1=usqrt(up(s1-pp(r1,r1))),de=udiv(dvt,2*smin);
          U l0=up(F[0][i]-V[0][i]+w0)+udiv(R0*R0,4*smin),l1=up(F[1][i]-V[1][i]+w1)+udiv(R1*R1,4*smin);l0+=U(sgn(3))*sd0*R0;l1+=U(sgn(3))*sd1*R1;
          const U bump=U(.25)*absdiff(sd0.x,sd1.x)*absdiff(R1.x,R0.x);bb0=l0+bump;bb1=l1+bump;xb=de*Rx;rg0=up(r0)+de;rg1=up(r1)+de;if(rg0.x>1&&rg1.x>1)rg0=rg1=U(1);   // one end alone must not be cut to 1: the chord would be too low
          kb=pt(cls[i]==0?pos(max(Ep[i].x,dc.x)-dc.x).x:0.)-nn(kk)*(.25*sgn(8));}}
      g0+=h*bb0;g1+=h*bb1;gb+=h*xb;bpg+=h_[i]*kb;}
    const U rx=umin(U(1),umax(rg0,rg1));if(q.self)sg+=h*rx;else{const U gg=pos(B.g+d*Pt[q.up].pg),gB(B.g);g0+=h*rg0*isU*gB;g1+=h*rg1*isU*gg;gb+=U(.25)*h*isU*absdiff(rg1.x,rg0.x)*absdiff(gg.x,gB.x);sg+=h*jsU*rx;}
    // mean from above: E min(C~,v) <= F + P(C~>V) u + sd(1{C~>V}) R
    U ru(1),bu;if(cls[i]==0)ru=U(0);else if(cls[i]==1){const int n=q.n;D pl=0,ph=0;const D ed=.5*q.kve.x;D Vl[2],Vh[2];for(int e=0;e<2;e++){Vl[e]=dn_sub(lo(V[e][i]),Ep[i].x+ed);Vh[e]=hi(V[e][i])+Em[i].x+dc.x;}
        for(int j=0;j<=n;j++){D x=1,z=0;for(int e=0;e<2;e++){const Cf&f=q.f[e];x=min(x,root_ap(f.a0[j],f.a1[j],f.a2,Vl[e]));z=max(z,root_ap(f.a0[j],f.a1[j],f.a2,Vh[e]));}
          if(x<1)x=max(0.,x*(1-1e-13)-1e-14);if(z>0)z=min(1.,z*(1+1e-13)+1e-14);      // C~<=V on [0,x) and C~>=V on (z,1] for all times: tested
          for(int e=0;e<2;e++){if(x>0&&!(hi(q.f[e].at(j,x))<=Vl[e]))x=0;if(z<1&&!(lo(q.f[e].at(j,z))>=Vh[e]))z=1;}
          if(n==0){pl=x;ph=z;}else{I M[3];momI(n,j,x,M);pl=dn_add(pl,max(0.,lo(M[0])));momI(n,j,z,M);ph+=hi(M[0]);}}
        ru=umin(U(1),U(1-pl));const D x=pl<=.5&&ph>=.5?.5:ph<.5?ph:1-pl;bu=usqrt(up(pt(min(x,.5))*(pt(1)-pt(min(x,.5)))))*Rx;}
    if(q.self){su+=h*ru;u0+=h*bu;u1+=h*bu;}else{const U uu=pos(B.u+d*Pt[q.up].pu);u0+=h*(ru*isU*U(B.u)+bu);u1+=h*(ru*isU*uu+bu);su+=h*jsU*ru;}}
  y.g=solve(A.g,sg.x,g0.x,g1.x,(gb+U(sgn(5))*(abg+up(bpg))).x,d,pn.pg);y.u=solve(A.u,su.x,u0.x,u1.x,aund.x,d,pn.pu);
  y.L=Lnew;clip(y,m,hi(cost(m,pt(B_.q1)*pt(W))),k1);Pt[at]=pn;Y[at]=y;}

// ---------- program
static void setweight(D sn){s=sn;is=div(pt(1),s);js=nn(pt(1)-is);isU=up(is);jsU=up(js);isL=lo(is);jsL=lo(js);}
static vector<D> sv; // s_0<=...<=s_J
#ifndef SRC
#define SRC "unknown"      // sha256 of this file, set by build13.sh
#endif
static unsigned long sum64(const void*p,size_t n,unsigned long h){const unsigned long*q=(const unsigned long*)p;for(size_t i=0;i<n/8;i++){h=(h^q[i])*0x100000001b3UL;h^=h>>29;}return h;}
static unsigned long tsum(){return sum64(KX,S*N*8,sum64(X,S*sizeof(Q),0xcbf29ce484222325UL));}
static void checkpoint(const char*fn,const std::string&id,int j){std::string t=std::string(fn)+".tmp";FILE*f=fopen(t.c_str(),"wb");if(!f)die("checkpoint: open");char hd[256]={0};if(snprintf(hd,256,"%s step %d sum %lx",id.c_str(),j,tsum())>=256)die("checkpoint: header");
  if(fwrite(hd,1,256,f)!=256||(long)fwrite(X,sizeof(Q),S,f)!=S||(long)fwrite(KX,sizeof(D),S*N,f)!=S*N||fwrite(hd,1,256,f)!=256||fflush(f)||fsync(fileno(f))||fclose(f))die("checkpoint: write");if(rename(t.c_str(),fn))die("checkpoint: rename");}
static int resume(const char*fn,const std::string&id){FILE*f=fopen(fn,"rb");if(!f)return -1;char a[256],b[256];int j;unsigned long h;if(fread(a,1,256,f)!=256||(long)fread(X,sizeof(Q),S,f)!=S||(long)fread(KX,sizeof(D),S*N,f)!=S*N||fread(b,1,256,f)!=256||memcmp(a,b,256))die("checkpoint: damaged");fclose(f);
  if(strncmp(a,id.c_str(),id.size())||sscanf(a+id.size()," step %d sum %lx",&j,&h)!=2)die("checkpoint: other parameters or program");if(h!=tsum())die("checkpoint: checksum");if(j<0||j>=J)die("checkpoint: step");return j;}
static void init(int ac,char**av){ // parameters, grid, tables
  LOSS=atoi(av[1]);K=atoi(av[2]);N=atoi(av[3]);W=atof(av[4]);const int rn=atoi(av[5]);r=rn/1024.;D0=atof(av[6]);Tend=atof(av[7]);nsub=atoi(av[8]);pw_=atof(av[9]);NT=ac>10?atoi(av[10]):1;
  if(!(LOSS==0||LOSS==1)||N<1||N>MN||K<1||K>MK||rn<512||rn>=1024||!(D0>0)||!(pw_>0)||!(W>0)||nsub<1||NT<1||NT>8)die("parameters");
  be=LOSS?3:2;ga=LOSS?2:1;{I t=pt(W)*pt(r);if(lo(t)!=hi(t))die("r*W not exact");}
  constants();g_[K]=pt(W);for(int k=K-1;k>=0;k--)g_[k]=mulp(g_[k+1],r);for(int k=0;k<=K;k++){a_[k]=k?g_[k-1]:pt(0);h_[k]=k?mulp(g_[k],hi(pt(1)-pt(r))):g_[0];hU[k]=up(h_[k]);hL[k]=lo(h_[k]);}   // 1-r exact
  S=0;for(int m=0;m<=N;m++){sz[m]=C[K+m][m];off[m]=S;S+=sz[m];}blocks();
  auto al=[](long n){void*p=calloc(n,1);if(!p)die("memory");return p;};X=(Q*)al(S*sizeof(Q));Y=(Q*)al(S*sizeof(Q));Pt=(P*)al(S*sizeof(P));KX=(D*)al(S*N*8);KY=(D*)al(S*N*8);KE=(D*)al(S*N*8);
  J=(int)ceil(Tend/-log(r));sv.assign(J+1,1);for(int j=0;j<=J;j++){sv[j]=max(1.,pow((pow(r,-(j+1))-1)/D0,pw_));if(j)sv[j]=max(sv[j],sv[j-1]);}   // any numbers 1<=s_0<=s_1<=...
  for(int i=1;i<NT;i++)pool.emplace_back(worker);}
static void finish(){{std::lock_guard<std::mutex> l(mx_);stop_=true;}cv_.notify_all();for(auto&t:pool)t.join();}
static void start(){ // time T: loss of a prophet, lumps at the upper ends of their bins
  setweight(sv[J]);I ex[K1];for(int i=0;i<=K;i++)ex[i]=expneg(g_[i]);const I GW=pt(W);
  all([&](long at,int m,const int*k){I e=pt(ga);for(int j=0;j<m;j++)e+=(pt(s)*pt(1+be)+pt(s)*pt(s)*pt(2*j))*ex[k[j]];const D c=hi(e),dl=dn_sub(c,lo(e))==0?0:c-lo(e);X[at]={c,dl,dl,dl,max(0.,lo(e))};for(int a=0;a<N;a++)KX[at*N+a]=0;cap(at,m,cost(m,GW));});}
static void sane(){static std::atomic<int> bad;bad=0;all([&](long at,int m,const int*){const Q&x=X[at];bool ok=std::isfinite(x.h)&&x.g>=0&&x.g<1e300&&x.u>=0&&x.u<1e300&&x.R>=0&&x.R<1e300&&x.L>=0&&x.L<1e300;for(int a=0;a<N;a++)ok=ok&&std::isfinite(KX[at*N+a])&&(a<m||KX[at*N+a]==0);if(!ok)bad=1;});if(bad)die("table entry not finite or of wrong sign");}
static void step(int j){ // from the start of step j+1 (or time T) to the start of step j
  const D s1=s;setweight(sv[j]);if(s1<s||!(s>=1))die("weights");if(s1>s)thin(s1);
  const I De=ipow(div(pt(1),r),j+1)-pt(1);batch(nn(De));const I GW=pt(W)*pt(r);I cs[N1];for(int m=0;m<=N;m++)cs[m]=cost(m,GW);
  all([&](long at,int m,const int*){cap(at,m,cs[m]);clip(X[at],m,hi(cs[m]),KX+at*N);});
  D q0=r;for(int l=1;l<=nsub;l++){const D q1=l==nsub?1.:r+(1-r)*l/nsub;if(!(q1>q0&&q1<=1))die("substeps");subtable(q0,q1);all(onestep);std::swap(X,Y);std::swap(KX,KY);q0=q1;}
  sane();rcheck();}
#ifndef LIB
int main(int ac,char**av){rset();if(ac<10){puts("usage: low13 LOSS K N W rnum D0 T nsub p [threads [checkpoint]]");return 1;}
  init(ac,av);const char*fn=ac>11?av[11]:nullptr;std::string id="low13 " SRC;for(int i=1;i<10;i++)id+=std::string(" ")+av[i];int j0=J;
  const int c=fn?resume(fn,id):-1;if(c>=0){j0=c;setweight(sv[j0]);fprintf(stderr,"resumed after step %d\n",c);}else start();
  for(int j=j0-1;j>=0;j--){step(j);if(fn)checkpoint(fn,id,j);
    if(getenv("DUMP")){int k[MN+2];for(int m=N;m>=0;m--){memset(k,0,sizeof k);for(long i=0;i<sz[m];i++){if(i)nextl(k,m);const long at=off[m]+i;const Q&x=X[at];fprintf(stderr,"T %d %d",j,m);for(int a=0;a<m;a++)fprintf(stderr," %d",k[a]);fprintf(stderr," | %.17g %.17g %.17g %.17g %.17g |",x.h,x.g,x.u,x.R,x.L);for(int a=0;a<m;a++)fprintf(stderr," %.17g",KX[at*N+a]);fprintf(stderr,"\n");}}}
    if(getenv("DIAG")){fprintf(stderr,"%2d s %.2f low %.6f centre %.6f g %.6f u %.4f R %.4f L %.4f  cpu %.0f\n",j,s,X[0].h-X[0].g,X[0].h,X[0].g,X[0].u,X[0].R,X[0].L,clock()/(D)CLOCKS_PER_SEC);fflush(stderr);}}
  const D b=dn_sub(X[0].h,X[0].g);rcheck();finish();
  // decimal rounded down: floor of b*10^8 (b*1e8 rounded down)
  const long dg=(long)floor(dn_mul(b,1e8));printf("low13 " SRC "\nloss %s K %d N %d W %g r %s/1024 D0 %s p %s steps %d nsub %d lists %ld: centre %.6f  CERTIFIED LOWER BOUND %ld.%08ld  (%.17g = %a; u %.6f R %.6f L %.6f)\n",LOSS?"r(r+1)":"r^2",K,N,W,av[5],av[6],av[9],J,nsub,S,X[0].h,dg/100000000,dg%100000000,b,b,X[0].u,X[0].R,X[0].L);return 0;}
#endif
