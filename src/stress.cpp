// Compiled with g++ -std=c++17 -O3 -fopenmp stress.cpp -o stress
#include <array>
#include <algorithm>
#include <cmath>
#include <cstdio>
#include <random>
#include <vector>
#include <cassert>
constexpr int L=128,N=L*24,M=8192,H=4096,Q=9,S=12,P=5;
const double pi=acos(-1.);
struct Case{double loss=0,threshold=0,gain=0,bias=0,noise=0,jitter=0;};
const Case test[S]={{},{.001},{.01},{0,.01},{0,0,.01},{0,0,0,.0005},
{0,0,0,0,.001},{0,0,0,0,.005},{0,0,0,0,.02},{0,0,0,0,0,.05},
{.001,.01,.01,.0005,.005,.05},{.01,.01,.01,.0005,.005,.05}};
int main(){
 std::vector<double> g(N);
 for(int i=0;i<N;i++)assert(scanf("%lf",&g[i])==1);
 puts("amplitude,case,policy,mean,se,paired_minus_iid,paired_se");
 for(double amp:{0.,.25}){
 std::vector<std::array<double,S*P>> res(M);
 #pragma omp parallel for schedule(static)
 for(int t=0;t<M;t++){
  std::mt19937_64 eng(304920+t);
  auto u=[&](){return (eng()>>11)*0x1p-53;};
  const double z=u(),a=(u()-.5)/8,phase=u(),x0=.5+5./(32*L);
  int acc=eng()%H,alpha=eng()%H;
  const int j=std::uniform_int_distribution<int>(0,Q-1)(eng);
  double v[S][P],r[S][P]={},b=0;
  for(auto &row:v)for(int p=0;p<P;p++)row[p]=(p==4?j/double(Q):z);
  for(int i=0;i<N;i++){
    if(i%4==0)b=(u()-.5)/8;
    acc+=alpha;int carry=acc/H;acc%=H;
    double d[P]={0,(u()-.5)/8,b,a,(carry-.5)/Q};
    double noise=sqrt(12.)*(u()-.5),jitter=sqrt(12.)*(u()-.5);
    double angle=2*pi*(phase+(i+1-N/2.)/(4*L)),x=x0+amp*cos(angle);
    double xj=x0+amp*cos(angle+2*pi*.05*jitter/(4*L));
    for(int k=0;k<S;k++){
     auto h=test[k];
     for(int p=0;p<P;p++){
       double y=(1-h.loss)*(v[k][p]-.5)+.5+(h.jitter?xj:x)+(1+h.gain)*d[p]+h.bias+h.noise*noise;
       double bit=y>=1+h.threshold;
       v[k][p]=y-bit;
       if(v[k][p]<h.threshold-1e-10||v[k][p]>=1+h.threshold+1e-10)std::abort();
       r[k][p]+=2*g[i]*(x+d[p]-bit);
     }
    }
  }
  for(int k=0;k<S;k++)for(int p=0;p<P;p++)res[t][k*P+p]=r[k][p]*r[k][p];
 }
 for(int k=0;k<S;k++)for(int p=0;p<P;p++){
  double s=0,s2=0,d=0,d2=0;
  for(auto &a:res){double x=a[k*P+p],y=x-a[k*P+1];s+=x;s2+=x*x;d+=y;d2+=y*y;}
  printf("%.2f,%d,%d,%.10g,%.10g,%.10g,%.10g\n",amp,k,p,s/M,sqrt((s2-s*s/M)/(M*(M-1.))),d/M,sqrt((d2-d*d/M)/(M*(M-1.))));
 }
 }
}
