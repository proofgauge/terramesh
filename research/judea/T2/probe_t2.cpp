// Research-only deterministic detachment-limited incision on a frozen synthetic grid.
// Methods informed by Barnes et al.2014, Whipple/Tucker1999, Tarboton1997; no source code copied.
#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <iomanip>
#include <limits>
#include <queue>
#include <stdexcept>
#include <vector>
using std::vector;
struct Item {double h; int i;};
struct Greater { bool operator()(const Item& a, const Item& b) const {return a.h!=b.h ? a.h>b.h : a.i>b.i;} };
constexpr int n=256, N=n*n, steps=10;
constexpr double dx=8000./255., ca=dx*dx, d45=dx*1.4142135623730950488;
constexpr std::array<int,8> dr{-1,-1,-1,0,0,1,1,1};
constexpr std::array<int,8> dc{-1,0,1,-1,1,-1,0,1};
bool border(int p){int y=p/n,x=p%n;return y==0||x==0||y==n-1||x==n-1;}
int nb(int p,int k){int y=p/n+dr[k],x=p%n+dc[k];return y<0||y>=n||x<0||x>=n ? -1:y*n+x;}
double distance(int a,int b){return (a/n!=b/n && a%n!=b%n)?d45:dx;}
double rel(double a,double b){return std::abs(a-b)/std::max({std::abs(a),std::abs(b),1.});}
struct Routing {vector<double> fill,area;vector<int> parent,rank,order,recv; double area_rel=0,fill_max=0,fill_volume=0;int pits=0;};
Routing routing(const vector<double>& h){
 Routing r; r.fill.resize(N);r.area.assign(N,ca);r.parent.assign(N,-1);r.rank.assign(N,-1);r.order.reserve(N);r.recv.assign(N,-1);
 vector<unsigned char> seen(N,0);std::priority_queue<Item,vector<Item>,Greater> heap;
 for(int p=0;p<N;++p)if(border(p)){seen[p]=1;r.fill[p]=h[p];heap.push({h[p],p});}
 while(!heap.empty()){
   auto a=heap.top();heap.pop();int p=a.i;r.rank[p]=(int)r.order.size();r.order.push_back(p);
   for(int k=0;k<8;++k){int q=nb(p,k);if(q<0||seen[q])continue;seen[q]=1;r.fill[q]=std::max(h[q],a.h);r.parent[q]=p;heap.push({r.fill[q],q});}
 }
 if(r.order.size()!=N)throw std::runtime_error("priority flood disconnected");
 for(int p=0;p<N;++p){double fill=r.fill[p]-h[p];r.fill_max=std::max(r.fill_max,fill);r.fill_volume+=fill*ca;if(border(p))continue;
  bool natural_down=false;double best=0.;int chosen=-1;
  for(int k=0;k<8;++k){int q=nb(p,k);if(q<0)continue;if(h[q]<h[p])natural_down=true;
   const double s=(r.fill[p]-r.fill[q])/distance(p,q);
   if(s>0&&(chosen<0||s>best||(s==best&&(r.rank[q]<r.rank[chosen]||(r.rank[q]==r.rank[chosen]&&q<chosen))))){best=s;chosen=q;}
  }
  if(!natural_down)++r.pits;
  if(chosen<0)chosen=r.parent[p];
  if(chosen<0||r.rank[chosen]>=r.rank[p]||r.fill[chosen]>r.fill[p])throw std::runtime_error("routing rank not strict");
  r.recv[p]=chosen;
 }
 for(auto i=r.order.rbegin();i!=r.order.rend();++i){int p=*i;if(r.recv[p]>=0)r.area[r.recv[p]]+=r.area[p];}
 double out=0;for(int p=0;p<N;++p)if(r.recv[p]<0){if(!border(p))throw std::runtime_error("nonboundary outlet");out+=r.area[p];}
 r.area_rel=rel(out,N*ca);if(r.area_rel>1e-10)throw std::runtime_error("area budget");
 return r;
}
int main(){
 try {
  vector<double> h(N);std::cin.read(reinterpret_cast<char*>(h.data()),sizeof(double)*N);if(std::cin.gcount()!=sizeof(double)*N)throw std::runtime_error("incorrect input bytes");
  if(std::any_of(h.begin(),h.end(),[](double x){return !std::isfinite(x);}))throw std::runtime_error("nonfinite input");
  const vector<double> base=h;vector<double> initial_area;double cumulative_removed=0,cumulative_export=0;int branch_total=0;
  std::cerr<<std::setprecision(17)<<"[";
  for(int it=0;it<steps;++it){
   Routing r=routing(h);if(it==0)initial_area=r.area;
   vector<double> sed(N,0),next=h;vector<unsigned char> active(N,0);vector<int> indegree(N,0);std::array<int,8> dir_count{};
   double removed=0,max_e=0,cut_cells=0;int active_count=0;
   for(int p=0;p<N;++p){if(border(p))continue;int q=r.recv[p];double drop=std::max(0.,h[p]-h[q]);double S=drop/distance(p,q);
    double t=std::clamp((r.area[p]-25000.)/75000.,0.,1.);double G=t*t*(3.-2.*t);
    double E=std::min({2.5,.35*drop,20.*std::sqrt(r.area[p]/1.e6)*S*G});
    if(!std::isfinite(E)||E<0)throw std::runtime_error("erosion bad");
    next[p]-=E;double real=h[p]-next[p];sed[p]=E*ca;removed+=real*ca;max_e=std::max(max_e,real);
    if(real>0){cut_cells+=1;active[p]=1;++active_count;for(int k=0;k<8;++k)if(nb(p,k)==q)++dir_count[k];}
   }
   for(int p=0;p<N;++p)if(active[p]&&r.recv[p]>=0&&active[r.recv[p]])++indegree[r.recv[p]];
   int branches=0;for(int p=0;p<N;++p)if(indegree[p]>=2)++branches;branch_total+=branches;
   for(auto i=r.order.rbegin();i!=r.order.rend();++i){int p=*i;if(r.recv[p]>=0)sed[r.recv[p]]+=sed[p];}
   double exported=0;for(int p=0;p<N;++p)if(r.recv[p]<0)exported+=sed[p];
   double err=rel(removed,exported);if(err>1e-6)throw std::runtime_error("sediment budget");
   cumulative_removed+=removed;cumulative_export+=exported;h.swap(next);
   if(it)std::cerr<<",";std::cerr<<"{\"pass\":"<<it+1<<",\"area_relative_error\":"<<r.area_rel<<",\"routing_only_fill_max_m\":"<<r.fill_max<<",\"routing_only_fill_volume_m3\":"<<r.fill_volume<<",\"original_local_sinks\":"<<r.pits<<",\"eroded_cells\":"<<active_count<<",\"eroded_confluences\":"<<branches<<",\"max_incision_m\":"<<max_e<<",\"removed_m3\":"<<removed<<",\"exported_m3\":"<<exported<<",\"budget_relative_error\":"<<err<<",\"eroded_direction_counts\":[";for(int k=0;k<8;++k){if(k)std::cerr<<",";std::cerr<<dir_count[k];}std::cerr<<"]}";
  }
  Routing last=routing(h);
  std::cerr<<"]\n";
  std::cout.write(reinterpret_cast<const char*>(h.data()),sizeof(double)*N);
  std::cout.write(reinterpret_cast<const char*>(initial_area.data()),sizeof(double)*N);
  std::cout.write(reinterpret_cast<const char*>(last.area.data()),sizeof(double)*N);
  return 0;
 }catch(const std::exception& e){std::cerr<<"FAIL: "<<e.what()<<"\n";return 1;}
}
