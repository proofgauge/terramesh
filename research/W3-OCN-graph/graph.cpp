#include <algorithm>
#include <array>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <limits>
#include <numeric>
#include <queue>
#include <random>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;using I=__int128_t;using U=__uint128_t;using Clock=chrono::steady_clock;
constexpr int N=65,M=N*N,ROOT0=16,ROOT1=48,PROPOSALS=270400,TOTAL=24576;constexpr uint64_t SCALE=1ULL<<40;
const array<pair<int,int>,6> off={{{1,0},{-1,0},{0,1},{0,-1},{1,1},{-1,-1}}};
void req(bool b,const char*m){if(!b)throw runtime_error(m);} string dec(I x){if(x==0)return "0";bool neg=x<0;if(neg)x=-x;string s;while(x){s.push_back(char('0'+x%10));x/=10;}if(neg)s.push_back('-');reverse(s.begin(),s.end());return s;}
int l2(int u,int v){int dx=v%N-u%N,dy=v/N-u/N;req(abs(dx)<=1&&abs(dy)<=1&&((dx==0) != (dy==0) || (dx==dy&&dx!=0)),"non-PL edge");return dx*dx+dy*dy;}
vector<vector<int>>adj(M);vector<int>weight(M,0);vector<pair<int64_t,int64_t>>sq(2*TOTAL+1);
void make(){for(int i=0;i<M;++i){int x=i%N,y=i/N;for(auto [dx,dy]:off)if(x+dx>=0&&x+dx<N&&y+dy>=0&&y+dy<N)adj[i].push_back((y+dy)*N+x+dx);sort(adj[i].begin(),adj[i].end());}for(int y=0;y<N-1;++y)for(int x=0;x<N-1;++x){int a=y*N+x,b=a+1,c=b+N,d=a+N;for(int k:array<int,6>{a,b,c,a,c,d})weight[k]++;}req(accumulate(weight.begin(),weight.end(),0)==TOTAL,"weight total");for(int i=0;i<=2*TOTAL;++i){U v=U(i)<<80;uint64_t lo=0,hi=1ULL<<49;while(hi-lo>1){uint64_t m=lo+(hi-lo)/2;if(U(m)*m<=v)lo=m;else hi=m;}req(U(lo)*lo<=v&&U(lo+1)*(lo+1)>v,"isqrt bounds");sq[i]={int64_t(lo),int64_t(lo+(U(lo)*lo!=v))};}}
pair<I,I> term(int ar,int i,int p){if(p<0)return {0,0};req(ar>0&&ar<=TOTAL,"area bounds");auto [a,b]=sq[ar*l2(i,p)];return {a,b};}
struct Eval{vector<int>a,root;I lo=0,hi=0;};
Eval evaluate(const vector<int>&r){Eval x;x.a=weight;x.root.assign(M,-1);vector<int>ind(M,0),ord;for(int i=0;i<M;++i)if(r[i]>=0){req(binary_search(adj[i].begin(),adj[i].end(),r[i]),"actual graph edge absent");ind[r[i]]++;}else req(i==ROOT0||i==ROOT1,"extra root");req(r[ROOT0]<0&&r[ROOT1]<0,"root moved");queue<int>q;for(int i=0;i<M;++i)if(ind[i]==0)q.push(i);while(!q.empty()){int i=q.front();q.pop();ord.push_back(i);if(r[i]>=0){x.a[r[i]]+=x.a[i];if(--ind[r[i]]==0)q.push(r[i]);}}req(ord.size()==M,"cycle");for(auto it=ord.rbegin();it!=ord.rend();++it){int i=*it;x.root[i]=r[i]<0?i:x.root[r[i]];req(x.root[i]==ROOT0||x.root[i]==ROOT1,"terminal root");}req(x.a[ROOT0]+x.a[ROOT1]==TOTAL,"total area");for(int i=0;i<M;++i){auto [a,b]=term(x.a[i],i,r[i]);x.lo+=a;x.hi+=b;}return x;}
bool rootokay(int a,int b){return a+b==TOTAL&&4*a>=TOTAL&&4*a<=3*TOTAL&&4*b>=TOTAL&&4*b<=3*TOTAL;}
vector<int> initial(mt19937_64&rng){vector<vector<pair<int,double>>>w(M);for(int i=0;i<M;++i)for(int j:adj[i])if(i<j){double u=double(rng()>>11)*0x1.0p-53,c=sqrt(double(l2(i,j)))*(.85+.3*u);w[i].push_back({j,c});w[j].push_back({i,c});}for(auto&v:w)sort(v.begin(),v.end());vector<int>recv(M,-2);vector<double>d(M,numeric_limits<double>::infinity());priority_queue<pair<double,int>,vector<pair<double,int>>,greater<pair<double,int>>>q;for(int i:{ROOT0,ROOT1}){d[i]=0.;recv[i]=-1;q.push({0.,i});}while(!q.empty()){auto [u,i]=q.top();q.pop();if(u!=d[i])continue;for(auto [j,c]:w[i]){if(recv[j]==-1)continue;double n=u+c;if(n<d[j]||(n==d[j]&&i<recv[j])){d[j]=n;recv[j]=i;q.push({n,j});}}}for(int i=0;i<M;++i)req(recv[i]!=-2&&(recv[i]<0||d[recv[i]]<d[i]),"initial path");return recv;}
void save(const string&p,const vector<int>&v){static_assert(sizeof(int)==4);ofstream f(p,ios::binary);req(bool(f),"save open");f.write(reinterpret_cast<const char*>(v.data()),v.size()*4);req(bool(f),"save write");}
vector<int> path(const vector<int>&r,int i){vector<int>p;while(i>=0){p.push_back(i);req(p.size()<=M,"path cycle");i=r[i];}return p;}
struct Optim{vector<int>r,a;I elo,ehi;array<int,6>counts{};int accepted=0;ofstream trace;Optim(vector<int>rr):r(move(rr)),trace("actual/accepted.csv"){auto x=evaluate(r);a=x.a;elo=x.lo;ehi=x.hi;req(rootokay(a[ROOT0],a[ROOT1]),"initial root area constraint");trace<<"proposal,node,old,new,donor_area,delta_lo,delta_hi,margin,energy_lo,energy_hi,root0,root1\n";}
 void check(){auto x=evaluate(r);req(x.a==a&&x.lo==elo&&x.hi==ehi&&rootokay(a[ROOT0],a[ROOT1]),"independent full checkpoint");}
 void moveone(int k,mt19937_64&rng){int i=int(rng()%M);if(r[i]<0){++counts[0];return;}int j=adj[i][rng()%adj[i].size()];int old=r[i];if(j==old){++counts[1];return;}vector<int>pn=path(r,j);if(find(pn.begin(),pn.end(),i)!=pn.end()){++counts[2];return;}vector<int>po=path(r,old);int ro=po.back(),rn=pn.back(),ai=a[i];if(ro!=rn){int z0=a[ROOT0]+(rn==ROOT0?ai:-ai),z1=a[ROOT1]+(rn==ROOT1?ai:-ai);if(!rootokay(z0,z1)){++counts[3];return;}}while(!po.empty()&&!pn.empty()&&po.back()==pn.back()){po.pop_back();pn.pop_back();}
 I dlo=0,dhi=0,cl=0,ch=0;auto change=[&](int v,int ar0,int recv0,int ar1,int recv1){auto [l0,h0]=term(ar0,v,recv0);auto [l1,h1]=term(ar1,v,recv1);dlo+=l1-h0;dhi+=h1-l0;cl+=l1-l0;ch+=h1-h0;};change(i,ai,old,ai,j);for(int v:po)change(v,a[v],r[v],a[v]-ai,r[v]);for(int v:pn)change(v,a[v],r[v],a[v]+ai,r[v]);I margin=(ehi+999999999999LL)/1000000000000LL;if(dhi>=-margin){++counts[4];return;}req(dlo<=dhi&&dhi<0,"strict energy bound");r[i]=j;for(int v:po)a[v]-=ai;for(int v:pn)a[v]+=ai;elo+=cl;ehi+=ch;req(rootokay(a[ROOT0],a[ROOT1]),"accepted root balance");++counts[5];++accepted;trace<<k<<','<<i<<','<<old<<','<<j<<','<<ai<<','<<dec(dlo)<<','<<dec(dhi)<<','<<dec(margin)<<','<<dec(elo)<<','<<dec(ehi)<<','<<a[ROOT0]<<','<<a[ROOT1]<<'\n';}
};
int main(){try{auto start=Clock::now();make();mt19937_64 rng(20261225);auto init=initial(rng);save("actual/initial-receiver.bin",init);Optim o(init);I e0l=o.elo,e0h=o.ehi;cout<<"{\"initial_energy_lo\":\""<<dec(e0l)<<"\",\"initial_energy_hi\":\""<<dec(e0h)<<"\",\"initial_root_areas\":["<<o.a[ROOT0]<<','<<o.a[ROOT1]<<"]}"<<endl;for(int k=1;k<=PROPOSALS;++k){o.moveone(k,rng);if(k%4096==0){o.check();cout<<"{\"proposal\":"<<k<<",\"checkpoint\":true,\"accepted\":"<<o.accepted<<",\"energy_hi\":\""<<dec(o.ehi)<<"\"}"<<endl;req(chrono::duration<double>(Clock::now()-start).count()<45.,"graph internal cap");}}
 o.check();req(accumulate(o.counts.begin(),o.counts.end(),0)==PROPOSALS,"proposal count");save("actual/final-receiver.bin",o.r);save("actual/final-area-units.bin",o.a);cout<<"{\"finished\":true,\"proposals\":"<<PROPOSALS<<",\"accepted\":"<<o.accepted<<",\"rejection_counts\":[";for(int i=0;i<6;++i){if(i)cout<<',';cout<<o.counts[i];}cout<<"],\"final_energy_lo\":\""<<dec(o.elo)<<"\",\"final_energy_hi\":\""<<dec(o.ehi)<<"\",\"root_areas\":["<<o.a[ROOT0]<<','<<o.a[ROOT1]<<"],\"strict_net_reduction\":"<<(o.ehi<e0l?"true":"false")<<",\"generator_wall_s\":"<<setprecision(17)<<chrono::duration<double>(Clock::now()-start).count()<<"}"<<endl;return 0;}catch(const exception&e){cerr<<"HOLD "<<e.what()<<endl;return 1;}}
