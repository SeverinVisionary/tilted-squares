// EXACT weight-leaf checker (integers only; shares no code with ../src).
// Input (stdin): F a b (side s0=a/b) | N, then N lines i j w (points (i,j)*s0/F, w>=0) | T, then per type: count m, then m lattice points.
// Proves  sum_t count_t * max{ w(Q) : Q closed unit square containing the points of type t } < total weight, or that a type is impossible.
// theta=2 atan(t), t in [p,p+1]/2^k; [0,pi/2] <-> t in [0,1].  Mid t=(2p+1)/2^(k+1)=P/R.  |theta-mid| <= dt/(1+tlo^2)*... <= d := 2^-k/(1+(p/2^k)^2)
//   (dtheta/dt=2/(1+t^2), half cell 2^-(k+1)).  A unit square turned by <=d lies in the concentric square of side cos d+sin d <= 1+d.
// Rotated coordinates scaled by F(P^2+R^2)/s0 are integers: u=i(R^2-P^2)+2jPR, v=j(R^2-P^2)-2iPR; window side W=floor((1+d)F(P^2+R^2)b/a).
// A window can be slid right/up until its left/bottom side meets a contained point (list points included), losing nothing.
#include <cstdio>
#include <vector>
#include <queue>
#include <algorithm>
typedef long long L; typedef __int128 X; using namespace std;
int F,N,T; L a,b; struct Pt{L i,j,w;}; vector<Pt> pts; struct Ty{L c; vector<Pt> l;}; vector<Ty> ty;
struct Cell{L v;int k;L p;L in;bool operator<(const Cell&o)const{return v<o.v;}};
L best(const Ty&t,int k,L p,bool outer){ L P=2*p+1,R=1LL<<(k+1),c=R*R-P*P,s=2*P*R,n=P*P+R*R,K=1LL<<k; X W;
  if(outer) W=(X)F*n*b*((X)K*K+(X)p*p+K)/((X)a*((X)K*K+(X)p*p)); else W=(X)F*n*b/a; L D=(L)W;   // 1+d=(K^2+p^2+K)/(K^2+p^2)
  L u0=1LL<<60,u1=-u0,v0=u0,v1=-u0; for(auto&q:t.l){L u=q.i*c+q.j*s,v=q.j*c-q.i*s;u0=min(u0,u);u1=max(u1,u);v0=min(v0,v);v1=max(v1,v);}
  bool con=!t.l.empty(); if(con&&(u1-u0>D||v1-v0>D))return -1;
  struct Q{L u,v,w;}; vector<Q> z; for(auto&q:pts)if(q.w){L u=q.i*c+q.j*s,v=q.j*c-q.i*s; if(con&&(u<u1-D||u>u0+D||v<v1-D||v>v0+D))continue; z.push_back({u,v,q.w});}
  vector<L> cu; for(auto&q:z)if(!con||(q.u>=u1-D&&q.u<=u0))cu.push_back(q.u); if(con)cu.push_back(u0); sort(cu.begin(),cu.end()); cu.erase(unique(cu.begin(),cu.end()),cu.end());
  sort(z.begin(),z.end(),[](const Q&x,const Q&y){return x.v<y.v;}); L B=0; vector<pair<L,L>> y;
  for(L l:cu){ y.clear(); for(auto&q:z)if(q.u>=l&&q.u<=l+D)y.push_back({q.v,q.w});
    vector<L> S(y.size()+1,0); for(size_t i=0;i<y.size();i++)S[i+1]=S[i]+y[i].second;
    auto val=[&](L m){size_t e=upper_bound(y.begin(),y.end(),make_pair(m+D,(L)1<<62))-y.begin(),f=lower_bound(y.begin(),y.end(),make_pair(m,(L)-1))-y.begin();return e>f?S[e]-S[f]:0;};
    for(auto&q:y)if(!con||(q.first>=v1-D&&q.first<=v0))B=max(B,val(q.first)); if(con)B=max(B,val(v0)); }
  return B;}
int main(){ if(scanf("%d %lld %lld %d",&F,&a,&b,&N)!=4)return 2; L tot=0; pts.resize(N); for(auto&q:pts){if(scanf("%lld %lld %lld",&q.i,&q.j,&q.w)!=3||q.w<0||q.i<0||q.j<0||q.i>F||q.j>F)return 2;tot+=q.w; if(q.w>=(1LL<<50)||tot>=(1LL<<50))return 2;}
  if(scanf("%d",&T)!=1||F>1000||a<=0||b<=0)return 2; ty.resize(T); for(auto&t:ty){int m; if(scanf("%lld %d",&t.c,&m)!=2)return 2; t.l.resize(m); for(auto&q:t.l)if(scanf("%lld %lld",&q.i,&q.j)!=2)return 2;}
  vector<priority_queue<Cell>> h(T); vector<L> lo(T,-1); long cells=0; int KM=16; const int K0=6;
  for(int t=0;t<T;t++)for(L p=0;p<(1<<K0);p++){L v=best(ty[t],K0,p,true);cells++; if(v<0)continue; L i=best(ty[t],K0,p,false);lo[t]=max(lo[t],i);h[t].push({v,K0,p,i});}
  while(1){ L sum=0; for(int t=0;t<T;t++){ if(h[t].empty()){printf("OK impossible-type cells %ld\n",cells);return 0;} sum+=ty[t].c*h[t].top().v; }
    if(sum<tot){printf("OK margin %.3e cells %ld\n",(double)(tot-sum)/tot,cells);return 0;}
    int bt=-1;L bg=0; for(int t=0;t<T;t++){L g=ty[t].c*(h[t].top().v-max(lo[t],0LL));if(lo[t]<0)g+=1;if(g>bg){bg=g;bt=t;}}
    if(bt<0){printf("FAIL true violation cells %ld\n",cells);return 1;}
    Cell c=h[bt].top(); h[bt].pop(); if(c.k>=KM){printf("FAIL resolution cells %ld\n",cells);return 1;}
    for(int e=0;e<2;e++){L v=best(ty[bt],c.k+1,2*c.p+e,true);cells++; if(v<0)continue; L i=best(ty[bt],c.k+1,2*c.p+e,false);lo[bt]=max(lo[bt],i);h[bt].push({v,c.k+1,2*c.p+e,i});} } }
