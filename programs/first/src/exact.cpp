// Exact integer evaluator used only by check_cert.py.
// Angle cell (k,p): t=tan(theta/2) in [p/2^k,(p+1)/2^k], centre tc=(2p+1)/2^(k+1)=P/Q, Q=2^(k+1).
// dtheta/dt=2/(1+t^2)<=2, so |theta-theta_c| <= 2^-k =: h, and sin h <= h.
// Scaled rotated coordinates of the lattice point (i,j)*s/F: u=i*(Q^2-P^2)+j*2PQ, v=-i*2PQ+j*(Q^2-P^2)  (exact integers);
// true coordinate = u*s/(F*(P^2+Q^2)).  Window side 1+h (or 1 if outer=0) in these units, s=a/b:
//   D = floor((1+h)*F*(P^2+Q^2)*b/a), and integer coordinates u1<=u2 fit iff u2-u1<=D.
#include <vector>
#include <algorithm>
#include <map>
#include <cstdint>
typedef int64_t I; typedef __int128 Z; using std::vector;
extern "C" int cellmax(int N,const I*pt,const I*w,int F,I a,I b,int k,I p,int outer,int T,const int*off,const I*lst,I*res){
  if(k>14||F>512)return 1; I P=2*p+1,Q=(I)1<<(k+1),c=Q*Q-P*P,d=2*P*Q; Z num=(Z)F*(P*P+Q*Q)*b; if(outer)num=num*(((I)1<<k)+1); Z den=(Z)a*(outer?((I)1<<k):1); I D=(I)(num/den);
  vector<I>U(N),V(N);for(int n=0;n<N;n++){U[n]=pt[2*n]*c+pt[2*n+1]*d;V[n]=-pt[2*n]*d+pt[2*n+1]*c;}
  vector<int>o(N);for(int n=0;n<N;n++)o[n]=n;std::sort(o.begin(),o.end(),[&](int x,int y){return V[x]<V[y];});
  for(int t=0;t<T;t++){ // window contains the list; left edge ranges over [umax-D,umin], bottom over [vmax-D,vmin]
    I umin=INT64_MAX/4,umax=-umin,vmin=umin,vmax=-umin;for(int e=off[t];e<off[t+1];e++){I x=lst[2*e]*c+lst[2*e+1]*d,y=-lst[2*e]*d+lst[2*e+1]*c;umin=std::min(umin,x);umax=std::max(umax,x);vmin=std::min(vmin,y);vmax=std::max(vmax,y);}
    if(off[t]<off[t+1]&&(umax-umin>D||vmax-vmin>D)){res[t]=-1;continue;}
    bool con=off[t]<off[t+1]; vector<I>L; for(int n=0;n<N;n++)if(!con||(U[n]>=umax-D&&U[n]<=umin))L.push_back(U[n]); if(con)L.push_back(umin); std::sort(L.begin(),L.end());L.erase(std::unique(L.begin(),L.end()),L.end());
    I best=0; vector<I>y,q;for(I l:L){ // sweep in v over points in the column [l,l+D]
      y.clear();q.clear();for(int n:o)if(U[n]>=l&&U[n]<=l+D){y.push_back(V[n]);q.push_back(w[n]);}
      size_t hi=0,lo=0;I s=0,m=y.size(); // window bottom at each point (or at vmin), two pointers
      for(size_t i=0;i<=(size_t)m;i++){I bot; if(i<(size_t)m)bot=y[i];else{if(!con)break;bot=vmin;}
        if(con&&i<(size_t)m&&(bot<vmax-D||bot>vmin))continue;
        if(i==(size_t)m){I z=0;for(size_t e=0;e<(size_t)m;e++)if(y[e]>=bot&&y[e]<=bot+D)z+=q[e];best=std::max(best,z);break;}
        while(hi<(size_t)m&&y[hi]<=bot+D)s+=q[hi++]; while(lo<(size_t)m&&y[lo]<bot)s-=q[lo++]; best=std::max(best,s);}}
    res[t]=best;}
  return 0;}
