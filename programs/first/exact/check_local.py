"""EXACT CHECKER for the search and the core, Propositions 8 and 9 of the paper (shares no code with the search).  Integers only: intervals [a,b]*2^-P, rounded outward.
Claim checked, written here for n=7 (n=8 and n=3 are the same with their own s*): let s*=3/2+sqrt2/2 and s in [s*, s*+h].  If n unit squares cover [0,s]^2 and, for each square m, it contains the
points q*s/F for all lattice points q in its chain list, then s=s* and the squares are Green's.
Unknown z (3n+1 numbers): displacement of centres, angles, side from Green's covering; box bounds are integers in units 2^-40.
FACTS used, each a function F(z)>=0 for every such covering in the current box:
 (a) [m,e,x,y]: square m contains the container point q=(x,y)*s/F, so 1/2-n_e.(q-c_m)>=0, n_e outward; q is in m's chain list or no other square can reach q in the box;
 (b) index c: lines 1,2 (edge of i / edge of j / container side) are nowhere parallel in the box and meet in P, strictly inside the
     container if both are square edges (on a side, the side continues beyond P away from i; two sides: P is a corner, no i or j); near P there are points of the container outside i and j;
     m is not i or j, and no square other than i, j and m can reach P in the box (i and j may hold P);
     so P lies in m (closed) and is on the inner side of line 3, an edge of m with outward normal n(a3):
     sg*[c1 sin(a3-a2)+c2 sin(a1-a3)+c3 sin(a2-a1)]>=0, line t: n(a_t).X=c_t, sg=sign sin(a2-a1).
F(z)=F(z0)+J(xi)(z-z0) with J enclosed on the box; sum of multiplier*F>=0 bounds one coordinate or is impossible.
usage: check_local.py chain.json local.json [processes]"""
import sys,os,json
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from wellformed import ints,chain_ok
from fractions import Fraction as Q
from math import isqrt
P=72; ONE=1<<P; HALF=ONE>>1; SH=P-40
class Bad(Exception): pass
def fdiv(a,b): return a//b
def cdiv(a,b): return -((-a)//b)
def mul(x,y):
    a,b=x; c,d=y
    if a==b and c==d: v=a*c; return v>>P,-((-v)>>P)
    p=(a*c,a*d,b*c,b*d); return min(p)>>P,-((-max(p))>>P)
def add(x,y): return x[0]+y[0],x[1]+y[1]
def sub(x,y): return x[0]-y[1],x[1]-y[0]
def neg(x): return -x[1],-x[0]
def rat(q): q=Q(q); n=q.numerator<<P; return n//q.denominator,cdiv(n,q.denominator)
r=isqrt(2<<(2*P)); SQ2=(r,r+1)
def atan_inv(n):                                              # arctan(1/n), alternating series
    s=0;k=0;t=[0,0]
    while True:
        den=(2*k+1)*n**(2*k+1); lo,hi=ONE//den,cdiv(ONE,den)
        if k%2: lo,hi=-hi,-lo
        t[0]+=lo;t[1]+=hi
        if hi in(0,1) or lo in(0,-1): return t[0]-2,t[1]+2
        k+=1
a5,a239=atan_inv(5),atan_inv(239); PI=(16*a5[0]-4*a239[1],16*a5[1]-4*a239[0]); assert PI[0]<PI[1] and PI[1]-PI[0]<1<<14
HP=(PI[0]>>1,(PI[1]+1)>>1); QP=(PI[0]>>2,(PI[1]+3)>>2)
cache={}
def sinpt(x):
    """enclosure of sin(x*2^-P), |x|<8, by Taylor with alternating tail; 25 terms (last one below 2^-66), no argument reduction"""
    r=cache.get(x)
    if r is not None: return r
    X=(x,x); x2=mul(X,X); t=X; s=X
    for k in range(1,26):
        t=mul(t,x2); d=(2*k)*(2*k+1); t=(t[0]//d,cdiv(t[1],d)) if t[0]>=0 or t[1]<=0 else (min(t[0]//d,0),max(cdiv(t[1],d),0)); t=neg(t); s=add(s,t)
    e=max(abs(t[0]),abs(t[1]))+4                              # |x|<8: terms decrease from k>=4, tail below last term
    if e>1<<30: raise Bad('sin range')
    r=(max(s[0]-e,-ONE),min(s[1]+e,ONE)); 
    if len(cache)<400000: cache[x]=r
    return r
def sin(x):
    if not -8*ONE<x[0]<=x[1]<8*ONE: raise Bad('angle range')
    a,b=sinpt(x[0]),sinpt(x[1]); lo,hi=min(a[0],b[0]),max(a[1],b[1])
    for k in range(-6,7):                                     # extrema at (k+1/2)pi
        c=(min((2*k+1)*HP[0],(2*k+1)*HP[1]),max((2*k+1)*HP[0],(2*k+1)*HP[1]))
        if c[0]<=x[1] and c[1]>=x[0]:
            if k%2: lo=-ONE
            else: hi=ONE
    return lo,hi
def cos(x): return sin(add(x,HP))
half=lambda x:(x[0]>>1,(x[1]+1)>>1)
def ang(k8): return (k8*QP[0],k8*QP[1]) if k8>=0 else (k8*QP[1],k8*QP[0])                       # k8*pi/4
# The two problems.  Exact data live in a number field Q[x]/(p); an element is a tuple of rational coefficients.
class Field:
    def __init__(f,red,x): f.n=len(red); f.red=red; f.pw=[(ONE,ONE)]; [f.pw.append(mul(f.pw[-1],x)) for _ in red[1:]]
    def __call__(f,*c): return tuple(Q(v) for v in c)+(Q(0),)*(f.n-len(c))
    def add(f,a,b): return tuple(x+y for x,y in zip(a,b))
    def sc(f,a,q): return tuple(x*q for x in a)
    def sub(f,a,b): return f.add(a,f.sc(b,-1))
    def mul(f,a,b):
        c=[Q(0)]*(2*f.n-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): c[i+j]+=x*y
        for k in range(2*f.n-2,f.n-1,-1):                     # x^n = sum red_i x^i
            for i,r in enumerate(f.red): c[k-f.n+i]+=c[k]*r
        return tuple(c[:f.n])
    def enc(f,a):
        t=(0,0)
        for q,p in zip(a,f.pw): t=add(t,mul(rat(q),p))
        return t
h=Q(1,2)
def asin(y):                                                  # y enclosure inside (0,1): bisection for an enclosure of arcsin(y)
    def go(good):
        l,u=0,3*ONE//2
        while u-l>1:
            m=(l+u)//2
            if good(m): l=m
            else: u=m
        return l,u
    return go(lambda m: sinpt(m)[1]<y[0])[0],go(lambda m: sinpt(m)[0]<=y[1])[1]
def setup(problem):
    """NAMES, field, exact centres, exact (cos,sin) and enclosed angle of every square, exact side"""
    global NAMES,NS,NV,SV,FD,CEN,CS,ANG,SS,GX,GY,SI
    if problem==7:                                            # Green's covering, delta=(sqrt2-1)/2, side 2+delta
        f=FD=Field((2,0),SQ2); NAMES=['D1','D2','F','A','B','C','E']; d=f(-h,h); SS=f(h*3,h); m=f.sc(f.add(f(1),d),h); d2=f.sc(d,h); H=f(h); T=f(3*h)
        CEN=[(d2,m),(f.sub(SS,m),f.sub(SS,d2)),(H,f.add(T,d)),(f.add(d,H),H),(f.add(T,d),H),(f.add(d,H),T),(f.add(T,d),T)]; r=f(0,h); CS=[(r,r)]*2+[(f(1),f(0))]*5; ANG=[ang(1)]*2+[(0,0)]*5
    elif problem==8:                                          # Green's covering of side 1+sqrt2: corner squares c1..c4, squares at 45 degrees db dt dl dr on the axes of the container
        f=FD=Field((2,0),SQ2); NAMES=['c1','c2','c3','c4','db','dt','dl','dr']; SS=f(1,1); H=f(h); M=f.sc(SS,h); T=f.sub(SS,H); r=f(0,h)
        CEN=[(H,H),(T,H),(H,T),(T,T),(M,H),(M,T),(H,M),(T,M)]; CS=[(f(1),f(0))]*4+[(r,r)]*4; ANG=[(0,0)]*4+[ang(1)]*4
    elif problem==3:                                          # side s with s^4=s^2+1; tilt atan(s): cos=s^2-1, sin=1/s=s^3-s
        lo,hi=ONE,2*ONE
        while hi-lo>1:
            m=(lo+hi)//2
            if m**4<(m*m<<(2*P))+(1<<(4*P)): lo=m
            else: hi=m
        f=FD=Field((1,0,1,0),(lo,hi)); NAMES=['A','B','C']; SS=f(0,1); c,s=f(-1,0,1),f(0,-1,0,1); u=f.add(s,f(h)); cx=f.add(f.mul(u,c),f.sc(s,h)); cy=f.sub(f.mul(u,s),f.sc(c,h))
        CEN=[(f(h),f.sub(SS,f(h))),(f.sub(SS,cy),f.sub(SS,cx)),(cx,cy)]; CS=[(f(1),f(0)),(s,c),(c,s)]; ANG=[(0,0),asin(f.enc(c)),asin(f.enc(s))]
    else: raise Bad('problem')
    for c,s in CS:
        if FD.add(FD.mul(c,c),FD.mul(s,s))!=FD(1): raise Bad('not a rotation')
    NS=len(NAMES); SV=3*NS; NV=SV+1; GX=[FD.enc(c[0]) for c in CEN]; GY=[FD.enc(c[1]) for c in CEN]; SI=FD.enc(SS)
class Box:
    """absolute enclosures of centres, angles and side for the box lo..hi"""
    def __init__(b,lo,hi):
        b.x=[];b.y=[];b.tr=[];b.al=[]; f=lambda i:(lo[i]<<SH,hi[i]<<SH)
        for m in range(NS):
            b.x.append(add(GX[m],f(3*m)));b.y.append(add(GY[m],f(3*m+1))); A=[add(add(ANG[m],ang(2*e)),f(3*m+2)) for e in range(4)]; b.al.append(A)
            c,s=cos(A[0]),sin(A[0]); b.tr.append([(c,s),(neg(s),c),(neg(c),neg(s)),(s,neg(c))])
        b.s=add(SI,f(SV)); b.pc={}
    def excl(b,m,X,Y):
        dx,dy=sub(X,b.x[m]),sub(Y,b.y[m]); return any(mul(c,dx)[0]+mul(s,dy)[0]>HALF for c,s in b.tr[m])
def linedat(b,l,o):
    i,k=l
    if i<0:
        a=ang(2*[2,3,0,1][k]); c=[(0,0),(0,0),b.s,b.s][k]; off=[o[0],o[1],(-o[0][1],-o[0][0]),(-o[1][1],-o[1][0])][k]
        n=[((-ONE,-ONE),(0,0)),((0,0),(-ONE,-ONE)),((ONE,ONE),(0,0)),((0,0),(ONE,ONE))][k]; return a,add(c,off) if k<2 else add(c,off),n
    n=b.tr[i][k]; X,Y=sub(b.x[i],o[0]),sub(b.y[i],o[1]); return b.al[i][k],add(add(mul(n[0],X),mul(n[1],Y)),(HALF,HALF)),n
class Local:
    def __init__(c,cert,lists):
        c.F=cert['F']; c.chain=lists; c.con=[]
        for l1,l2,l3,o in cert['conds']:
            L=[tuple(l) for l in(l1,l2,l3)]
            if L[2][0]<0 or L[2][0] in(L[0][0],L[1][0]) or not all(-1<=i<NS and 0<=k<4 for i,k in L): raise Bad('condition shape')
            c.con.append((L,(rat(Q(str(o[0]))),rat(Q(str(o[1]))))))
    def valid(c,b,n):
        """hypotheses of fact (b) on the whole box; returns sg"""
        L,o=c.con[n]; (a1,c1,n1),(a2,c2,n2)=linedat(b,L[0],o),linedat(b,L[1],o); D=sin(sub(a2,a1))
        if D[0]>0: sg=1
        elif D[1]<0: sg=-1
        else: raise Bad('parallel lines')
        def div(x):
            y=D if sg>0 else neg(D); x=x if sg>0 else neg(x)
            return ((x[0]<<P)//(y[1] if x[0]>=0 else y[0]),cdiv(x[1]<<P,y[0] if x[1]>=0 else y[1]))
        X=add(div(sub(mul(c1,n2[1]),mul(n1[1],c2))),o[0]); Y=add(div(sub(mul(n1[0],c2),mul(c1,n2[0]))),o[1]); sides=[k for i,k in L[:2] if i<0]
        if len(sides)==2 and set(sides) in({0,2},{1,3}): raise Bad('sides')
        # strictly inside the container in every direction not fixed by a side, so points of the container outside i and j exist arbitrarily near P
        # one side and an edge of i: it is enough that the side continues beyond P in the outward direction w of i, and P is on the side at all:
        # if i holds the container corner c behind P, then n.c<=c_i, so P is not behind c.
        edge=[l for l in L[:2] if l[0]>=0]
        def inside(V,ax,other):
            if V[0]>0 and V[1]<b.s[0]: return True
            if len(sides)!=1: return False
            i,k=edge[0]; w=b.tr[i][k][ax]; side=0 if sides[0]<2 else c.F
            if w[1]<0: far,back=V[0]>0,c.F
            elif w[0]>0: far,back=V[1]<b.s[0],0
            else: return False
            return far and ((back,side) if ax==0 else (side,back)) in c.chain[i]
        if not {0,2}&set(sides) and not inside(X,0,Y): raise Bad('P may leave container')
        if not {1,3}&set(sides) and not inside(Y,1,X): raise Bad('P may leave container')
        for m in range(NS):
            if m not in(L[0][0],L[1][0],L[2][0]) and not b.excl(m,X,Y): raise Bad('another square may reach P')
        return sg
    def condFJ(c,b,n,sg,wantJ):
        L,o=c.con[n]; D=[linedat(b,l,o) for l in L]; a=[x[0] for x in D]; C=[x[1] for x in D]
        df=[sub(a[2],a[1]),sub(a[0],a[2]),sub(a[1],a[0])]; s=[sin(x) for x in df]
        if not wantJ:
            v=add(add(mul(C[0],s[0]),mul(C[1],s[1])),mul(C[2],s[2])); return v if sg>0 else neg(v)
        q=[cos(x) for x in df]; J={}
        for t,(i,k) in enumerate(L):
            if i<0:
                if k>=2: J[SV]=add(J.get(SV,(0,0)),s[t])      # side line moves with s
                continue
            nx,ny=D[t][2]; X,Y=sub(b.x[i],o[0]),sub(b.y[i],o[1]); cp=sub(mul(nx,Y),mul(ny,X)); u,v=(t+1)%3,(t+2)%3
            g=[mul(nx,s[t]),mul(ny,s[t]),add(mul(cp,s[t]),sub(mul(C[u],q[u]),mul(C[v],q[v])))]
            for r in range(3): J[3*i+r]=add(J.get(3*i+r,(0,0)),g[r])
        return J if sg>0 else {k:neg(v) for k,v in J.items()}
    def point(c,b,x,y): return tuple((x*b.s[0]//c.F,cdiv(x*b.s[1],c.F))),tuple((y*b.s[0]//c.F,cdiv(y*b.s[1],c.F)))
    def factFJ(c,b,f,wantJ):
        m,e,x,y=f; X,Y=c.point(b,x,y); dx,dy=sub(X,b.x[m]),sub(Y,b.y[m]); nx,ny=b.tr[m][e]
        if not wantJ: return sub((HALF,HALF),add(mul(nx,dx),mul(ny,dy)))
        t=add(mul(nx,(x*ONE//c.F,cdiv(x*ONE,c.F))),mul(ny,(y*ONE//c.F,cdiv(y*ONE,c.F)))); return {3*m:nx,3*m+1:ny,3*m+2:sub(mul(ny,dx),mul(nx,dy)),SV:neg(t)}
    def factok(c,b,f):
        m,e,x,y=f
        if not(0<=m<NS and 0<=e<4 and 0<=x<=c.F and 0<=y<=c.F): raise Bad('fact shape')
        if (x,y) in c.chain[m]: return
        X,Y=c.point(b,x,y)
        for i in range(NS):
            if i!=m and not b.excl(i,X,Y): raise Bad('point not forced')
    def comb(c,mult,table,z0):
        """sum of multiplier*fact: constant term and coefficient intervals"""
        F=[0,0]; A={}
        for f,l in mult:
            if not(isinstance(l,int) and l>=0): raise Bad('multiplier')
            f0,J=table(f if isinstance(f,int) else tuple(f)); F[0]+=l*f0[0];F[1]+=l*f0[1]
            for k,v in J.items():
                a=A.get(k)
                if a is None: A[k]=[l*v[0],l*v[1]]
                else: a[0]+=l*v[0];a[1]+=l*v[1]
        return F,A
    def sup(c,A,lo,hi,z0,skip=-1):
        """sup of sum A_j (z_j-z0_j), scale 2^-(P+40)"""
        t=0
        for j,(a,b) in A.items():
            if j!=skip: p,q=lo[j]-z0[j],hi[j]-z0[j]; t+=max(a*p,a*q,b*p,b*q)
        return t
    def bound(c,F,A,i,sg,lo,hi,z0):
        """upper bound (units 2^-40, rounded up) for sg*z_i"""
        a,b=A[i]; p,q=lo[i]-z0[i],hi[i]-z0[i]; T0=(F[1]<<40)+c.sup(A,lo,hi,z0,i); best=None
        # for ANY number g: 0 <= T0+A_i d <= T0+g d+sup{(A-g)d : A in [a,b], d in [p,q]}, so -g d <= T.  Try 17 points of [a,b] and the balance point.
        for g in[a+(b-a)*t//16 for t in range(17)]+[(b*q-a*p)//(q-p) if p<0<q else a]:
            m=-sg*g
            if m<=0: continue
            B=sg*z0[i]+cdiv(T0+max((x-g)*d for x in(a,b) for d in(p,q)),m); best=B if best is None else min(best,B)
        if best is None: raise Bad('wrong sign')
        return best
    def core(c,W,cert):
        lo=[-w for w in W]; lo[SV]=0; hi=list(W); b=Box(lo,hi); sg=[c.valid(b,n) for n in range(len(c.con))]; zero=[0]*NV; J=[c.condFJ(b,n,sg[n],True) for n in range(len(sg))]; done=set(); worst=Q(0)
        for n,(L,o) in enumerate(c.con): c.greenzero(L)
        def corner(f):                                        # chain fact at a point q*s/F that lies on edge e of m at the optimum, exactly in FD
            m,e,x,y=f
            if not 0<=m<NS or (x,y) not in c.chain[m] or not 0<=e<4: raise Bad('corner fact')
            K=FD; p,q=CS[m]
            for _ in range(e): p,q=K.sc(q,-1),p
            z=[K.sub(K.sc(SS,Q(v,c.F)),g) for v,g in zip((x,y),CEN[m])]
            if K.add(K.mul(p,z[0]),K.mul(q,z[1]))!=K(h): raise Bad('corner fact not tight')
            return c.factFJ(b,f,True)
        for i,s,m in cert:
            if s not in(1,-1) or not 0<=i<NV: raise Bad('core shape')
            F,A=c.comb(m,lambda f:((0,0),J[f] if isinstance(f,int) else corner(f)),zero); B=c.bound(F,A,i,s,lo,hi,zero)
            if B>=W[i]: raise Bad('core does not contract')
            worst=max(worst,Q(B,W[i])); done.add((i,s))
        if done!={(i,s) for i in range(SV) for s in(1,-1)}|{(SV,1)}: raise Bad('core incomplete')
        return float(worst)
    def greenzero(c,L):
        """F_c(Green)=0 exactly in Q(sqrt2)"""
        f=FD; ln=[]
        for i,k in L:
            c,s=(f(1),f(0)) if i<0 else CS[i]
            for _ in range((k+2)%4 if i<0 else k): c,s=f.sc(s,-1),c       # quarter turns; side k has outward normal at angle (k+2)*pi/2
            C=(f(0),f(0),SS,SS)[k] if i<0 else f.add(f.add(f.mul(c,CEN[i][0]),f.mul(s,CEN[i][1])),f(h))
            ln.append((c,s,C))
        t=f(0)
        for u in range(3): p,q=ln[(u+1)%3],ln[(u+2)%3]; t=f.add(t,f.mul(ln[u][2],f.sub(f.mul(q[1],p[0]),f.mul(q[0],p[1]))))
        if t!=f(0): raise Bad('Green is not on the boundary of a condition')
    def replay(c,node,lo,hi,W,st):
        """apply the rounds of one node; returns final box or None if closed"""
        lo=list(lo);hi=list(hi); st['nodes']+=1; closed=False
        if not ints(node['r']) or not ints(node.get('split',[])): raise Bad('non-integer data')
        for rd in node['r']:
            if closed: raise Bad('data after closing')
            b=Box(lo,hi)
            if rd[0]=='pt':
                X,Y=c.point(b,*rd[1])
                if not(0<=min(rd[1]) and max(rd[1])<=c.F and all(b.excl(m,X,Y) for m in range(NS))): raise Bad('point leaf')
                closed=True; continue
            z0=[(p+q)//2 for p,q in zip(lo,hi)]; bz=Box(z0,z0); tab={}
            def table(f):
                if f not in tab:
                    if isinstance(f,int): sg=c.valid(b,f); tab[f]=(c.condFJ(bz,f,sg,False),c.condFJ(b,f,sg,True))
                    else: c.factok(b,f); tab[f]=(c.factFJ(bz,f,False),c.factFJ(b,f,True))
                return tab[f]
            if rd[0]=='empty':
                F,A=c.comb(rd[1],table,z0)
                if (F[1]<<40)+c.sup(A,lo,hi,z0)>=0: raise Bad('empty leaf')
                closed=True; continue
            if rd[0]!='round': raise Bad('kind')
            for i,sg,B,m in rd[1]:
                if sg not in(1,-1) or not 0<=i<NV: raise Bad('bound shape')
                F,A=c.comb(m,table,z0)
                v=c.bound(F,A,i,sg,lo,hi,z0)
                if v>B: raise Bad('bound: var %d sign %d derived %.9f claimed %.9f box %s'%(i,sg,v/2**40,B/2**40,[round((q-p)/2**41,4) for p,q in zip(lo,hi)]))
                st['bounds']+=1
                if sg>0: hi[i]=min(hi[i],B)
                else: lo[i]=max(lo[i],-B)
        if closed:
            if node.get('leaf')!='empty': raise Bad('leaf')
            st['empty']+=1; return None
        if node.get('leaf')=='core':
            if lo[SV]<0 or not all(-w<=p and q<=w for p,q,w in zip(lo,hi,W)): raise Bad('not in core')   # the core argument needs s>=s*
            st['core']+=1; return None
        if 'leaf' in node: raise Bad('open leaf')
        return lo,hi
    def tree(c,node,lo,hi,W,st,depth=0,cut=None,out=None):
        if cut is not None and depth==cut: out.append((node,lo,hi)); return
        r=c.replay(node,lo,hi,W,st)
        if r is None: return
        lo,hi=r; k,m=node['split']
        if not(0<=k<SV and len(node['kids'])==2): raise Bad('split')
        h1=list(hi);h1[k]=m;l2=list(lo);l2[k]=m               # both halves together contain the box for any m
        if m<lo[k] or m>hi[k]: raise Bad('split value')
        c.tree(node['kids'][0],lo,h1,W,st,depth+1,cut,out); c.tree(node['kids'][1],l2,hi,W,st,depth+1,cut,out)
def startbox(m,pts,s0,F,lo,hi,sig,K=4096):
    """every unit square containing pts*s0/F has centre*sigma and angle inside the box, for all sigma in sig"""
    S0=rat(s0); X=[(x*S0[0]//F,cdiv(x*S0[1],F)) for x,_ in pts]; Y=[(y*S0[0]//F,cdiv(y*S0[1],F)) for _,y in pts]; ok=0
    base=ANG[m]; L=[(lo[3*m+r]<<SH,hi[3*m+r]<<SH) for r in range(3)]; todo=[(j,K) for j in range(-K//2,K//2)]            # angle displacement in [-pi/4,pi/4], cells of pi/2K
    while todo:
        j,k=todo.pop(); t=(min(j*HP[0]//k,j*HP[1]//k),max(cdiv((j+1)*HP[0],k),cdiv((j+1)*HP[1],k))); A=add(base,t); c,s=cos(A),sin(A); mid=add(base,((t[0]+t[1])//2,)*2); hw=(t[1]-t[0])//2+2
        c0,s0_=cos(mid),sin(mid); u=[add(mul(c0,x),mul(s0_,y)) for x,y in zip(X,Y)]; v=[sub(mul(c0,y),mul(s0_,x)) for x,y in zip(X,Y)]
        # a unit square turned by <=hw about its centre lies in the concentric square of half side 1/2+hw at the middle angle
        H=HALF+hw; ul,uh=max(x[0] for x in u)-H,min(x[1] for x in u)+H; vl,vh=max(x[0] for x in v)-H,min(x[1] for x in v)+H
        if ul>uh or vl>vh: continue
        # S(3): the reflection y->s-y keeps the corner pattern (C holds (s,0),(s,s)), swaps A and B and sends C's angle a to pi/2-a; so assume a>=pi/4
        if NS==3 and m==2 and set(pts)=={(F,0),(F,F)} and A[0]>=0 and A[1]<=QP[0]: continue
        cx=sub(mul(c0,(ul,uh)),mul(s0_,(vl,vh))); cy=add(mul(s0_,(ul,uh)),mul(c0,(vl,vh))); ok+=1
        dx,dy=sub(mul(cx,sig),GX[m]),sub(mul(cy,sig),GY[m])
        if all(l[0]<=z[0] and z[1]<=l[1] for l,z in zip(L,(dx,dy,t))): continue
        if k>=K*16: raise Bad('start box too small: '+NAMES[m])
        todo+=[(2*j,2*k),(2*j+1,2*k)]
    return ok
def work(a):
    global _C
    n,lo,hi,W=a; st=dict(nodes=0,bounds=0,empty=0,core=0)
    try: _C.tree(n,lo,hi,W,st)
    except Bad as e: return str(e)
    return st
def main(chainfile,localfile,procs=4,shift=0):
    global _C
    import gzip; ch=json.load(open(chainfile)); ce=json.load((gzip.open if localfile.endswith('.gz') else open)(localfile,'rt')); setup(ce.get('problem',7))
    if not chain_ok(ch): raise Bad('malformed input')                       # points in the container, one continuing child per step
    F=ch['F']; s0=Q(str(ch['s'])); n1=F//2+1; f=F//4
    if ce['F']!=F or Q(ce['s0'])!=s0: raise Bad('files do not match')
    lists=[[((a*f)*2,(c*f)*2) for a,c in l] for l in ch['root']]; t=ch['tree']; pt=lambda q:(2*(q//n1),2*(q%n1))
    while t[0]=='br':                                         # the only child that is not a refuted leaf continues the chain
        i,k=[x for x in t[3] if x[1][0] in('br','green')][0]; lists[i].append(pt(t[2])); t=k
    order=[ch['names'].index(x) for x in NAMES]; pts=[lists[i] for i in order]; lo,hi,W=ce['lo'],ce['hi'],ce['W']
    if len(lo)!=NV or len(hi)!=NV or len(W)!=NV or min(W)<=0: raise Bad('shape')
    if ch['n']!=NS or sorted(order)!=list(range(NS)): raise Bad('shape')
    if not all(ints(x) for x in(lo,hi,W,ce['core'],[c[:3] for c in ce['conds']],F)): raise Bad('malformed input')
    if hi[SV]<=0 or (NS==7 and not add(SI,(hi[SV]<<SH,)*2)[0]*1000>=2208*ONE): raise Bad('side range empty, or does not reach 2.208 (n=7)')
    if NS==8 and not add(SI,(hi[SV]<<SH,)*2)[0]*10000>=24145*ONE: raise Bad('side range does not reach 2.4145')
    top=add(SI,(hi[SV]<<SH,)*2); inv=lambda x:(cdiv(x[1]*s0.denominator,s0.numerator)); sig=(SI[0]*s0.denominator//s0.numerator-1,inv(top)+1)
    if lo[SV]>0: raise Bad('side range')
    if not SI[0]*s0.denominator>=ONE*s0.numerator: raise Bad('s0>s*')
    for m in range(NS): startbox(m,pts[m],s0,F,lo,hi,sig)
    c=_C=Local(ce,[set(p) for p in pts]); th=c.core(W,ce['core']); lo=list(lo); lo[SV]=shift; print('start box ok; core contraction factor %.3f'%th,flush=True)
    st=dict(nodes=0,bounds=0,empty=0,core=0); out=[]; c.tree(ce['tree'],lo,hi,W,st,0,7,out)
    import multiprocessing as mp
    err=None                                                  # raise only after the queue is empty: leaving the pool early can deadlock
    with mp.get_context('fork').Pool(procs) as p:
        for r in p.imap_unordered(work,[(n,l,u,W) for n,l,u in out]):
            if isinstance(r,str): err=err or r
            else:
                for k in st: st[k]+=r[k]
    if err is not None: raise Bad(err)
    print('LOCAL STEP PROVED for sides s* <= s <= s*+%.6f'%(hi[SV]/2**40),st); return True
if __name__=='__main__':
    try: main(sys.argv[1],sys.argv[2],int(sys.argv[3]) if len(sys.argv)>3 else 4,int(sys.argv[4]) if len(sys.argv)>4 else 0)
    except Bad as e: print('REJECTED:',e); sys.exit(1)
