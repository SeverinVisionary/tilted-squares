"""Second, separately written proof run for the box search and the core (Propositions 8 and 9 of the paper).

8-square version of the 7-square program: only Green's covering, the side range and the order of the squares were changed (green, SMAX).
Written from a description of the argument only, without a look at the first program; the certificate
local.json.gz is NOT used: this program does its own box search with its own inequalities. Its only input is the
chain file, from which it takes the points that each square must contain (Proposition 4, assumed here).

Claim checked: if eight closed unit squares cover [0,s]^2, s* <= s <= 2.4145, and square m contains (i,j)*s/F for every (i,j) in its
list, then s = s* and the squares are Green's.

Rigour: interval arithmetic on IEEE doubles, every operation rounded outwards by nextafter; sin, cos and sqrt(2) from Arb balls (python-flint).
LP solutions (HiGHS) are used only as nonnegative multipliers; each bound is recomputed from them with an explicit rounding allowance.
usage: search8.py chain.json [--smin X] [--workers N] [--limit N]"""
import sys,json,math,time,heapq,argparse
if not __debug__: sys.exit('do not run with python -O, the checks are assert statements')
from fractions import Fraction as Fr
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from scipy.optimize import linprog
from flint import arb,ctx
ctx.prec=80
INF=np.inf
dn=lambda x:np.nextafter(x,-INF)
up=lambda x:np.nextafter(x,INF)
# ---------- intervals: pairs (lo,hi) of arrays
def add(a,b):return dn(a[0]+b[0]),up(a[1]+b[1])
def neg(a):return -a[1],-a[0]
def sub(a,b):return add(a,neg(b))
def mul(a,b):
    p=(a[0]*b[0],a[0]*b[1],a[1]*b[0],a[1]*b[1])
    return dn(np.minimum(np.minimum(p[0],p[1]),np.minimum(p[2],p[3]))),up(np.maximum(np.maximum(p[0],p[1]),np.maximum(p[2],p[3])))
def ix(a,i):return a[0][i],a[1][i]
def ab(x):                                       # Arb ball -> enclosing floats
    m,r=float(x.mid()),float(x.rad());return float(dn(dn(m-r))),float(up(up(m+r)))
def trig(lo,hi):
    """enclosures of sin and cos on [lo,hi]; extrema handled by testing for k*pi/2 with a generous margin"""
    s0,s1,c0,c1=ab(arb(lo).sin()),ab(arb(hi).sin()),ab(arb(lo).cos()),ab(arb(hi).cos())
    S=[min(s0[0],s1[0]),max(s0[1],s1[1])];C=[min(c0[0],c1[0]),max(c0[1],c1[1])]
    for k in range(math.floor((lo-1e-9)/(math.pi/2)),math.ceil((hi+1e-9)/(math.pi/2))+1):
        if lo-1e-9<=k*math.pi/2<=hi+1e-9:
            q=k%4
            if q==0:C[1]=1.
            if q==1:S[1]=1.
            if q==2:C[0]=-1.
            if q==3:S[0]=-1.
    return S,C
# ---------- lines. Squares 0..n-1, container = "square" n. Line a=4*i+k has outward normal angle th_i+k*pi/2.
class Geo:
    """interval tables for one box. z = (x0,y0,t0,x1,...,s); container has angle 0 and offsets s,s,0,0"""
    def __init__(g,lo,hi,n):
        g.lo,g.hi,g.n=lo,hi,n;N=n+1
        tl=np.r_[lo[2:3*n:3],0.];th=np.r_[hi[2:3*n:3],0.]
        S=np.zeros((2,N,N));C=np.zeros((2,N,N))   # S[i,j]=sin(th_i-th_j)
        for i in range(N):
            for j in range(N):
                if i==j:C[:,i,j]=1
                else:S[:,i,j],C[:,i,j]=trig(float(dn(tl[i]-th[j])),float(up(th[i]-tl[j])))
        def quarter(S,C,r):                       # sin, cos of (d + r*pi/2)
            return [(S,C),(C,neg(S)),(neg(S),neg(C)),(neg(C),S)][r]
        g.S=np.zeros((2,4*N,4*N));g.C=np.zeros((2,4*N,4*N))
        for k in range(4):
            for l in range(4):
                a,b=quarter((S[0],S[1]),(C[0],C[1]),(k-l)%4)
                for t in(0,1):g.S[t,k::4,l::4]=a[t];g.C[t,k::4,l::4]=b[t]
        g.S=(g.S[0],g.S[1]);g.C=(g.C[0],g.C[1])
        r=4*n                                     # normal of line a: (cos,sin)(alpha_a - 0)
        g.nx=ix(g.C,(slice(None),r));g.ny=ix(g.S,(slice(None),r))
    def offsets(g,P):
        """c and dc/dtheta for all lines, with the origin moved to each P (m,2): arrays (m,4N)"""
        n=g.n;m=len(P);sq=np.repeat(np.arange(n),4)
        px,py=P[:,:1],P[:,1:]
        X=(dn(g.lo[3*sq][None]-px),up(g.hi[3*sq][None]-px));Y=(dn(g.lo[3*sq+1][None]-py),up(g.hi[3*sq+1][None]-py))
        nx=ix(g.nx,slice(0,4*n));ny=ix(g.ny,slice(0,4*n))
        c=add(add(mul(X,nx),mul(Y,ny)),(.5,.5));d=sub(mul(Y,nx),mul(X,ny))
        s0,s1=g.lo[-1],g.hi[-1]
        cl=np.hstack([dn(s0-px),dn(s0-py),px,py]);ch=np.hstack([up(s1-px),up(s1-py),px,py])
        z=np.zeros((m,4))
        return (np.hstack([c[0],cl]),np.hstack([c[1],ch])),(np.hstack([d[0],z]),np.hstack([d[1],z]))
def pairs(n):
    A=[(a,b) for a in range(4*n) for b in range(a+1,4*n+4) if a//4!=b//4];return np.array(A)
def det(g,c,a,b,e):
    """c_a sin(e-b)+c_b sin(a-e)+c_e sin(b-a); a,b index rows of c (one row per crossing), e any broadcastable line index"""
    r=np.arange(len(a))[:,None] if np.ndim(e)==2 else np.arange(len(a))
    A,B=(a[:,None],b[:,None]) if np.ndim(e)==2 else(a,b)
    return add(add(mul(ix(c,(r,A)),ix(g.S,(e,B))),mul(ix(c,(r,B)),ix(g.S,(A,e)))),mul(ix(c,(r,e)),ix(g.S,(B,A))))
def sgn(v,s):return np.where(s>0,v[0],-v[1]),np.where(s>0,v[1],-v[0])
def grads(g,c,dc,a,b,e):
    """gradient intervals of det (a,b crossing lines, e third line, 2-d e): list of (column index, interval)"""
    n=g.n;r=np.arange(len(a))[:,None];A,B=a[:,None],b[:,None];out=[]
    Seb,Sae,Sba=ix(g.S,(e,B)),ix(g.S,(A,e)),ix(g.S,(B,A));Ceb,Cae,Cba=ix(g.C,(e,B)),ix(g.C,(A,e)),ix(g.C,(B,A))
    ca,cb,ce=ix(c,(r,A)),ix(c,(r,B)),ix(c,(r,e))
    for l,S,t in((A,Seb,add(mul(ix(dc,(r,A)),Seb),sub(mul(cb,Cae),mul(ce,Cba)))),
                 (B,Sae,add(mul(ix(dc,(r,B)),Sae),sub(mul(ce,Cba),mul(ca,Ceb)))),
                 (e,Sba,add(mul(ix(dc,(r,e)),Sba),sub(mul(ca,Ceb),mul(cb,Cae))))):
        out.append((l,mul(ix(g.nx,l),S),mul(ix(g.ny,l),S),t,S))
    return out
def scatter(g,gr,sel,sig):
    """dense gradient (lo,hi) of selected (row,col) entries of the crossing table, in the 3n+1 variables"""
    n=g.n;R,K=sel;m=len(R);L=np.zeros((m,3*n+1));H=L.copy();r=np.arange(m)
    for l,gx,gy,gt,S in gr:
        lb=np.broadcast_to(l,gt[0].shape)[R,K];sq=lb//4;isq=sq<n;sg=sig[R]
        for off,v in((0,gx),(1,gy),(2,gt)):
            u=sgn((np.broadcast_to(v[0],gt[0].shape)[R,K],np.broadcast_to(v[1],gt[0].shape)[R,K]),sg)
            L[r[isq],3*sq[isq]+off]=u[0][isq];H[r[isq],3*sq[isq]+off]=u[1][isq]   # a, b, e are on three different squares
        w=(~isq)&(lb%4<2);u=sgn((np.broadcast_to(S[0],gt[0].shape)[R,K],np.broadcast_to(S[1],gt[0].shape)[R,K]),sg)
        L[r[w],3*n]=dn(L[r[w],3*n]+u[0][w]);H[r[w],3*n]=up(H[r[w],3*n]+u[1][w])
    return L,H
class Contradiction(Exception):pass
def facts(lo,hi,lists,F,n,PAIR,want='rows'):
    """valid linear facts on the box: rows (A,r) meaning A.d + r >= 0 for d = z-mid.  want='core': gradients and labels only"""
    mid=(lo+hi)/2;w=up(np.maximum(hi-mid,mid-lo));g=Geo(lo,hi,n);g0=Geo(mid,mid,n)
    a,b=PAIR[:,0],PAIR[:,1]
    Sba=ix(g.S,(b,a));ok=(Sba[0]>0.02)|(Sba[1]<-0.02);a,b=a[ok],b[ok]
    sig=np.where(Sba[0][ok]>0,1,-1)
    # approximate crossing (any float point is a valid origin)
    nx,ny=(g0.nx[0]+g0.nx[1])/2,(g0.ny[0]+g0.ny[1])/2
    off=np.r_[[nx[l]*mid[3*(l//4)]+ny[l]*mid[3*(l//4)+1]+.5 for l in range(4*n)],mid[-1],mid[-1],0,0]
    D=nx[a]*ny[b]-ny[a]*nx[b];P=np.c_[(off[a]*ny[b]-ny[a]*off[b])/D,(nx[a]*off[b]-off[a]*nx[b])/D]
    near=((P>-.6)&(P<mid[-1]+.6)).all(1);a,b,sig,P=a[near],b[near],sig[near],P[near]
    c,dc=g.offsets(P);c0,_=g0.offsets(P)
    e=np.broadcast_to(np.arange(4*n+4),(len(a),4*n+4))
    V=sgn(det(g0,c0,a,b,e),sig[:,None]);Nat=sgn(det(g,c,a,b,e),sig[:,None])
    gr=grads(g,c,dc,a,b,e)
    # mean value enclosure of the determinant (sum over the three lines and the side)
    T=np.zeros(V[0].shape)
    wv=np.r_[w[:-1],0,0,0];ws=w[-1]
    for l,gx,gy,gt,S in gr:
        lb=np.broadcast_to(l,T.shape);sq=lb//4
        for o,v in((0,gx),(1,gy),(2,gt)):
            m_=np.maximum(abs(v[0]),abs(v[1]))*np.where(sq<n,wv[3*np.minimum(sq,n-1)+o],0);T=up(T+up(m_))
        T=up(T+up(np.maximum(abs(S[0]),abs(S[1]))*np.where((sq==n)&(lb%4<2),ws,0)))
    # note: for e on the same square as a or b the sum over lines still bounds the variation (triangle inequality)
    Lo=np.maximum(Nat[0],dn(V[0]-T));Hi=np.minimum(Nat[1],up(V[1]+T))
    r=np.arange(len(a))
    inside=np.ones(len(a),bool)
    for k in range(4):inside&=(Lo[:,4*n+k]>0)|(b==4*n+k)      # crossing strictly inside, or on the open side b
    out=np.zeros((len(a),n),bool)
    for m in range(n):out[:,m]=(Hi[:,4*m:4*m+4]<0).any(1)|(a//4==m)|(b//4==m)
    cnt=(~out).sum(1)
    if (inside&(cnt==0)).any():raise Contradiction('crossing that no square can reach')
    I=np.nonzero(inside&(cnt==1))[0];m=(~out[I]).argmax(1)
    R=np.repeat(I,4);K=(4*m[:,None]+np.arange(4)).ravel()
    keep=Lo[R,K]<(1e9 if want=='core' else 0);R,K=R[keep],K[keep]
    L,H=scatter(g,gr,(R,K),sig);v=V[1][R,K]
    lab=[('x',int(a[i]),int(b[i]),int(k)) for i,k in zip(R,K)]
    # containment of the list points (i,j)*s/F
    rows=[(L,H,v)]
    for q in range(n):
        p=lists[q];s=(lo[-1],hi[-1]);X=(dn(p[:,0]*s[0]/F-1e-15),up(p[:,0]*s[1]/F+1e-15));Y=(dn(p[:,1]*s[0]/F-1e-15),up(p[:,1]*s[1]/F+1e-15))
        s=(mid[-1],mid[-1]);X0=(p[:,0]*s[0]/F-1e-15,p[:,0]*s[1]/F+1e-15);Y0=(p[:,1]*s[0]/F-1e-15,p[:,1]*s[1]/F+1e-15)
        dx,dy=sub(X,(lo[3*q],hi[3*q])),sub(Y,(lo[3*q+1],hi[3*q+1]));ex,ey=sub(X0,(mid[3*q],mid[3*q])),sub(Y0,(mid[3*q+1],mid[3*q+1]))
        for k in range(4):
            l=4*q+k;N,M=ix(g.nx,l),ix(g.ny,l);v0=sub((.5,.5),add(mul(ex,ix(g0.nx,l)),mul(ey,ix(g0.ny,l))))
            t=sub(mul(dx,M),mul(dy,N))                         # d/dtheta of -(n.(q-c))
            f=(1/F-1e-17,1/F+1e-17);u=neg(mul(add(mul((p[:,0],p[:,0]),N),mul((p[:,1],p[:,1]),M)),f))
            L=np.zeros((len(p),3*n+1));H=L.copy()
            L[:,3*q],H[:,3*q]=N;L[:,3*q+1],H[:,3*q+1]=M;L[:,3*q+2],H[:,3*q+2]=t;L[:,-1],H[:,-1]=u
            rows.append((L,H,v0[1]));lab+=[('p',q,k,int(x_),int(y_)) for x_,y_ in p]
    L,H,v=[np.concatenate([x[i] for x in rows]) for i in range(3)]
    if want=='core':return L,H,lab
    J=(L+H)/2;rad=up(np.maximum(H-J,J-L));err=(rad*w).sum(1)*(1+1e-13)+1e-300
    rhs=up(v+err);use=rhs-(abs(J)*w).sum(1)*(1-1e-12)<1e-12     # rows that hold on the whole box anyway say nothing
    return J[use],rhs[use],mid,w,rad[use]
def dual(e,A,r,y,lo,hi):
    """rigorous upper bound of e.d subject to A d + r >= 0, lo<=d<=hi, from multipliers y>=0"""
    y=np.maximum(y,0);q=e+y@A;qe=1e-12*(abs(e)+y@abs(A))+1e-300
    t=np.maximum(q*lo,q*hi)+qe*np.maximum(abs(lo),abs(hi));o=y*r
    return float(o.sum()+t.sum()+1e-12*(abs(o).sum()+abs(t).sum())+1e-300)
def lpmax(e,A,r,lo,hi):
    s=linprog(-e,A_ub=-A,b_ub=r,bounds=np.c_[lo,hi],method='highs')
    if s.status==0:return dual(e,A,r,-s.ineqlin.marginals,lo,hi)
    return INF if s.status!=2 else None
def infeasible(A,r,lo,hi):
    """is A d + r >= 0 impossible on the box? maximise the least slack and check the multipliers"""
    m,k=A.shape;s=linprog(np.r_[np.zeros(k),-1],A_ub=np.c_[-A,np.ones(m)],b_ub=r,bounds=[*zip(lo,hi),(None,1)],method='highs')
    return s.status==0 and dual(np.zeros(k),A,r,-s.ineqlin.marginals,lo,hi)<0
def shrink(lo,hi,lists,F,n,PAIR,W,rounds=6):
    """tighten a box; returns (lo,hi,rad info) or None when it is contradictory"""
    nb=0;G0=CORE
    for it in range(rounds):
        try:A,r,mid,w,rad=facts(lo,hi,lists,F,n,PAIR)
        except Contradiction:return None,nb
        if not len(A):return (lo,hi),nb
        l0,h0=dn(lo-mid),up(hi-mid);nlo,nhi=lo.copy(),hi.copy();old=hi-lo
        for k in np.argsort(-(hi-lo)/W):
            for sg in(1,-1):
                e=np.zeros(3*n+1);e[k]=sg;v=lpmax(e,A,r,l0,h0)
                if v is None:
                    if infeasible(A,r,l0,h0):return None,nb+1
                    return (nlo,nhi),nb
                if v==INF:continue
                nb+=1
                if sg>0:nhi[k]=min(nhi[k],up(mid[k]+v));h0[k]=min(h0[k],up(nhi[k]-mid[k]))
                else:nlo[k]=max(nlo[k],dn(mid[k]-v));l0[k]=max(l0[k],dn(nlo[k]-mid[k]))
                if nlo[k]>nhi[k]:return None,nb
        lo,hi=nlo,nhi
        if G0 is not None and (lo>=G0[0]).all() and (hi<=G0[1]).all():return (lo,hi),nb
        if ((hi-lo)/old).min()>.8:break
    return (lo,hi),nb
# ---------- exact Green covering in Q(sqrt 2)
class R2:
    def __init__(s,a,b=0):s.a,s.b=Fr(a),Fr(b)
    def __add__(s,o):return R2(s.a+o.a,s.b+o.b)
    def __sub__(s,o):return R2(s.a-o.a,s.b-o.b)
    def __mul__(s,o):return R2(s.a*o.a+2*s.b*o.b,s.a*o.b+s.b*o.a)
    def zero(s):return s.a==0==s.b
    def iv(s):return ab(arb(s.a.numerator)/s.a.denominator+arb(2).sqrt()*s.b.numerator/s.b.denominator)
def sin8(k):k%=8;h=Fr(1,2);return [R2(0),R2(0,h),R2(1),R2(0,h),R2(0),R2(0,-h),R2(-1),R2(0,-h)][k]
def green():
    h=Fr(1,2);H=R2(h);S=R2(1,1);M=S*H;T=S-H        # side 1+sqrt2; corner squares, and squares at 45 degrees on the two axes of the container
    sq=[(H,M,1),(H,H,0),(H,T,0),(M,H,1),(M,T,1),(T,H,0),(T,M,1),(T,T,0)]  # order of the squares in the chain file; setup() asserts that it fits the lists
    return sq,S
def green_line(l,sq,S):
    i,k=divmod(l,4)
    if i==len(sq):return 2*k,[S,S,R2(0),R2(0)][k]
    x,y,t=sq[i];t=t+2*k;return t,x*sin8(t+2)+y*sin8(t)+R2(Fr(1,2))
def green_value(a,b,e,sq,S):
    (ta,ca),(tb,cb),(te,ce)=[green_line(l,sq,S) for l in(a,b,e)]
    return ca*sin8(te-tb)+cb*sin8(ta-te)+ce*sin8(tb-ta)
def point_value(q,k,i,j,F,sq,S):
    '''1/2 - n.(p - centre) for the point p=(i,j)*s/F, exact at Green's covering'''
    x,y,t=sq[q];t+=2*k;u=S*R2(Fr(i,F))-x;v=S*R2(Fr(j,F))-y;return R2(Fr(1,2))-(u*sin8(t+2)+v*sin8(t))
def core(W,n,PAIR,sq,S,GL,GH,lists,F):
    """contraction factor of the core box Green +- W, side in [s*,s*+W_s]"""
    lo,hi=dn(GL-W),up(GH+W);lo[-1]=GL[-1]
    L,H,lab=facts(lo,hi,lists,F,n,PAIR,'core')
    z=np.array([(green_value(*l[1:],sq,S) if l[0]=='x' else point_value(*l[1:],F,sq,S)).zero() for l in lab])
    L,H=L[z],H[z];J=(L+H)/2;rad=up(np.maximum(H-J,J-L));r=up((rad*W).sum(1)*(1+1e-13))
    l0,h0=-W.copy(),W.copy();l0[-1]=0;B=np.zeros(len(W))
    for k in range(len(W)):
        for sg in(1,-1):
            if k==len(W)-1 and sg<0:continue
            e=np.zeros(len(W));e[k]=sg;v=lpmax(e,J,r,l0,h0);B[k]=max(B[k],INF if v is None else v)
    return float(up((B/W).max()*(1+1e-15))),B,int(z.sum()),np.linalg.matrix_rank(J,1e-9)
# ---------- chain lists and start box
def chain_lists(fn):
    d=json.load(open(fn));F=d['F'];n=d['n'];h=F//2;L=[[(i*h,j*h) for i,j in l] for l in d['root']];t=d['tree'];M=h+1
    while t[0]!='green':
        assert t[0]=='br' and not t[1];go=[k for k in t[3] if k[1][0] in('br','green')];assert len(go)==1
        i,j=divmod(t[2],M);L[go[0][0]].append((2*i,2*j));t=go[0][1]
    return F,n,[np.array(l,float) for l in L]
def start_box(p,F,th,s0,s1,cells=2048):
    """angle and centre range of a unit square containing p*s/F for some s in [s0,s1]; angles th-pi/4..th+pi/4 suffice"""
    e=np.linspace(th-math.pi/4-1e-6,th+math.pi/4+1e-6,cells+1);good=[];box=np.array([INF,INF,-INF,-INF])
    for a,b in zip(e[:-1],e[1:]):
        S,C=trig(a,b);x=(dn(p[:,0]*s0/F-1e-15),up(p[:,0]*s1/F+1e-15));y=(dn(p[:,1]*s0/F-1e-15),up(p[:,1]*s1/F+1e-15))
        u=add(mul(x,C),mul(y,S));v=sub(mul(y,C),mul(x,S))
        ul,uh=dn(u[0].max()-.5),up(u[1].min()+.5);vl,vh=dn(v[0].max()-.5),up(v[1].min()+.5)
        # spread test with differences, sharper than the ranges above
        q=p[:,None]-p[None];k=dn(s0/F-1e-17);D=(q[...,0]*k,q[...,0]*k),(q[...,1]*k,q[...,1]*k)
        D=[(dn(z[0]),up(z[1])) for z in D];du=add(mul(D[0],C),mul(D[1],S))[0].max();dv=sub(mul(D[1],C),mul(D[0],S))[0].max()
        if du>1 or dv>1 or ul>uh or vl>vh:continue
        good.append((a,b));X=sub(mul((ul,uh),C),mul((vl,vh),S));Y=add(mul((ul,uh),S),mul((vl,vh),C))
        box=np.array([min(box[0],X[0]),min(box[1],Y[0]),max(box[2],X[1]),max(box[3],Y[1])])
    a,b=good[0][0],good[-1][1];assert a>e[1] and b<e[-2],'angle range reaches the end of the period'
    return box[0],box[2],box[1],box[3],a,b
CORE=None;CFG=None
def init(core_,cfg):
    global CORE,CFG;CORE=core_;CFG=cfg
def work(x):
    lo,hi=x;lists,F,n,PAIR,W=CFG;res,nb=shrink(lo,hi,lists,F,n,PAIR,W)
    if res is None:return 'empty',nb,None
    lo,hi=res
    if (lo>=CORE[0]).all() and (hi<=CORE[1]).all():return 'core',nb,None
    r=(hi-lo)/W;ang=np.arange(2,3*n,3);k=ang[r[ang].argmax()]
    if r[k]<.25:k=int(r.argmax())
    m=(lo[k]+hi[k])/2;h1,l2=hi.copy(),lo.copy();h1[k]=m;l2[k]=m
    return 'split',nb,[(lo,h1),(l2,hi)]
def setup(fn,smin=None,smax=2.4145):
    F,n,lists=chain_lists(fn);PAIR=pairs(n);sq,S=green()
    iv=[v.iv() for x,y,t in sq for v in(x,y)];q=ab(arb.pi()/4);GL,GH=[],[]
    for i,(x,y,t) in enumerate(sq):
        for v in(x.iv(),y.iv(),q if t else(0.,0.)):GL.append(v[0]);GH.append(v[1])
    s=S.iv();GL,GH=np.array(GL+[s[0]]),np.array(GH+[s[1]])
    for m,l in enumerate(lists):                       # labelling: Green's square m contains its list, at the side s* used for the start box
        x,y,t=GL[3*m:3*m+3];p=l*s[0]/F-[x,y];assert abs(p@[math.cos(t),math.sin(t)]).max()<.5+1e-9 and abs(p@[-math.sin(t),math.cos(t)]).max()<.5+1e-9,m
    s0=s[0] if smin is None else smin;lo,hi=np.zeros(3*n+1),np.zeros(3*n+1);lo[-1],hi[-1]=s0,up(smax)
    for m in range(n):
        b=start_box(lists[m],F,GL[3*m+2],s0,hi[-1]);lo[3*m:3*m+3]=b[0],b[2],b[4];hi[3*m:3*m+3]=b[1],b[3],b[5]
    return F,n,lists,PAIR,sq,S,GL,GH,lo,hi
def find_core(n,PAIR,sq,S,GL,GH,lists,F,scale=.02):
    W=np.full(3*n+1,.003);W[-1]=.001;best=None
    for it in range(40):                               # a heuristic for the shape of W; the final call of core() is the proof
        k,B,m,rk=core(W,n,PAIR,sq,S,GL,GH,lists,F)
        if k==INF or k>50:W=W*.5;continue
        if k<.85 and (best is None or W.max()>best[1].max()):best=(k,W.copy(),m,rk)
        T=np.maximum(B,1e-3*B.max());T=np.sqrt(T*W);W=T/T.max()*min(scale,W.max()*(1.15 if k<.8 else .85))
    return best
def main():
    p=argparse.ArgumentParser();p.add_argument('chain');p.add_argument('--smin',type=float);p.add_argument('--workers',type=int,default=4);p.add_argument('--limit',type=int,default=20000);p.add_argument('--near',type=float,help='TEST ONLY: cut the start box to this distance from Green; proves nothing about the theorem');o=p.parse_args()
    F,n,lists,PAIR,sq,S,GL,GH,lo,hi=setup(o.chain,o.smin);t0=time.time()
    if o.near:lo[:-1]=np.maximum(lo,GL-o.near)[:-1];hi[:-1]=np.minimum(hi,GH+o.near)[:-1]
    print('list points',sum(map(len,lists)),'start box half-widths: position %.3f, angle %.3f'%(max((hi-lo)[:-1][np.arange(3*n)%3<2])/2.,max((hi-lo)[2:3*n:3])/2),'side [%.7f,%.7f]'%(lo[-1],hi[-1]))
    k,W,m,rk=find_core(n,PAIR,sq,S,GL,GH,lists,F);k,B,m,rk=core(W,n,PAIR,sq,S,GL,GH,lists,F)
    print('core: contraction factor %.4f, %d facts vanishing exactly at Green, rank %d of %d, half-widths %.5f..%.5f, %.0f s'%(k,m,rk,3*n+1,W.min(),W.max(),time.time()-t0),flush=True)
    if not k<1:print('REJECTED: no contraction');sys.exit(1)
    C=(up(GH-W),dn(GL+W));C[0][-1]=GL[-1]              # inside Green +- W for every value in the enclosure of Green
    st=[(lo,hi)];cnt=dict(empty=0,core=0,split=0);nb=0;last=time.time()
    with ProcessPoolExecutor(o.workers,initializer=init,initargs=(C,(lists,F,n,PAIR,W))) as ex:
        while st:
            batch=[st.pop() for _ in range(min(len(st),16*o.workers))]
            for kind,b,kids in ex.map(work,batch):
                cnt[kind]+=1;nb+=b
                if kids:st+=kids
            if time.time()-last>60:last=time.time();print('  ',cnt,'open',len(st),'%.0f s'%(last-t0),flush=True)
            if sum(cnt.values())>o.limit:print('NOT PROVED: box limit reached',cnt,'open',len(st));sys.exit(1)
    assert cnt['split']+1==cnt['empty']+cnt['core']
    print('TEST RUN ON A CUT BOX CLOSED' if o.near else 'SECOND CHECK PASSED: s* <= s <= 2.4145 leaves only Green',dict(cnt,bounds=nb),'%.0f s'%(time.time()-t0))
if __name__=='__main__':main()
