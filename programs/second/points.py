"""Second, separately written exact check of Propositions 3 and 4 of the paper (patterns and chain).  Imports nothing from the first program.  Integers only (numpy int64 with range asserts;
weight sums as float64 matmul, exact because all sums are integers below 2^53).
Mathematics used: a unit square whose angle theta has t=tan(theta/2) in [p,p+1]/2^k differs from the centre angle (t_c=(2p+1)/2^(k+1)) by at most
2^-k (d theta/dt = 2/(1+t^2) <= 2), so it lies in a square of side cos+sin <= 1+2^-k aligned with the centre angle.  t in [0,1] gives all
directions mod 90 degrees.  With t_c=P/Q the rotation is rational and lattice points get integer coordinates in units s0/(F(P^2+Q^2)).
usage: points.py pattern chainfile file... | chain file     optional env SLACK=k: accept a weight inequality only if it holds with more than k to spare"""
import sys, os, json, heapq, numpy as np
SLACK=int(os.environ.get('SLACK','0'))      # demand sum <= total - SLACK - 1: tests a claimed least slack
from fractions import Fraction as Fr
KMAX=18
if not __debug__: sys.exit('points.py: do not run with python -O, the checks are assert statements')
SIDE={7:Fr('2.207'),8:Fr('2.414')}
class Geo:
    def __init__(g,F,s): g.F=F; g.s=Fr(str(s)); assert g.s>2; g.cells=0
    def frame(g,k,p,outer=True):
        P=2*p+1; Q=1<<(k+1); c=Q*Q-P*P; d=2*P*Q; n=P*P+Q*Q
        D=(g.F*n*g.s.denominator*((1<<k)+1))//(g.s.numerator*(1<<k)) if outer else (g.F*n*g.s.denominator)//g.s.numerator   # floor of (1+2^-k) / unit
        assert g.F*max(c,d)*2<2**62
        return c,d,D
    def ub(g,k,p,pts,w,lst,outer=True):
        """upper bound of the weight in a unit square at any angle of cell (k,p) that contains lst; -1 if none contains lst"""
        g.cells+=1; c,d,D=g.frame(k,p,outer)
        if lst:
            L=np.array(lst,dtype=np.int64); lu=L[:,0]*c+L[:,1]*d; lv=-L[:,0]*d+L[:,1]*c
            u0,u1,v0,v1=int(lu.min()),int(lu.max()),int(lv.min()),int(lv.max())
            if u1-u0>D or v1-v0>D: return -1
        if len(pts)==0: return 0
        U=pts[:,0]*c+pts[:,1]*d; V=-pts[:,0]*d+pts[:,1]*c
        if lst:
            cl=np.concatenate([U[(U>=u1-D)&(U<=u0)],[u0]]); cb=np.concatenate([V[(V>=v1-D)&(V<=v0)],[v0]])
        else: cl=U; cb=V
        cl=np.unique(cl); cb=np.unique(cb)
        A=((U[None,:]>=cl[:,None])&(U[None,:]<=cl[:,None]+D)).astype(np.float64)*w[None,:]
        B=((V[None,:]>=cb[:,None])&(V[None,:]<=cb[:,None]+D)).astype(np.float64)
        return int((A@B.T).max())
    def maxw(g,pts,w,types,cnt,tot):
        """True iff proved: sum_t cnt_t * max weight(type t) < tot (or some type impossible)"""
        heaps=[]; lo=[]      # lo: weight really reached by some unit square (side exactly 1 at a centre angle); used only to choose what to refine
        for lst in types:
            h=[]; l=0
            for p in range(64):
                v=g.ub(6,p,pts,w,lst)
                if v>=0: heapq.heappush(h,(-v,6,p)); l=max(l,g.ub(6,p,pts,w,lst,False))
            if not h: return True
            heaps.append(h); lo.append(l)
        while True:
            S=sum(c*(-h[0][0]) for c,h in zip(cnt,heaps))
            if S<tot-SLACK: return True
            gap=[cnt[t]*(-heaps[t][0][0]-lo[t]) if heaps[t][0][1]<KMAX else 0 for t in range(len(heaps))]
            t=max(range(len(heaps)),key=lambda t:gap[t])
            if gap[t]<=0: return False
            v,k,p=heapq.heappop(heaps[t])
            for e in (0,1):
                x=g.ub(k+1,2*p+e,pts,w,types[t])
                if x>=0: heapq.heappush(heaps[t],(-x,k+1,2*p+e)); lo[t]=max(lo[t],g.ub(k+1,2*p+e,pts,w,types[t],False))
            if not heaps[t]: return True
    def empty(g,lst):
        """True iff proved: no unit square contains lst"""
        todo=[(5,p) for p in range(32)]; e=np.zeros((0,2),np.int64)
        while todo:
            k,p=todo.pop()
            if g.ub(k,p,e,None,lst)<0: continue
            if k>=KMAX: return False
            todo+=[(k+1,2*p),(k+1,2*p+1)]
        return True
class Fail(Exception): pass
class Tree:
    def __init__(T,d):
        T.n=d['n']; T.F=F=d['F']; T.g=Geo(F,d['s']); assert F%4==0 and F<=512
        V=[(i,j) for i in range(3) for j in range(3)]; root=[[tuple(v) for v in l] for l in d['root']]
        assert len(root)==T.n and sorted(v for l in root for v in l)==V
        for l in root: assert len(l)<=2 and (len(l)<2 or abs(l[0][0]-l[1][0])+abs(l[0][1]-l[1][1])==1)
        T.pairs=[l for l in root if len(l)==2]; h=F//2; T.lists=[[(a*h,b*h) for a,b in l] for l in root]; T.st=dict(weights=0,empty=0,steps=0)
    def pt(T,q):
        n1=T.F//2+1; assert type(q) is int and 0<=q<n1*n1; return (2*(q//n1),2*(q%n1))
    def emp(T,l):
        T.st['empty']+=1
        if not T.g.empty(l): raise Fail('not empty')
    def weights(T,sq,tab):
        F=T.F; pts=[]; w=[]
        for a,b in tab:
            assert type(a) is int and type(b) is int and 0<=a<(F+1)**2 and 0<=b<2**40; pts.append((a//(F+1),a%(F+1))); w.append(b)
        tot=sum(w); assert tot<2**50
        key=[tuple(sorted(set(l))) for l in sq]; ty=sorted(set(key)); T.st['weights']+=1
        if not T.g.maxw(np.array(pts,np.int64),np.array(w,np.float64),[list(t) for t in ty],[key.count(t) for t in ty],tot): raise Fail('weight table')
    def node(T,sq,t,chain=False):
        sq=[list(l) for l in sq]
        while True:
            kind=t[0]
            for q,i in t[1]:
                q=T.pt(q); assert 0<=i<T.n
                for j,l in enumerate(sq):
                    if j!=i: T.emp(l+[q])
                sq[i].append(q)
            if kind=='pt':
                q=T.pt(t[2])
                for l in sq: T.emp(l+[q])
                return None
            if kind=='lp': T.weights(sq,t[2]); return None
            if kind=='green' and chain: return sq
            if kind!='br': raise Fail('kind '+str(kind))
            q=T.pt(t[2]); kids={}; T.st['steps']+=1
            for i,sub in t[3]:
                assert 0<=i<T.n and i not in kids; kids[i]=sub
            key=[tuple(sorted(l)) for l in sq]; cont=None
            for j,l in enumerate(sq):
                if j in kids: continue
                if any(key[i]==key[j] for i in kids) and not chain: continue      # same list: same case after renaming
                T.emp(l+[q])
            for i,sub in kids.items():
                s2=[l+[q] if j==i else l for j,l in enumerate(sq)]
                if chain and sub[0] in('br','green'):
                    if cont is not None: raise Fail('two continuing children')
                    cont=(i,sub)
                else:
                    if T.node(s2,sub,False) is not None: raise Fail('open')
            if not chain: return None
            if cont is None: raise Fail('chain ends')
            sq[cont[0]].append(q); t=cont[1]
def canon(pairs):
    fs=[]
    for m in (0,1):
        for r in range(4):
            def f(p,m=m,r=r):
                x,y=p
                if m: x=2-x
                for _ in range(r): x,y=2-y,x
                return (x,y)
            fs.append(f)
    return min(tuple(sorted(tuple(sorted((f(a),f(b)))) for a,b in pairs)) for f in fs)
def classes(n):
    """all sets of 9-n to 4 disjoint edges of the 3x3 grid graph, up to the symmetries of the square"""
    from itertools import combinations
    V=[(i,j) for i in range(3) for j in range(3)]; E=[(a,b) for a in V for b in V if a<b and abs(a[0]-b[0])+abs(a[1]-b[1])==1]
    return {canon(c) for m in range(9-n,5) for c in combinations(E,m) if len({v for e in c for v in e})==2*m}
if __name__=='__main__':
    mode=sys.argv[1]
    if mode=='pattern':
        C=Tree(json.load(open(sys.argv[2]))); n=C.n; want=classes(n)-{canon(C.pairs)}; seen=set()
        for fn in sys.argv[3:]:
            d=json.load(open(fn)); T=Tree(d)
            if (T.n,T.g.s,T.F)!=(n,C.g.s,C.F) or T.g.s!=SIDE.get(n): print('FAIL',fn,'other number of tiles, side or grid'); sys.exit(1)
            try: r=T.node(T.lists,d['tree'])
            except Fail as e: print('FAIL',fn,e); sys.exit(1)
            seen.add(canon(T.pairs)); print('ok',fn.split('/')[-1],'n',T.n,'side',T.g.s,T.st,'cells',T.g.cells,flush=True)
        print('pattern classes refuted:',len(seen))
        for s in sorted(seen): print('  ',s)
        if seen!=want: print('FAIL: the classes refuted are not all classes except the one of the chain'); sys.exit(1)
        print('these are all',len(want)+1,'classes except the one of the chain')
    else:
        d=json.load(open(sys.argv[2])); T=Tree(d)
        try: L=T.node(T.lists,d['tree'],True)
        except Fail as e: print('FAIL',e); sys.exit(1)
        print('chain ok: n',T.n,'side',T.g.s,T.st,'cells',T.g.cells,'points in lists',sum(len(l) for l in L))
        json.dump([sorted(l) for l in L],open(sys.argv[3],'w')) if len(sys.argv)>3 else None
