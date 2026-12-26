"""Exact checker: verifies that saved trees prove 'n unit squares cannot cover [0,s]^2' (2 < s rational).
All geometry in integers (exact.cpp).  usage: check_cert.py n s file...   (s as a decimal or fraction)
Logic re-derived here: s>2 makes nonadjacent grid vertices (spacing s/2) more than sqrt2 apart, so a unit square holds
at most two of the nine, adjacent ones; hence any assignment is a matching with j edges using 9-j<=n squares.
Files may certify a side s' <= s: shrinking a cover of side s by s'/s puts each square inside a unit square holding the
images of the same assigned points, so a pattern impossible at s' is impossible at s."""
import sys, json, ctypes, os, itertools
from fractions import Fraction as Fr
lib=ctypes.CDLL(os.environ.get('EXACT','./exact.so')); I=ctypes.c_int64
class Bad(Exception): pass
class Chk:
    def __init__(c,s,F): c.s=Fr(s); c.F=F; c.calls=0; c.leaf=0; c.nodes=0; c.minmargin=1.
    def cell(c,pts,w,types,k,p,outer):
        off=[0]
        for t in types: off.append(off[-1]+len(t))
        fl=[x for t in types for q in t for x in q]; res=(I*len(types))(); c.calls+=1
        e=lib.cellmax(len(w),(I*(2*len(w)+1))(*[x for q in pts for x in q]),(I*(len(w)+1))(*w),c.F,I(c.s.numerator),I(c.s.denominator),k,I(p),outer,len(types),(ctypes.c_int*len(off))(*off),(I*(len(fl)+1))(*fl),res)
        if e: raise Bad('range'); 
        return list(res)
    def empty(c,lst,kmax=13):
        """exactly: no unit square contains all points of lst"""
        todo=[(5,p) for p in range(32)]
        while todo:
            k,p=todo.pop()
            if c.cell([],[],[lst],k,p,1)[0]<0: continue
            if k==kmax: return False
            todo+=[(k+1,2*p),(k+1,2*p+1)]
        return True
    def leafok(c,pts,w,types,cnt,kmax=13):
        tot=sum(w); T=range(len(types)); done=[0]*len(types); cells=[(7,p) for p in range(128)]
        if min(w)<0: return False
        while cells:
            v=[c.cell(pts,w,types,k,p,1) for k,p in cells]; M=[max(done[t],max(x[t] for x in v)) for t in T]
            S=sum(cnt[t]*M[t] for t in T)
            if S<tot: c.minmargin=min(c.minmargin,1-S/tot); return True
            if cells[0][0]>=kmax: return False
            m=[c.cell(pts,w,types,k,p,0) for k,p in cells]; lo=[max(done[t],max(x[t] for x in m)) for t in T]
            if sum(cnt[t]*lo[t] for t in T)>=tot: return False
            nx=[]
            for x,(k,p) in zip(v,cells):
                if any(x[t]>lo[t] for t in T): nx+=[(k+1,2*p),(k+1,2*p+1)]
                else: done=[max(done[t],x[t]) for t in T]
            cells=nx
        return sum(cnt[t]*done[t] for t in T)<tot
    def node(c,sq,tree):
        c.nodes+=1; sq=[list(l) for l in sq]; n1=c.F//2+1; pt=lambda q:(2*(q//n1),2*(q%n1)); kind=tree[0]
        if kind=='open': raise Bad('open node')
        for q,i in tree[1]:
            for j,l in enumerate(sq):
                if j!=i and not c.empty(l+[pt(q)]): raise Bad('forced step not forced')
            sq[i]=sq[i]+[pt(q)]
        if kind=='pt':
            if not all(c.empty(l+[pt(tree[2])]) for l in sq): raise Bad('point leaf')
            c.leaf+=1; return
        if kind=='lp':
            pts=[(a//(c.F+1),a%(c.F+1)) for a,_ in tree[2]]; w=[b for _,b in tree[2]]; key=[tuple(sorted(l)) for l in sq]; ty=sorted(set(key))
            if not c.leafok(pts,w,[list(t) for t in ty],[key.count(t) for t in ty]): raise Bad('weight leaf')
            c.leaf+=1; return
        if kind!='br': raise Bad('kind')
        q=pt(tree[2]); kids=dict((i,t) for i,t in tree[3]); key=[tuple(sorted(l)) for l in sq]
        for j,l in enumerate(sq):
            if j in kids or any(key[i]==key[j] for i in kids): continue                    # identical squares are interchangeable
            if not c.empty(l+[q]): raise Bad('missing child')
        for i,t in kids.items(): c.node([l+[q] if j==i else l for j,l in enumerate(sq)],t)
def orbits(n):
    V=[(i,j) for i in range(3) for j in range(3)]; E=[(a,b) for a,b in itertools.combinations(V,2) if abs(a[0]-b[0])+abs(a[1]-b[1])==1]
    G=[lambda p:p]; r=lambda p:(p[1],2-p[0]); m=lambda p:(p[0],2-p[1]); fs=[]
    for f in(0,1):
        for k in range(4):
            def g(p,f=f,k=k):
                if f: p=m(p)
                for _ in range(k): p=r(p)
                return p
            fs.append(g)
    res=set()
    for j in range(5):
        if 9-j<=n:
            for M in itertools.combinations(E,j):
                if len({v for e in M for v in e})==2*j: res.add(min(tuple(sorted(tuple(sorted(map(g,e))) for e in M)) for g in fs))
    return res,fs
def main(n,s,files,verbose=True):
    if not Fr(2)<Fr(s): raise Bad('s<=2')
    need,fs=orbits(n); V=[(i,j) for i in range(3) for j in range(3)]
    for f in files:
        d=json.load(open(f)); F=d['F']; root=[[tuple(v) for v in l] for l in d['root']]
        if d['n']!=n or len(root)!=n or F%4 or not Fr(2)<Fr(str(d['s']))<=Fr(s): raise Bad('header')
        if sorted(v for l in root for v in l)!=V: raise Bad('root is not an assignment')
        P=[l for l in root if len(l)==2]; key=min(tuple(sorted(tuple(sorted(map(g,e))) for e in P)) for g in fs)
        c=Chk(Fr(str(d['s'])),F); h=F//2; c.node([[(a*h,b*h) for a,b in l] for l in root],d['tree']); need.discard(key)
        if verbose: print('ok',os.path.basename(f),'side',d['s'],'nodes',c.nodes,'leaves',c.leaf,'cells',c.calls,'min margin %.2e'%c.minmargin,flush=True)
    return need
if __name__=='__main__':
    n=int(sys.argv[1])
    try:
        need=main(n,Fr(sys.argv[2]),sys.argv[3:])
        print('PROVED: %d unit squares cannot cover side %s'%(n,sys.argv[2]) if not need else 'INCOMPLETE: %d pattern classes missing'%len(need))
    except Bad as e: print('REJECTED:',e); sys.exit(1)
