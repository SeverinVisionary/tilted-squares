"""EXACT CHECKER for the chain (Proposition 4 of the paper).  Claim: if n unit squares (n=7, 8 or 3) cover [0,s0]^2, each of the nine grid points (corners) assigned to a square that
contains it as in the root, then (after the chain) square i contains every point of its final list.
Any side above 2 (n=7, 8) is accepted here; above s* the claim is empty.  check_patterns.py --chain ties the side to Proposition 3.
Step 'br': some square contains q; for every j other than the continuing one the branch 'q in square j' is refuted by a weight leaf, or
no unit square contains list_j+q.  usage: check_chain.py chain.json [leafcheck binary]"""
import sys,os,json,subprocess
sys.path.insert(0,os.path.dirname(os.path.abspath(__file__)))
from wellformed import chain_ok,file_ok,side_ok
from fractions import Fraction as Q
from concurrent.futures import ThreadPoolExecutor
class Bad(Exception): pass
def leaf(exe,F,s0,wts,lists):
    ty={}; 
    for l in lists: k=tuple(sorted(set(l))); ty[k]=ty.get(k,0)+1
    inp=['%d %d %d %d'%(F,s0.numerator,s0.denominator,len(wts))]+['%d %d %d'%(x//(F+1),x%(F+1),w) for x,w in wts]+[str(len(ty))]
    for l,c in ty.items(): inp.append('%d %d '%(c,len(l))+' '.join('%d %d'%p for p in l))
    r=subprocess.run([exe],input='\n'.join(inp)+'\n',capture_output=True,text=True); return r.returncode==0 and r.stdout.startswith('OK'),r.stdout.strip()
def main(fn,exe='./leafcheck',side=None,verbose=True):
    d=json.load(open(fn))
    if not file_ok(d,True) or (d['tree'][0]=='br' and not chain_ok(d)) or not side_ok(side or d['s']): raise Bad('malformed input')
    F=d['F']; s0=Q(str(side or d['s'])); n1=F//2+1
    n=d['n']; g=range(3) if n in(7,8) else (0,2)                  # grid points: nine for n=7 (side>2), the corners for n=3 (side>1)
    if F%4 or not s0>(2 if n in(7,8) else 1) or n not in(3,7,8) or len(d['root'])!=n or sorted(tuple(v) for l in d['root'] for v in l)!=[(i,j) for i in g for j in g]: raise Bad('header')
    h=F//2; lists=[[(a*h,b*h) for a,b in l] for l in d['root']]; t=d['tree']; jobs=[]; steps=0; pt=lambda q:(2*(q//n1),2*(q%n1))
    if t[0]=='lp' and not t[1]: jobs.append((0,-1,'weights',t[2],lists)); t=['green']; print('root leaf: the whole pattern is refuted')
    if t[0]=='pt':                                             # squares forced to take points one after another, then a point nobody can take
        for q_,i in t[1]:
            q=pt(q_); jobs+=[(0,j,'empty',[[q[0]*(F+1)+q[1],1]],[lists[j]+[q]]) for j in range(n) if j!=i]; lists[i].append(q)
        q=pt(t[2]); jobs+=[(0,j,'empty',[[q[0]*(F+1)+q[1],1]],[lists[j]+[q]]) for j in range(n)]; t=['green']; print('root point leaf: the whole pattern is refuted')
    while t[0]!='green':
        if t[0]!='br' or t[1]: raise Bad('kind')
        q=pt(t[2]); kids=t[3]; go=[k for k in kids if k[1][0] in('br','green')]; steps+=1
        if len(go)!=1 or not all(0<=k[0]<n for k in kids) or not(0<=q[0]<=F and 0<=q[1]<=F) or len({k[0] for k in kids})!=len(kids): raise Bad('step shape')
        m=go[0][0]; kd={k[0]:k[1] for k in kids}
        for j in range(n):
            if j==m: continue
            L=[l+[q] if i==j else list(l) for i,l in enumerate(lists)]
            if j in kd:
                k=kd[j]
                if k[0]!='lp' or k[1]: raise Bad('leaf kind')
                jobs.append((steps,j,'weights',k[2],L))
            else: jobs.append((steps,j,'empty',[[q[0]*(F+1)+q[1],1]],[L[j]]))   # weight 1 on q itself: the leaf passes only if no square contains the list
        lists[m].append(q); t=go[0][1]
    def run(x):
        ok,o=leaf(exe,F,s0,x[3],x[4]); return x,ok and (x[2]=='weights' or 'impossible' in o),o
    cnt={'weights':0,'empty':0}; mm=1.
    with ThreadPoolExecutor(4) as ex:
        for x,ok,o in ex.map(run,jobs):
            if not ok: raise Bad('step %d square %d %s: %s'%(x[0],x[1],x[2],o))
            cnt[x[2]]+=1; mm=min(mm,float(o.split()[2]) if 'margin' in o else 1.)
    print('CHAIN PROVED at side %s: %d steps, %d branches refuted by weights (least margin %.2e), %d geometrically impossible'%(s0,steps,cnt['weights'],mm,cnt['empty'])); return lists
if __name__=='__main__':
    try: main(sys.argv[1],*(sys.argv[2:3] or ['./leafcheck']),side=sys.argv[3] if len(sys.argv)>3 else None)
    except Bad as e: print('REJECTED:',e); sys.exit(1)
