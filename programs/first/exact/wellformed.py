"""Input checks shared by the exact checks.  They only reject files; they prove nothing.  Integers are integers, sides and F fit the 64-bit
evaluators, every point lies in the container, every square index exists, a square is assigned at most two adjacent grid points, weights cannot overflow."""
from fractions import Fraction
def ints(x):
    """every number inside x is a genuine int (no float, no bool); strings are left alone (labels of the local file)"""
    if isinstance(x,(list,tuple)): return all(ints(y) for y in x)
    return type(x) is int or isinstance(x,str)
def index(x,n): return type(x) is int and 0<=x<n
def side_ok(s):
    """a decimal or fraction whose numerator and denominator fit the C evaluators (larger ones would wrap round silently)"""
    if type(s) not in(int,float,str,Fraction): return False
    try: q=Fraction(str(s))
    except (ValueError,ZeroDivisionError,OverflowError): return False
    return 0<q.numerator<2**31 and q.denominator<2**31
def grid_ok(F): return type(F) is int and 4<=F<=512 and F%4==0                     # 512: limit of exact.cpp
def root_ok(root,n):
    """one list per square; at most two grid points each, two only if they are neighbours; n=7: nine points, n=3: the corners"""
    st,g=(1,range(3)) if n!=3 else (2,(0,2))
    return isinstance(root,list) and len(root)==n and all(isinstance(l,list) and all(isinstance(v,list) and len(v)==2 and all(type(x) is int for x in v) for v in l) for l in root) and sorted(tuple(v) for l in root for v in l)==[(i,j) for i in g for j in g] and all(len(l)<2 or (len(l)==2 and abs(l[0][0]-l[1][0])+abs(l[0][1]-l[1][1])==st) for l in root)
def weights_ok(w,F):
    """[[index of a lattice point of the container, weight >= 0], ...], not empty"""
    return isinstance(w,list) and len(w)>0 and all(isinstance(x,list) and len(x)==2 and index(x[0],(F+1)**2) and index(x[1],2**50) for x in w) and sum(x[1] for x in w)<2**50
SHAPE={'lp':3,'pt':3,'br':4,'green':2}
def tree_ok(t,F,n,green):
    """tree of the older format for n squares on the lattice with F steps: points of branching, forced steps and point leaves have an index below
    (F/2+1)^2, squares an index below n, a branch names each square at most once.  green: whether the leaf kind 'green' (chain only) is allowed"""
    todo=[t]; q=lambda x: index(x,(F//2+1)**2)
    while todo:
        t=todo.pop()
        if not isinstance(t,list) or not t or type(t[0]) is not str or SHAPE.get(t[0])!=len(t) or (t[0]=='green' and not green): return False
        if not isinstance(t[1],list) or not all(isinstance(x,list) and len(x)==2 and q(x[0]) and index(x[1],n) for x in t[1]): return False
        if t[0]=='lp' and not weights_ok(t[2],F): return False
        if t[0] in('pt','br') and not q(t[2]): return False
        if t[0]=='br':
            k=t[3]
            if not isinstance(k,list) or not all(isinstance(x,list) and len(x)==2 and index(x[0],n) for x in k) or len({x[0] for x in k})!=len(k): return False
            todo+=[x[1] for x in k]
    return True
def file_ok(d,green=False):
    """header, root and tree of one pattern or chain file"""
    return isinstance(d,dict) and type(d.get('n')) is int and 3<=d['n']<=8 and grid_ok(d.get('F')) and side_ok(d.get('s')) and root_ok(d.get('root'),d['n']) and tree_ok(d.get('tree'),d['F'],d['n'],green)
def chain_ok(d):
    """a chain file: as above, and on the way down exactly one child of each branch is not a refuted leaf"""
    if not file_ok(d,True): return False
    t=d['tree']
    while t[0]=='br':
        go=[k[1] for k in t[3] if k[1][0] in('br','green')]
        if t[1] or len(go)!=1: return False
        t=go[0]
    return True
