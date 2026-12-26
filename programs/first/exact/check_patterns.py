"""Proposition 3 of the paper.  Front end for ../src/check_cert.py, which is unsafe on malformed files: every file must pass wellformed.file_ok first.
usage: check_patterns.py n s file...                          all patterns at side s, or a smaller side named in the file
       check_patterns.py --chain chain.json local.json file... every pattern except the root of the chain, at the SAME side and F
       as the chain, and the local file has the same side and F.   Needs EXACT = compiled ../src/exact.cpp"""
import sys,os,json,gzip
H=os.path.dirname(os.path.abspath(__file__)); sys.path[:0]=[H,H+'/../src']; import check_cert as c
from wellformed import file_ok,chain_ok,side_ok
from fractions import Fraction as Q
Bad=c.Bad; SIDES={7:Q('2.207'),8:Q('2.414')}                    # s0 for n=7 and n=8
def load(f):
    with (gzip.open if f.endswith('.gz') else open)(f,'rt') as h: return json.load(h)
def checked(n,s,files,verbose=True):
    """the pattern classes left after the input checks and check_cert.py"""
    if not side_ok(s) or not files: raise Bad('side or files')
    for f in files:
        d=load(f)
        if not file_ok(d) or d['n']!=n: raise Bad('malformed input '+os.path.basename(f))
    return c.main(n,Q(str(s)),files,verbose)
def for_chain(chain,local,files):
    """all patterns but one, tied to the chain file and the search file"""
    ch=load(chain); lo=load(local)
    if not chain_ok(ch) or ch['n'] not in SIDES: raise Bad('malformed chain file')
    n=ch['n']; SIDE=SIDES[n]
    if Q(str(ch['s']))!=SIDE: raise Bad('chain is not at the side s0')
    if lo.get('problem',7)!=n or type(lo.get('F')) is not int or lo['F']!=ch['F'] or not side_ok(lo.get('s0')) or Q(str(lo['s0']))!=SIDE: raise Bad('local file does not match the chain')
    for f in files:
        d=load(f)
        if not file_ok(d): raise Bad('malformed input '+os.path.basename(f))
        if d['F']!=ch['F'] or Q(str(d['s']))!=SIDE: raise Bad('side or F differs from the chain: '+os.path.basename(f))
    need=checked(n,SIDE,files,False); P=[[tuple(v) for v in l] for l in ch['root'] if len(l)==2]
    key=min(tuple(sorted(tuple(sorted(map(g,e))) for e in P)) for g in c.orbits(n)[1])
    if need!={key}: raise Bad('patterns left: %s'%need)
    print('all pattern classes refuted at side %s, F=%d, except'%(SIDE,ch['F']),need,'= the root of the chain'); return True
if __name__=='__main__':
    try:
        if sys.argv[1]=='--chain': for_chain(sys.argv[2],sys.argv[3],sorted(sys.argv[4:]))
        else:
            n=int(sys.argv[1]); need=checked(n,sys.argv[2],sys.argv[3:])
            print('PROVED: %d unit squares cannot cover side %s'%(n,sys.argv[2]) if not need else 'INCOMPLETE: %d pattern classes missing'%len(need))
    except Bad as e: print('REJECTED:',e); sys.exit(1)
