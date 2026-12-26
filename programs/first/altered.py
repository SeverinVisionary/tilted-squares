"""Alters one thing at a time in copies of the certificates and asks the checkers; every altered file has to be REJECTED, the unaltered one accepted.
(An altered certificate may still be a valid proof: a larger weight does no harm at a point that only one tile can reach.  So the weight
changed here belongs to a point near the middle, where several tiles compete.)"""
import sys, os, json, gzip, copy, subprocess
B = sys.argv[1]; H = os.path.dirname(os.path.abspath(__file__)); C = os.path.join(H, "..", "certs"); X = os.path.join(H, "exact"); bad = 0
def run(*a): r = subprocess.run([sys.executable, os.path.join(X, a[0]), *a[1:]], capture_output=True, text=True); return r.returncode, (r.stdout + r.stderr).strip().split("\n")[-1]
def ask(what, args, accept=False):
    global bad
    code, last = run(*args); ok = (code == 0) if accept else (code != 0 and last.startswith("REJECTED")); bad += not ok; print("ok  " if ok else "FAIL", what, "->", last[:150], flush=True)
def put(name, d):
    f = os.path.join(B, name); g = gzip.open(f, "wt") if f.endswith(".gz") else open(f, "w"); json.dump(d, g); g.close(); return f
def steps(t):                                              # the branches of a chain from the top
    while t[0] == "br": yield t; t = next(k[1] for k in t[3] if k[1][0] in ("br", "green"))
for n in sys.argv[2:]:
    chain = os.path.join(C, n, "chain.json"); ch = json.load(open(chain)); leaf = os.path.join(B, "leafcheck"); F = {"seven": 0, "eight": 1}[n]
    ask(f"{n}: chain as it is", ("check_chain.py", chain, leaf), True)
    d = copy.deepcopy(ch); s = next(s for s in steps(d["tree"]) if any(k[1][0] == "lp" for k in s[3])); w = next(k for k in s[3] if k[1][0] == "lp")[1][2]; i = min(range(len(w)), key=lambda i: (w[i][0] // 49 - 24)**2 + (w[i][0] % 49 - 24)**2); w[i][1] = 1000 * max(v for _, v in w)
    ask(f"{n}: the weight nearest to the middle far too large", ("check_chain.py", put(f"{n}_weight.json", d), leaf))
    d = copy.deepcopy(ch); s = next(s for s in steps(d["tree"]) if any(k[1][0] == "lp" for k in s[3])); s[3].remove(next(k for k in s[3] if k[1][0] == "lp"))
    ask(f"{n}: one branch missing", ("check_chain.py", put(f"{n}_branch.json", d), leaf))
    d = copy.deepcopy(ch); s = list(steps(d["tree"]))[40]; k = next(k for k in s[3] if k[1][0] == "br"); other = next(j for j in range(d["n"]) if j not in [x[0] for x in s[3]]); k[0] = other
    ask(f"{n}: a forced point given to another tile", ("check_chain.py", put(f"{n}_tile.json", d), leaf))
    loc = os.path.join(C, n, "local.json.gz")
    ask(f"{n}: search with sides from 0.000000001 below the optimum", ("check_local.py", chain, loc, "2", "-1100"))
    d = json.load(gzip.open(loc)); t = d["tree"]
    while "kids" in t: t = t["kids"][0]
    r = next(r for r in t["r"] if r[0] in ("round", "empty")); m = r[1][0][3] if r[0] == "round" else r[1]; m[0][1] *= 3
    ask(f"{n}: one multiplier of the search three times as large", ("check_local.py", chain, put(f"{n}_local.json.gz", d), "2"))
    p = sorted(os.listdir(os.path.join(C, n, "patterns"))); f = [os.path.join(C, n, "patterns", x) for x in p]
    ask(f"{n}: one excluded pattern missing", ("check_patterns.py", "--chain", chain, loc, *f[1:]))
print(sys.argv[2], "tiles:", "ALL ALTERED CERTIFICATES REJECTED" if not bad else f"{bad} TESTS FAILED"); sys.exit(bool(bad))
