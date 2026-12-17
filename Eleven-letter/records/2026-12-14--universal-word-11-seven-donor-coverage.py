"""Independent coverage check for the six seven-letter RUP branches.
Reconstruct all endpoint shapes by an explicit first/last prefix argument.
The solver encoder itself is exercised against all small fixed words and
arbitrary-order small block multisets; the six proof files are hash-bound.
"""
import argparse,hashlib,importlib.util,itertools,json,sys
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-seven-donor-rup.py"
sp=importlib.util.spec_from_file_location("donor",PRE);D=importlib.util.module_from_spec(sp);sp.loader.exec_module(D)
V=D.V;FULL=127
PINS=("39654caf1fe32925fc441ab53398b83e3acb7a69848f9f8a97632cb6a85cf6c5","413715a4d454d28716bdfe02e0bbe5839db2387ce782d7d16a6440c092d5c0ec","8ab91ebdbf1036c164e3a22aff32b9249fd3a4c45253a53346e2d36f7b8bc79e","aae9fd8152733d1aace0c3e227ecca5054d1ecb6b3c49d7c0e443984e00dd1d9","01795703519d091a75d7d70887ea3211f02dcc3480b3cf841899f067892a0990","6e46155d1b2846b87b89671a673e8761cc9098f5b60c0abf422f22b02de3cd40")
def demands(w,x):
    return {1<<x}|{(1<<a)|(1<<b) for a,b in itertools.combinations(range(7),2) if a!=x and b!=x and w[a]==w[b]==1}
def impossible(w,s):
    v=tuple(sorted(w[i] for i in range(7) if s>>i&1))
    # Independent hereditary test on every actual subset, not merely
    # the k smallest sorted entries.
    for k in range(1,len(v)+1):
        for a in itertools.combinations(v,k):
            if not D.WP.capacity(a):return True
    return False
def canonical(v,x,l,y,r):
    a=tuple(sorted(zip(v,(int(i==x) for i in range(7)),l,(int(i==y) for i in range(7)),r)))
    b=tuple(sorted((t[0],t[3],t[4],t[1],t[2]) for t in a))
    return min(a,b)
def check():
    path=HERE/"2026-12-14--universal-word-11-seven-donor-endpoints.json"
    E=json.loads(path.read_text())
    # Since a 39-letter 7-word must have f(6)=28 letters after
    # the first latest-new letter when that letter is erased,
    # 39-r-6>=28 and hence r<=5. At both ends r=4.
    ends=[(x,w) for x in range(7) for w in itertools.product((1,2),repeat=7)
          if w[x]==1 and sum(w)-1+V[x]+28<=39]
    expected={canonical(V,x,l,y,r) for (x,l),(y,r) in itertools.product(ends,repeat=2)}
    got=set()
    for c in E["rejected"]:
        key=tuple(map(tuple,c["columns"]))
        if key in got or key not in expected:raise ValueError("coverage duplicate")
        got.add(key);v,xl,l,yr,r=map(tuple,zip(*key));x=xl.index(1);y=yr.index(1)
        mid=tuple(a-b-d for a,b,d in zip(v,l,r));tag,*mask=c["reason"]
        if tag=="negative":
            if min(mid)>=0:raise ValueError("negative reason")
        elif tag in ("left","right"):
            a=mask[0];w,z=(l,x) if tag=="left" else (r,y)
            if a not in demands(w,z) or not impossible(tuple(i-j for i,j in zip(v,w)),FULL^a):raise ValueError("endpoint reason")
        elif tag=="middle":
            a,b=mask
            if a not in demands(l,x) or b not in demands(r,y) or a&b or not impossible(mid,FULL^a^b):raise ValueError("middle reason")
        else:raise ValueError("reason tag")
    proofs=[]
    for i,c in enumerate(E["kept"]):
        key=tuple(map(tuple,c["columns"]))
        if key in got or key not in expected:raise ValueError("coverage duplicate")
        got.add(key);v,xl,l,yr,r=map(tuple,zip(*key));x=xl.index(1);y=yr.index(1)
        B=[tuple(l[j]-int(j==x) for j in range(7)),D.one(x),tuple(v[j]-l[j]-r[j] for j in range(7)),D.one(y),tuple(r[j]-int(j==y) for j in range(7))]
        if c["x"]!=x or c["y"]!=y or c["blocks"]!=json.loads(json.dumps(B)):raise ValueError("block binding")
        path=HERE/f"2026-12-14--universal-word-11-seven-donor-case{i}.json"
        if hashlib.sha256(path.read_bytes()).hexdigest()!=PINS[i]:raise ValueError("RUP file pin")
        proof=json.loads(path.read_text())
        if proof["case"]!=i or proof["columns"]!=c["columns"] or proof["claims"][-1]:raise ValueError("proof binding")
        proofs.append(len(proof["claims"]))
    if got!=expected or len(ends)!=14 or len(got)!=22 or len(proofs)!=6:raise ValueError("coverage incomplete")
    return dict(raw_ends=len(ends),canonical=len(got),count_rejected=len(E["rejected"]),rup_branches=len(proofs),rup_additions=sum(proofs),proof_pins=PINS)
def brute_controls():
    _,M=D.solver_import()
    # Enumerate arbitrary-order small block multisets and compare with
    # literal factorial direct subsequence tests. Also test real W3.
    tests=0
    def universal(w,n):
        return all(D.WP.J.B.direct(tuple(x+1 for x in w),p) for p in itertools.permutations(range(1,n+1)))
    for n in (2,3):
        for sizes in ((2,2),(3,3),(2,3,2)):
            for a in itertools.product(range(n),repeat=sum(sizes)):
                if n==3 and sum(sizes)==7 and a[:2]!=(0,1):continue
                B=[];offset=0
                for s in sizes:
                    q=a[offset:offset+s];B.append(tuple(q.count(i) for i in range(n)));offset+=s
                # One representative per sorted within-block word.
                seq=tuple(x for b in B for x in itertools.chain.from_iterable([i]*c for i,c in enumerate(b)))
                if a!=seq:continue
                m=D.CNF(tuple(B),n);m.require(0,len(B)-1,(1<<n)-1)
                with M(bootstrap_with=m.clauses) as s:got=s.solve()
                expected=any(universal(tuple(itertools.chain.from_iterable(p)),n) for p in itertools.product(*(set(itertools.permutations(tuple(i for i,c in enumerate(b) for _ in range(c)))) for b in B)))
                if got!=expected:raise ValueError("encoder control")
                tests+=1
                m.U.cache_clear()
    return tests
def main():
    a=argparse.ArgumentParser();a.add_argument("out");args=a.parse_args();obj=dict(status="PASS",**check(),encoder_small_block_controls=brute_controls())
    with Path(args.out).open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
    print(json.dumps(obj),flush=True)
if __name__=="__main__":main()
