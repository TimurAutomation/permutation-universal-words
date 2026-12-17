"""Min-three central cut certificate; exact remaining length profiles.
Reuses the frozen previous two independent capacity predicates/partition orders.
"""
import copy, hashlib, importlib.util, itertools, json, sys
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-cut-certificate.py"
PIN="748fa4b44eac782f7940967b9349eddce5a0d2c0d579dd0bcfeaf094a6bd1c23"
if hashlib.sha256(PRE.read_bytes()).hexdigest()!=PIN:raise ValueError("base certificate changed")
spec=importlib.util.spec_from_file_location("uw_base",PRE)
B=importlib.util.module_from_spec(spec);spec.loader.exec_module(B)
orig1,orig2=B.candidate,B.candidates2
B.candidate=lambda p,q:[v for v in orig1(p,q) if v[0]>=3]
B.candidates2=lambda p,q:[v for v in orig2(p,q) if v[0]>=3]
def profiles():
    rows=[]
    for a,b in itertools.product(range(37,41),repeat=2):
        if (a<=38 and b<=39) or (b<=38 and a<=39):continue
        for c in range(a-15,26):
            for d in range(b-15,26):
                g=(c-10,a-c,93-a-b,b-d,d-10)
                if all(0<=v<=19 for v in g):rows.append((a,b,c,d))
    remain=[v for v in rows if min(v[:2])>=39]
    canonical=sorted({min(v,(v[1],v[0],v[3],v[2])) for v in remain})
    if (len(rows),len(remain),len(canonical))!=(23,9,6):raise ValueError("profile coverage")
    return canonical
def remaining_pairs():
    result=[]
    for p,q in ((39,39),(39,40),(40,40)):
        left=B.candidate(p,q);right=B.candidate(q,p)
        if left!=B.candidates2(p,q) or right!=B.candidates2(q,p):raise ValueError("partition disagreement")
        pairs=[(u,v) for u in left for v in right if not B.bad(u)&B.reversed_bad(v)]
        # Independent direct predicate: explicit masks, no bitset or cached predicate.
        check=[]
        for u in left:
            for v in right:
                if all(B.c2([u[i] for i in S]) or B.c2([v[i] for i in range(10) if i not in S]) for S in B.SUB):
                    check.append((u,v))
        if check!=pairs:raise ValueError("pair disagreement")
        result.append(dict(p=p,q=q,pairs=pairs,count=len(pairs)))
    return result
def main():
    mode,filename=sys.argv[1:];path=Path(filename)
    if mode=="generate":
        obj=dict(schema="uw11-min-three-cut-v1",base_sha256=PIN,case=B.build(38,40),remaining=remaining_pairs())
        with path.open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
        print(hashlib.sha256(path.read_bytes()).hexdigest())
    elif mode=="verify":
        obj=json.loads(path.read_text(encoding="utf-8"))
        if obj["schema"]!="uw11-min-three-cut-v1" or obj["base_sha256"]!=PIN or (obj["case"]["p"],obj["case"]["q"])!=(38,40):raise ValueError("scope")
        cut=B.verify_case(obj["case"])
        for kind in ("mask","vector","row"):
            case=copy.deepcopy(obj["case"])
            if kind=="mask":case["masks"][0][0]=0
            elif kind=="vector":case["left"].pop()
            else:case["masks"].pop()
            try:B.verify_case(case)
            except ValueError:pass
            else:raise ValueError("tamper accepted "+kind)
        rs=remaining_pairs()
        if json.loads(json.dumps(rs))!=obj["remaining"]:raise ValueError("remaining pair catalogue")
        if not all(r["count"]>0 for r in rs):raise ValueError("boundary positive count controls")
        print(json.dumps(dict(status="PASS",cut=cut,negative_controls=3,boundary_count_survivors=[(r["p"],r["q"],r["count"]) for r in rs],remaining_profiles=profiles(),source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest()),indent=2))
    else:raise ValueError(mode)
if __name__=="__main__":main()
