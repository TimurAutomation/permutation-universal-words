"""Exact nine-letter cut certificate and two-pivot position replay.
The frozen prior capacity implementation is imported with an exact SHA and
its alphabet parameter set to nine before any cached computation.
"""
import copy, hashlib, importlib.util, itertools, json, sys
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-cut-certificate.py"
PIN="748fa4b44eac782f7940967b9349eddce5a0d2c0d579dd0bcfeaf094a6bd1c23"
if hashlib.sha256(PRE.read_bytes()).hexdigest()!=PIN:raise ValueError("base certificate source changed")
spec=importlib.util.spec_from_file_location("uw_base",PRE)
B=importlib.util.module_from_spec(spec);spec.loader.exec_module(B)
B.M=9;B.FULL=511
B.SUB=tuple(tuple(i for i in range(9) if mask>>i&1) for mask in range(512))
BUDGET=(23,38)
def length_profiles():
    for e in range(5,11):
        dm={5:22,9:24,10:25}.get(e,23)
        for a,b in itertools.product(range(37,41),repeat=2):
            if (a<=38 and b<=39) or (b<=38 and a<=39):continue
            for c in range(a-15,26):
                for d in range(b-15,dm+1):
                    gaps=(c-10,a-c,93-a-b,b-d,d-e)
                    if all(0<=g<=19 for g in gaps):
                        yield e,a,b,c,d
def positions(profile):
    e,a,b,c,d=profile
    return (11,c+2,a+3,97-b,98-d,99-e)
def pair_windows(x,y):
    # For each x, earliest subsequent y; omit dominated windows
    # (same y means the latest x is always at least as good).
    out=[]
    for a in x:
        b=next((v for v in y if v>a),None)
        if b is not None:
            if out and out[-1][1]==b:out[-1]=(a,b)
            else:out.append((a,b))
    return out
def prefix(a,x,y):return a-1-sum(v<a for v in x+y)
def suffix(b,x,y):return 99-b-sum(v>b for v in x+y)
def covered(p,q):
    return p<=23 and q<=38 or p<=38 and q<=23
def distinct_replay():
    pr=[p for p in length_profiles() if p[0]!=10]
    records=[];collision=outer=inner=0
    for px,py in itertools.product(pr,repeat=2):
        x=positions(px);y=tuple(100-v for v in reversed(positions(py)))
        if set(x)&set(y):collision+=1;continue
        windows=pair_windows(x,y)
        if not windows:raise ValueError("unexpected empty pair windows")
        if suffix(windows[0][1],x,y)<66 or prefix(windows[-1][0],x,y)<66:
            outer+=1;continue
        cuts=[(prefix(a,x,y),suffix(d,x,y)) for (a,b),(c,d) in zip(windows,windows[1:])]
        if not any(covered(*c) for c in cuts):raise ValueError(("uncovered distinct case",px,py,cuts))
        inner+=1;records.append(dict(x_profile=px,y_reverse_profile=py,x_positions=x,y_positions=y,cuts=cuts))
    if collision+outer+inner!=len(pr)**2:raise ValueError("coverage")
    return dict(profiles=len(pr),ordered_pairs=len(pr)**2,position_collisions=collision,outer_universality_failures=outer,composite_cut_failures=inner,cut_cases=records)
def second_six_replay():
    # If a distinct six-copy letter is not latest-first from either end,
    # its outer distinct-letter blocks have <=9 positions each. Both first
    # internal prefix and last internal suffix have <=24; the no-(24,53)
    # and no-(38,39) ten-letter certificates then force a=b=39,c=d=24.
    # This forces p=e=9, as <=8 gives c or d<=23. The positions are exact.
    y=(10,26,42,58,74,90)
    rows=[]
    for px in length_profiles():
        if px[0]!=10:continue
        x=positions(px)
        if set(x)&set(y):rows.append((px,"collision"));continue
        windows=pair_windows(x,y)
        s=suffix(windows[0][1],x,y)
        if s>=66:raise ValueError(("second six not excluded",px,s))
        rows.append((px,s))
    return dict(y_positions=y,cases=rows)
def positive_control():
    # Davies Lemma 7(b): real complementary cut, not merely a count survivor.
    P=tuple(map(int,"80123456788"));Q=tuple(map(int,"817562340835716428036574182356740814372568047135286"))
    def U(w,s):
        if not s:return True
        label={a:i+1 for i,a in enumerate(s)}
        return bool(B.earliest_start(tuple(label[a] for a in w if a in label),len(s)))
    for S in B.SUB:
        T=tuple(a for a in range(9) if a not in S)
        if not U(P,S) and not U(Q,T):raise ValueError("actual positive cut")
    u=tuple(sorted(P.count(a) for a in range(9)));v=tuple(sorted(Q.count(a) for a in range(9)))
    if B.bad(u)&B.reversed_bad(v):raise ValueError("actual positive counts")
    # Positive window control: repeated y endpoints dominated by latest x.
    if pair_windows((1,2,5),(3,4,6))!=[(2,3),(5,6)]:raise ValueError("window dominance")
def main():
    mode,filename=sys.argv[1:];path=Path(filename)
    if mode=="generate":
        obj=dict(schema="uw11-nine-cut-v1",base_sha256=PIN,case=B.build(*BUDGET))
        with path.open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
        print(hashlib.sha256(path.read_bytes()).hexdigest())
    elif mode=="verify":
        obj=json.loads(path.read_text(encoding="utf-8"))
        if obj["schema"]!="uw11-nine-cut-v1" or obj["base_sha256"]!=PIN or (obj["case"]["p"],obj["case"]["q"])!=BUDGET:raise ValueError("certificate scope")
        stats=B.verify_case(obj["case"])
        for kind in ("mask","vector","row"):
            case=copy.deepcopy(obj["case"])
            if kind=="mask":case["masks"][0][0]=0
            elif kind=="vector":case["right"].pop()
            else:case["masks"].pop()
            try:B.verify_case(case)
            except ValueError:pass
            else:raise ValueError("tamper accepted "+kind)
        positive_control()
        d=distinct_replay();s=second_six_replay()
        out=dict(status="PASS",cut=stats,distinct=d,second_six=s,negative_controls=3,positive_control="PASS",source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),certificate_sha256=hashlib.sha256(path.read_bytes()).hexdigest())
        print(json.dumps(out,indent=2))
    else:raise ValueError(mode)
if __name__=="__main__":main()
