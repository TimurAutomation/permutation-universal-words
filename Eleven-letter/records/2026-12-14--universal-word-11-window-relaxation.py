"""Necessary interval composition test on the 73 joint-count templates.
Failure is sound: concatenate two disjoint missing orders at a block boundary.
Success means only a relaxation, not an ordering witness.
"""
import argparse, hashlib, importlib.util, itertools, json
from functools import lru_cache as cache
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-joint-refinement.py"
spec=importlib.util.spec_from_file_location("uw_joint",PRE)
J=importlib.util.module_from_spec(spec);spec.loader.exec_module(J)
CERT=HERE/"2026-12-14--universal-word-11-joint-refinement-certificate.json"
PIN="e72d73a7fa505bc10a3dea36b371dc4eea1d75e882907408da56322a9be3faa9"
if hashlib.sha256(CERT.read_bytes()).hexdigest()!=PIN:raise ValueError("joint input pin mismatch")
M=10;FULL=(1<<M)-1;MASKS=J.MASKS[M]
SUPER=[]
for m in range(1<<M):
    v=FULL^m;s=v;bits=0
    while True:
        bits|=1<<(m|s)
        if not s:break
        s=(s-1)&v
    SUPER.append(bits)
ALL=(1<<(1<<M))-1
def minimal(bits):
    out=[]
    while bits:
        k=(bits&-bits).bit_length()-1
        out.append(k);bits &= ~SUPER[k]
    return tuple(out)
def direct_bad(blocks):
    counts=tuple(map(sum,zip(*blocks)))
    bad=0
    for m in range(1,1<<M):
        if (bad>>m)&1:continue
        S=MASKS[m];v=J.ordered(J.sub(counts,S))
        # Skip empty projected end blocks; if the next block is exactly a
        # permutation of the subset, the endpoint test is applicable.
        first=next((J.sub(b,S) for b in blocks if any(b[i] for i in S)),())
        last=next((J.sub(b,S) for b in reversed(blocks) if any(b[i] for i in S)),())
        end=bool(first) and (all(x==1 for x in first) or all(x==1 for x in last))
        if not J.H(v,end):bad |= SUPER[m]
    return bad
@cache(None)
def sig(blocks):
    bad=direct_bad(blocks)
    if bad>>FULL&1 and len(blocks)==1:return bad,minimal(bad)
    for k in range(1,len(blocks)):
        _,l=sig(blocks[:k]);_,r=sig(blocks[k:])
        for a in l:
            for b in r:
                if not a&b and not (bad>>(a|b)&1):bad|=SUPER[a|b]
    return bad,minimal(bad)
def compatible(l,r):
    a,_=sig(l);b,_=sig(r)
    while a:
        i=(a&-a).bit_length()-1
        if b>>(FULL^i)&1:return False
        a &= a-1
    return True
def block_row(row,y,z):
    p,q,g,u,v=(tuple(row[k]) for k in ("p","q","g","u","v"))
    A=tuple(int(i!=y) for i in range(M));Y=tuple(int(i==y) for i in range(M))
    E=tuple(int(i!=z) for i in range(M));Z=tuple(int(i==z) for i in range(M))
    return (A,Y,J.dec(u),J.minus(p,u),g,J.minus(q,v),J.dec(v),Z,E)
def passes(row,y,z):
    blocks=block_row(row,y,z)
    # First check central, then both adjacent cuts, then endpoint obligations.
    for i in (3,2,4,1,5):
        if not compatible(blocks[:i+1],blocks[i+2:]):return "cut"+str(i)
    for label,seg in (("Q1",blocks[2:]),("P6",blocks[:7])):
        if sig(seg)[0]>>FULL&1:return label
    return "SURVIVES"
def main():
    a=argparse.ArgumentParser();a.add_argument("output");a.add_argument("--profile",type=int,choices=range(6));a.add_argument("--limit",type=int);args=a.parse_args()
    doc=json.loads(CERT.read_text(encoding="utf-8"));out=[];total=0
    for i,c in enumerate(doc["cases"]):
        if args.profile is not None and i!=args.profile:continue
        kept=[];hist={}
        for j,r in enumerate(c["rows"]):
            if args.limit is not None and total>=args.limit:break
            total+=1
            for y,z in itertools.product(r["y"],r["z"]):
                v=passes(r,y,z);hist[v]=hist.get(v,0)+1
                if v=="SURVIVES":kept.append((j,y,z))
        out.append(dict(profile=i,input_rows=len(c["rows"]),histogram=hist,remaining=kept))
        print(json.dumps({**out[-1],"remaining_count":len(kept)}),flush=True)
    obj=dict(schema="uw11-window-relaxation-v1",input_sha256=PIN,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),processed_rows=total,limited=args.limit is not None,profiles=out)
    with Path(args.output).open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
if __name__=="__main__":main()
