"""Explicit proof trees for rejected interval/window cases, independent checker.
No solver answer or unrecorded search result is used to accept an exclusion.
"""
import argparse,copy,hashlib,importlib.util,itertools,json
from functools import lru_cache as cache
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-window-relaxation.py"
if hashlib.sha256(PRE.read_bytes()).hexdigest()!="b71ab9745aeafb89e7945ebdc6dd013b512bcd689741e74b3fab7205e6b0d9fa":raise ValueError("window source pin")
sp=importlib.util.spec_from_file_location("window",PRE);W=importlib.util.module_from_spec(sp);sp.loader.exec_module(W)
J=W.J
RES=HERE/"2026-12-14--universal-word-11-window-result.json"
PIN="48f2f9d1c59fee4295e328234b97d01e46f1741638b585c5c49a0c42b52468d8"
if hashlib.sha256(RES.read_bytes()).hexdigest()!=PIN:raise ValueError("window result pin")
FULL=W.FULL
def submasks(m):
    s=m
    while True:
        yield s
        if not s:break
        s=(s-1)&m
def projection(blocks,m):
    S=W.MASKS[m]
    seq=[tuple(b[i] for i in S) for b in blocks]
    seq=[b for b in seq if any(b)]
    v=tuple(sorted(sum(b[i] for b in seq) for i in range(len(S))))
    end=bool(seq) and (all(x==1 for x in seq[0]) or all(x==1 for x in seq[-1]))
    return v,end
@cache(None)
def prove(blocks,m):
    if not W.sig(blocks)[0]>>m&1:raise ValueError("unproved failure")
    for t in submasks(m):
        v,end=projection(blocks,t)
        if not J.H(v,end):return {"kind":"count","subset":t}
    for k in range(1,len(blocks)):
        for a,b in itertools.product(W.sig(blocks[:k])[1],W.sig(blocks[k:])[1]):
            if not a&b and (a|b)&m==a|b:
                return {"kind":"split","k":k,"a":a,"b":b,"left":prove(blocks[:k],a),"right":prove(blocks[k:],b)}
    raise ValueError("no reason found")
def cut_witness(l,r):
    a=W.sig(l)[0];b=W.sig(r)[0]
    for m in range(1024):
        if (a>>m)&1 and (b>>(FULL^m))&1:
            return dict(mask=m,left=prove(l,m),right=prove(r,FULL^m))
    return None

# Separate arithmetic checker, does not call W.sig, J.H, J.D or J.C.
F=(0,1,3,7,12,19,28,39,52,66,83)
@cache(None)
def capacity(v):
    k=len(v)
    if not k:return True
    s=sum(v)
    if min(v)<1 or s<F[k] or max(v)<k:return False
    if k==1:return True
    if any(r*(s-r-F[k-1]+k-1)<F[k-1]+k-1 for r in v):return False
    for i in range(k):
        a=tuple(sorted(v[:i]+tuple(x-1 for x in v[i+1:])))
        if not capacity(a):return False
    return True
def hereditary(v,end):
    for k in range(len(v)+1):
        a=v[:k]
        if not capacity(a):return False
        if end and k>=3 and not capacity(tuple(x-1 for x in a[:-2])):return False
    return True
def check(blocks,m,tree):
    if type(m)!=int or not 0<m<=FULL:raise ValueError("bad proof mask")
    if tree["kind"]=="count":
        t=tree["subset"]
        if type(t)!=int or not 0<t<=FULL or t&m!=t:raise ValueError("bad subset")
        v,end=projection(blocks,t)
        if hereditary(v,end):raise ValueError("count leaf not false")
    elif tree["kind"]=="split":
        k,a,b=(tree[x] for x in ("k","a","b"))
        if any(type(x)!=int for x in (k,a,b)) or not 0<k<len(blocks) or not 0<a<=FULL or not 0<b<=FULL or a&b or (a|b)&m!=a|b:raise ValueError("bad split")
        check(blocks[:k],a,tree["left"]);check(blocks[k:],b,tree["right"])
    else:raise ValueError("bad proof kind")
def inputs():
    doc=json.loads(W.CERT.read_text(encoding="utf-8"))
    wr=json.loads(RES.read_text(encoding="utf-8"))
    if wr["limited"] or wr["processed_rows"]!=73:raise ValueError("partial window run")
    allcases={}
    for i,c in enumerate(doc["cases"]):
        for j,r in enumerate(c["rows"]):
            for y,z in itertools.product(r["y"],r["z"]):
                allcases[(i,j,y,z)]=W.block_row(r,y,z)
    remain={tuple((c["profile"],*x)) for c in wr["profiles"] for x in c["remaining"]}
    return allcases,remain
def generate():
    allcases,remain=inputs();out=[]
    for key,blocks in allcases.items():
        if key in remain:continue
        for i in (3,2,4,1,5):
            cert=cut_witness(blocks[:i+1],blocks[i+2:])
            if cert is not None:
                out.append(dict(case=key,cut=i,**cert));break
        else:raise ValueError("excluded case without cut proof")
    return dict(schema="uw11-window-proof-v1",input_sha256=W.PIN,window_sha256=PIN,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),remaining=sorted(remain),exclusions=out)
def verify(obj):
    if obj["schema"]!="uw11-window-proof-v1" or obj["input_sha256"]!=W.PIN or obj["window_sha256"]!=PIN:raise ValueError("scope")
    allcases,remain=inputs()
    rr=[tuple(x) for x in obj["remaining"]]
    if set(rr)!=remain or len(rr)!=len(remain):raise ValueError("residual mismatch")
    seen=set(rr);hist={}
    for x in obj["exclusions"]:
        k=tuple(x["case"])
        if k not in allcases or k in seen:raise ValueError("duplicate or foreign case")
        seen.add(k);i=x["cut"];m=x["mask"];b=allcases[k]
        if type(i)!=int or not 1<=i<=5 or type(m)!=int or not 0<m<FULL:raise ValueError("bad root")
        check(b[:i+1],m,x["left"]);check(b[i+2:],FULL^m,x["right"])
        hist[i]=hist.get(i,0)+1
    if seen!=set(allcases):raise ValueError("coverage missing")
    return dict(total=len(seen),excluded=len(obj["exclusions"]),remaining=len(rr),cuts=hist)
def controls():
    W83=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
    b=tuple(tuple(s.count(a) for a in range(10)) for s in (W83[:10],W83[10:46],W83[46:]))
    if not J.B.earliest_start(tuple(x+1 for x in W83),10) or (W.sig(b)[0]>>FULL)&1:raise ValueError("actual positive word rejected")
def main():
    a=argparse.ArgumentParser();a.add_argument("mode",choices=("generate","verify"));a.add_argument("output");args=a.parse_args();path=Path(args.output)
    if args.mode=="generate":
        obj=generate()
        with path.open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
        print(hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    else:
        obj=json.loads(path.read_text(encoding="utf-8"));stats=verify(obj);controls()
        for kind in ("missing","root","leaf","residual"):
            x=copy.deepcopy(obj)
            if kind=="missing":x["exclusions"].pop()
            elif kind=="root":x["exclusions"][0]["mask"]=0
            elif kind=="leaf":x["exclusions"][0]["left"]={"kind":"count","subset":0}
            else:x["remaining"].pop()
            try:verify(x)
            except ValueError:pass
            else:raise ValueError("mutation accepted: "+kind)
        print(json.dumps(dict(status="PASS",**stats,negative_controls=4,actual_positive="PASS",sha256=hashlib.sha256(path.read_bytes()).hexdigest())),flush=True)
if __name__=="__main__":main()
