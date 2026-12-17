"""Compose the proven f(12)>=118 anchor with the general block-strip
recurrence. Exact all-n,k induction, independently replayed both ways.
No inference of equality from a surviving scalar state.
"""
import argparse,hashlib,json,runpy,time
from pathlib import Path
HERE=Path(__file__).parent;PRE="2026-12-15--uw-family-"
def path(s):return HERE/(PRE+s)
def sha(s):return hashlib.sha256(path(s).read_bytes()).hexdigest()
PINS={"block-strip.py":"1feab30fd8909aabd87348188d070e728edf07b5a9131e3b5878aa8075590357","block-strip.json":"04dd19f2125e3e4ef98a3a628d037eea58f265775677fc223ede6ce17253e722","length117-excluded.py":"0ef342deb25d68447145d909d29692d6ac52f64e8c5970118a103e55587a778e","length117-excluded.json":"c13ff356b32013ed4fb118479929cf4b8a2c05b7afcc8b1e4acf67834fec1646"}
for s,h in PINS.items():
 if sha(s)!=h:raise ValueError("pin "+s)
M=runpy.run_path(str(path("block-strip.py")));G=M["G"];old=json.loads(path("complete-cover-bounds.json").read_text())
ref=json.loads(path("length117-excluded.json").read_text())
assert ref["lower"]==118 and sum(r["total"] for r in ref["rows"])==336
def compute(N,anchor,back=False):
 M["TABLES"].clear();M["M"]["reach"].__globals__["ANCHOR"]=anchor
 F=[[0]];R=[]
 for n in range(1,N+1):
  F.append([0,n])
  for k in range(2,n+1):
   A=G["cut_table"](n-1,k-1,F,back);lo=G["cheap"](n,k,F)
   for L in range(lo,n*k+1):
    rr=M["reach"](n,k,L,F,A,back)
    if rr:break
   else:raise ValueError("empty relaxation")
   assert L==lo or not M["reach"](n,k,L-1,F,A,not back)
   seed=G["EX"][n] if n==k and n<len(G["EX"]) else anchor if n==k==11 else 118 if n==k==12 else 0
   F[n].append(max(L,seed))
   if n==k:R.append(dict(n=n,derived=L,lower=F[n][k],latest_candidates=rr,seed=seed))
 return F,R
def main():
 a=argparse.ArgumentParser();a.add_argument("out");a.add_argument("--max-n",type=int,default=30);args=a.parse_args();N=args.max_n;t=time.monotonic()
 rows={};mat={};details={}
 for anchor in (100,101):
  F,R=compute(N,anchor);V,S=compute(N,anchor,True);assert (F,R)==(V,S)
  mat[str(anchor)]=F;details[str(anchor)]=R
  rr=[dict(n=n,lower=F[n][n],upper=M["M"]["M"]["upper"](n)) for n in range(1,N+1)]
  assert all(r["lower"]<=r["upper"] for r in rr)
  rows[str(anchor)]=rr;print("ANCHOR",anchor,[(r["n"],r["lower"]) for r in rr if r["n"]>=11],flush=True)
 M["TABLES"].clear();M["M"]["reach"].__globals__["ANCHOR"]=100;G["reach"]=M["reach"]
 c=M["controls"](mat["100"])
 A=old["partial"]["100"];F=mat["100"]
 delta=[(n,k,A[n][k],v) for n,row in enumerate(F[:len(A)]) for k,v in enumerate(row) if v>A[n][k]]
 assert all(v>=A[n][k] for n,row in enumerate(F[:len(A)]) for k,v in enumerate(row))
 diagonal=[(n,a,b) for n,k,a,b in delta if n==k]
 conditional=[(r["n"],r["lower"],s["lower"]) for r,s in zip(rows["100"],rows["101"]) if r["lower"]!=s["lower"]]
 o=dict(schema="uw-family-paired-projection-composition/v1",pins=PINS,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows,partial=mat,details=details,delta=delta,diagonal=diagonal,conditional=conditional,controls=c)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS",len(delta),"partial improvements",len(diagonal),"diagonal",diagonal,"sum",sum(b-a for n,a,b in diagonal),"conditional",conditional,"sha",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-t,3),flush=True)
if __name__=="__main__":main()
