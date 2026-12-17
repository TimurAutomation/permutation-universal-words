"""General partial-universality lower-bound recurrence with complete end
covers and linked reverse-latest pivot. All outputs are necessary bounds,
not optimum assertions. Reuse earlier checked cut kernel unchanged.
"""
import argparse,hashlib,runpy,json,time
from pathlib import Path
from functools import lru_cache as cache
HERE=Path(__file__).parent
PRE="2026-12-15--uw-family-"
BASE=HERE/(PRE+"partial-bounds.py")
OLD=HERE/(PRE+"partial-bounds.json")
assert hashlib.sha256(BASE.read_bytes()).hexdigest()=="93331c99cac5d7480b95607f28959418f8b6160f7c0059bb80a80cec120aa9cd"
assert hashlib.sha256(OLD.read_bytes()).hexdigest()=="3424a1c7572feda31b3b70f33f078b0c21dabe662ac6cfde479a4aa798b377ab"
M=runpy.run_path(str(BASE));G=M["table"].__globals__;oldreach=G["reach"];cut=G["cut_table"];EX=G["EX"]
ANCHOR=100
def first(m,d,p,F,A):
 assert p>=m
 z=A[min(p,len(A)-1)]
 s=2*m-p
 for a in range(2,min(s,d)+1):
  z=max(z,F[m-a][d-a]+a*min(d-a,s-a))
 if p==m and d>=2:z=max(z,F[m][d-2])
 return z
def advance(p,t,A):
 return t-A[min(p,len(A)-1)] if p>=0 else -1
def predecessor(p,t,A):
 q=t-p
 if q<0:return t+1
 z=next((x for x in range(min(len(A)-1,p)+1) if A[x]<=q),None)
 return t+1 if z is None else z
def minfreq(m,d,L,F,back=False):
 # Any selected pivot in a hypothetical word of length <=L:
 # pad with OTHER labels, retaining this pivot's multiplicity.
 B=F[m-1][d-1];A=cut(m-1,d-1,F,back)
 for r in range(1,L-B+1):
  t=L-r;h=t-B
  if d>=3 and r*(h+m-2)<B+m-2:continue
  if not back:
   p=h
   for _ in range(r-1):p=advance(p,t,A)
   ok=p>=B
  else:
   p=B
   for _ in range(r-1):p=predecessor(p,t,A)
   ok=p<=h
  if ok:
   return max(r,6) if ANCHOR>=100 and m==d==11 and L==100 else r
 return L+1
def preliminary(n,k,L,F,A,back=False):
 m=n-1;d=k-1;B=F[m][d];out=[]
 for r in range(1,L-m-B+1):
  t=L-r;h=t-B
  if d>=2 and r*(h+m-1)<B+m-1:continue
  if r==1:
   if h>=B:out.append(r)
   continue
  f=first(m,d,h,F,A)
  if not back:
   p=t-f
   for _ in range(r-2):p=advance(p,t,A)
   ok=p>=B
  else:
   p=B
   for _ in range(r-2):p=predecessor(p,t,A)
   ok=p<=t-f
  if ok:out.append(r)
 return tuple(out)
def reach(n,k,L,F,A,back=False):
 m=n-1;d=k-1;B=F[m][d];out=preliminary(n,k,L,F,A,back)
 if k!=n or n<4 or not out:return out
 keep=[]
 for r in out:
  t=L-r;h=t-B;mu=minfreq(m,d,t-m,F,back)
  if mu>t-m:continue
  # The opposite latest pivot has multiplicity in out, by reversal.
  # Each label other than x appears once before x, then >=mu times.
  if r<3 or max(out)>mu:keep.append(r);continue
  f=first(m,d,h,F,A)
  if not back:
   p=t-f
   for _ in range(r-3):p=advance(p,t,A)
   ok=p>=f
  else:
   p=f
   for _ in range(r-3):p=predecessor(p,t,A)
   ok=p<=t-f
  if ok:keep.append(r)
 return tuple(keep)
def literal_controls(F):
 W=M["T"].load()
 W[10]=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
 W[3]=(0,1,2,0,1,0,2);W[2]=(0,1,0)
 tested=0;paired=0;freq=0
 for n,w in sorted(W.items()):
  for u in (w,w[::-1]):
   x=max(range(n),key=lambda a:u.index(a));y=min(range(n),key=lambda a:len(u)-1-u[::-1].index(a))
   ids=[i for i,a in enumerate(u) if a==x];r=len(ids);t=len(u)-r
   # Direct actual complete prefix and projected count tests, not only
   # acceptance by recurrence. All k <= n in each actual word.
   p=ids[0]
   assert len(set(u[:p]))==n-1
   for k in range(2,n+1):
    m=n-1;d=k-1;A=cut(m,d,F);B=F[m][d]
    if r>=2:
     q=t-(ids[1]-1)
     assert q>=first(m,d,p,F,A),(n,k,p,q)
     assert q>=first(m,d,t-B,F,A)
     tested+=1
    if n>=4 and k==n:
     mu=minfreq(m,d,t-m,F)
     assert mu==minfreq(m,d,t-m,F,True)
     assert all(u.count(a)>=mu+1 for a in range(n) if a!=x)
     freq+=1
     pre=preliminary(n,k,len(u),F,A)
     assert r in pre
     if max(pre)<=mu:
      assert x==y
      if r>=2:
       assert ids[-2]-(r-2)>=first(m,d,t-B,F,A)
      paired+=1
 print("PASS literal first cover",tested,"minimum-frequency bridge",freq,"forced common pivot",paired,flush=True)
 return dict(first=tested,frequency=freq,paired=paired)
def main():
 global ANCHOR
 a=argparse.ArgumentParser();a.add_argument("out");a.add_argument("--max-n",type=int,default=30);args=a.parse_args();N=args.max_n;assert N>=15
 t=time.monotonic();G["reach"]=reach
 rows={};mat={};details={}
 for anchor in (0,100,101):
  ANCHOR=anchor
  F,R=M["table"](N,anchor);mat[str(anchor)]=F
  rr=[dict(n=n,lower=F[n][n],upper=M["upper"](n)) for n in range(1,N+1)]
  assert all(r["lower"]<=r["upper"] for r in rr)
  rows[str(anchor)]=rr;details[str(anchor)]=R
  print("ANCHOR",anchor,[(r["n"],r["lower"],r["upper"]) for r in rr if r["n"]>=11],flush=True)
 ANCHOR=100
 c=M["controls"](mat["100"]);lc=literal_controls(mat["100"])
 old=json.loads(OLD.read_text())["rows"]["100"]
 delta=[(r["n"],b["lower"],r["lower"]) for r,b in zip(rows["100"],old) if r["lower"]!=b["lower"]]
 assert all(z>=y for _,y,z in delta)
 print("IMPROVEMENTS",delta,flush=True)
 o=dict(schema="uw-family-complete-cover-bounds/v1",prior_sha=hashlib.sha256(OLD.read_bytes()).hexdigest(),source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows,partial=mat,details=details,controls=c,literal_controls=lc,delta=delta)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS exact family recurrence",N,"sha",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-t,3),flush=True)
if __name__=="__main__":main()
