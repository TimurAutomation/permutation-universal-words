"""All-n necessary cut inequalities by two-sided block stripping.
Uses actual complete cover lengths, not presumed prefix optimality.
Forward max reach and independent backward min reach are exact for the
relaxed scalar domain; no claim that a surviving coordinate is a word.
"""
import argparse,hashlib,runpy,json,time,bisect
from functools import lru_cache as cache
from pathlib import Path
HERE=Path(__file__).parent;PRE="2026-12-15--uw-family-"
def path(s):return HERE/(PRE+s)
PINS={"complete-cover-bounds.py":"5344ccf3f5b51a033ef00eb8e6769a4145325a806c46b1ab2cb682662275f575","complete-cover-bounds.json":"2884e71b4b7e25b297d369ddf7e4806023f494afefd8ebf64271760bfb37be5c"}
def sha(s):return hashlib.sha256(path(s).read_bytes()).hexdigest()
for s,h in PINS.items():
 if sha(s)!=h:raise ValueError("pin "+s)
M=runpy.run_path(str(path("complete-cover-bounds.py")));G=M["G"];old=M["reach"];basecut=M["cut"];first=M["first"];minfreq=M["minfreq"];T=M["M"]["T"]
TABLES={}
def tables(m,F):
 key=(m,tuple(F[m]),tuple(F[i][i] for i in range(1,m+1)))
 if key not in TABLES:
  TABLES[key]=([tuple([0])]+[tuple(basecut(m,d,F)) for d in range(1,m+1)])
 return TABLES[key]
def limits(m,d,b,F):
 # A prefix/suffix of length f(a)-1 is nonuniversal on every a-set.
 # If it includes a full cover, subtract the m-a mandatory other
 # symbols; the longer limit is still nonuniversal on every a-set.
 out=[0]
 for a in range(1,d):
  z=F[a][a]-1
  if b and b<=m+z-a:z=m+z-a
  out.append(z)
 return tuple(out)
def threshold(m,d,b,c,F,extended=True):
 A=tables(m,F);B=F[m][d]
 if extended:
  l=limits(m,d,b,F);r=limits(m,d,c,F)
  # If q-r[j] must be positive, q>=r[j]+that value. If it is
  # zero, no lower bound follows from this stripped cut.
  @cache(None)
  def q(p):
   z=max(c,A[d][min(p,B)])
   for i in range(d):
    x=max(0,p-l[i])
    for j in range(d-i):
     if i+j==0:continue
     a=A[d-i-j];v=a[min(x,len(a)-1)]
     if v:z=max(z,r[j]+v)
   return z
 else:
  aa=[a for a in range(2,d+1) if F[a][a]>a+b-m] if b else []
  cc=[a for a in range(2,d+1) if F[a][a]>a+c-m] if c else []
  @cache(None)
  def q(p):
   z=max(c,A[d][min(p,B)])
   for i in aa:
    a=A[d-i];z=max(z,a[min(p-b,len(a)-1)])
   for j in cc:
    a=A[d-j];z=max(z,c+a[min(p,len(a)-1)])
   for i in aa:
    for j in cc:
     if i+j<=d:
      a=A[d-i-j];z=max(z,c+a[min(p-b,len(a)-1)])
   return z
 return q
EXTENDED=True
def fit(n,k,L,F,r,b,c,back=False):
 m=n-1;d=k-1;B=F[m][d];t=L-r;end=t-c if c else B;top=t-c
 if b>top or end<B:return False
 if r==1:return b>=end
 Q=threshold(m,d,b,c,F,EXTENDED)
 f=max(Q(b),first(m,d,b,F,tables(m,F)[d]))
 if not back:
  p=min(top,t-f)
  for _ in range(r-2):
   if p<b:return False
   p=min(top,t-Q(p))
  return p>=end
 p=end
 for _ in range(r-2):
  if p>top or Q(top)>t-p:return False
  lo=b;hi=top
  while lo<hi:
   z=(lo+hi)//2
   if Q(z)<=t-p:hi=z
   else:lo=z+1
  p=lo
 return p<=t-f
def reach(n,k,L,F,A,back=False):
 R=old(n,k,L,F,A,back)
 if k<=2 or not R:return R
 m=n-1;d=k-1;B=F[m][d]
 one={r:[b for b in range(m,L-r-B+1) if fit(n,k,L,F,r,b,0,back)] for r in R}
 rr=[r for r in R if one[r]]
 if k!=n or n<4:return tuple(rr)
 out=[]
 for r in rr:
  t=L-r;mu=minfreq(m,d,t-m,F,back)
  if max(rr)>mu:out.append(r);continue
  # Opposite latest pivot must be same x, and its actual cover length
  # is among exactly the same one-sided feasible cover lengths.
  if any(fit(n,k,L,F,r,b,c,back) for b in one[r] for c in one[r]):out.append(r)
 return tuple(out)
def controls(F):
 W=T.load()
 W[10]=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
 W[9]=tuple(map(int,"801234560781234506871234058612307485612038475610283456107823456108"))
 W[4]=tuple(int(a)-1 for a in "123412314213");W[3]=(0,1,2,0,1,0,2);W[2]=(0,1,0)
 checked=0;paired=0;reaches=0
 for n,w in sorted(W.items()):
  T.check(w,n);m=n-1;A=tables(m,F)
  for u in (w,w[::-1]):
   x=max(range(n),key=lambda a:u.index(a));y=min(range(n),key=lambda a:len(u)-1-u[::-1].index(a))
   ids=[i for i,a in enumerate(u) if a==x];r=len(ids);t=len(u)-r;b=ids[0];c=len(u)-1-ids[-1] if x==y else 0
   assert len(set(u[:b]))==m
   if c:assert len(set(u[-c:]))==m
   for d in range(2,m+1):
    for bc in ((0,) if not c else (0,c)):
     q0=threshold(m,d,b,bc,F,False);q1=threshold(m,d,b,bc,F,True)
     for i,j in zip(range(r-1),range(1,r)):
      p=ids[i]-i;q=t-(ids[j]-j)
      assert q>=q0(p) and q>=q1(p),(n,d,x,p,q,b,bc)
      checked+=1;paired+=bool(bc)
    assert fit(n,d+1,len(u),F,r,b,0) and fit(n,d+1,len(u),F,r,b,0,True)
    if c:assert fit(n,d+1,len(u),F,r,b,c) and fit(n,d+1,len(u),F,r,b,c,True)
    reaches+=1
 # Additional actual arbitrary cuts, small literal controls with known
 # support on either side. Use exact subset DP to test complementary
 # property directly and all reduced demands, not just numerical reach.
 from itertools import product
 literal=0
 for m in (2,3):
  ws=[u for z in range(5) for u in product(range(m),repeat=z)]
  sig={u:T.dp(u,m) for u in ws}
  for P in ws:
   for Q in ws:
    b=next((i for i in range(m,len(P)+1) if len(set(P[:i]))==m),0)
    c=next((i for i in range(m,len(Q)+1) if len(set(Q[-i:]))==m),0)
    for d in range(2,m+1):
     ok=True
     for S in range(1<<m):
      for U in range(1<<m):
       if S&U or (S|U).bit_count()!=d:continue
       if sig[P][S]>len(P) and sig[Q][U]>len(Q):ok=False;break
      if not ok:break
     if ok:
      for x,y in ((0,0),(b,c)):
       assert len(Q)>=threshold(m,d,x,y,F,True)(len(P))
       literal+=1
 print("PASS direct strips",checked,"paired",paired,"actual cover reaches",reaches,"small cut controls",literal,flush=True)
 return dict(cuts=checked,paired=paired,reaches=reaches,literal=literal)
def main():
 global EXTENDED
 a=argparse.ArgumentParser();a.add_argument("out");a.add_argument("--max-n",type=int,default=30);a.add_argument("--fixed-cover-only",action="store_true");args=a.parse_args()
 EXTENDED=not args.fixed_cover_only;start=time.monotonic();G["reach"]=reach
 M["reach"].__globals__["ANCHOR"]=100
 F,R=M["M"]["table"](args.max_n,100);print("TABLE",[(n,F[n][n]) for n in range(11,args.max_n+1)],flush=True)
 oldrows=json.loads(path("complete-cover-bounds.json").read_text())["rows"]["100"]
 delta=[(n,oldrows[n-1]["lower"],F[n][n]) for n in range(11,args.max_n+1) if F[n][n]!=oldrows[n-1]["lower"]]
 assert all(z>=y for _,y,z in delta)
 c=controls(F)
 o=dict(schema="uw-family-block-strip-v1",pins=PINS,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),extended=EXTENDED,rows=[dict(n=n,lower=F[n][n],upper=M["M"]["upper"](n)) for n in range(1,args.max_n+1)],partial=F,details=R,delta=delta,controls=c)
 assert all(r["lower"]<=r["upper"] for r in o["rows"])
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS improvements",delta,"sha",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-start,3),flush=True)
if __name__=="__main__":main()
