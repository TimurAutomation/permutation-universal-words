"""General lower bounds for permutation-complete partial words g(n,k).
Exact arithmetic proof recurrence, not an exact formula for the optimum.
Independent forward/backward cut recurrence and literal witness controls.
"""
import argparse,hashlib,importlib.util,itertools,json,math,time
from pathlib import Path
from fractions import Fraction
HERE=Path(__file__).parent
EX=(0,1,3,7,12,19,28,39,52,66,83)
TFILE=HERE/"2026-12-15--uw-family-transfer.py"
spec=importlib.util.spec_from_file_location("transfer",TFILE);T=importlib.util.module_from_spec(spec);spec.loader.exec_module(T)
def qraw(m,d,p,F):
 B=F[m][d];z=0
 if d>=2:z=max(0,B-m+1-p)
 for a in range(1,d+1):
  if p<F[m][a]:z=max(z,F[m-a][d-a])
  if p<a:z=max(z,F[m][d-a])
 if p<m and d>=2:
  z=max(z,F[m-1][d-1]+min(m-p-1,d-1))
 if m<=p<2*m and d>=2:
  s=2*m-p
  b=max([F[m-a][d-a]+a*min(d-a,s-a) for a in range(2,min(s,d)+1)]+[0])
  z=max(z,min(F[m-1][d-1],b))
 return z
def cut_table(m,d,F,back=False):
 B=F[m][d]
 # Cap at B only to grant feasibility beyond the known lower bound,
 # not to assert existence of a complementary cut there.
 if back:
  raw=[qraw(m,d,p,F) for p in range(B)]+[0]
  q=[max(raw[p:]) for p in range(B+1)]
  return [max(q[p],next(j for j in range(B+1) if q[j]<=p)) for p in range(B+1)]
 a=[qraw(m,d,p,F) for p in range(B)]+[0]
 for p in range(B-1,-1,-1):a[p]=max(a[p],a[p+1])
 b=a[:];q=B
 for p in range(B+1):
  while q>0 and a[q-1]<=p:q-=1
  b[p]=max(b[p],q)
 assert b[-1]==0 and all(a>=b for a,b in zip(b,b[1:]))
 return b
def ceildiv(a,b):return (a+b-1)//b
def cheap(n,k,F):
 m=n-1;B=F[m][k-1]
 return max(n,B+m+1,F[n][k-1]+1,F[m][k]+k if k<n else 0)
def reach(n,k,L,F,a,back=False):
 m=n-1;d=k-1;B=F[m][d];out=[]
 for r in range(1,L-m-B+1):
  t=L-r;h=t-B
  if d>=2 and r*(h+m-1)<B+m-1:continue
  if not back:
   p=h
   for i in range(r-1):
    p=t-a[min(p,B)]
    if p<0:break
   if p>=B:out.append(r)
  else:
   # Minimal prefix before a copy needed to reach the final copy.
   p=B
   for i in range(r-1):
    q=t-p
    if q<0:p=t+1;break
    # Inverse of monotone necessary cut inequality, including p_i<=p_{i+1}.
    j=next((x for x in range(min(B,p)+1) if a[x]<=q),None)
    if j is None:p=t+1;break
    p=j
   if p<=h:out.append(r)
 return tuple(out)
def table(N,anchor11):
 F=[[0]];R=[]
 for n in range(1,N+1):
  F.append([0,n])
  for k in range(2,n+1):
   a=cut_table(n-1,k-1,F)
   assert a==cut_table(n-1,k-1,F,True)
   low=cheap(n,k,F)
   for L in range(low,n*k+1):
    rr=reach(n,k,L,F,a)
    if rr:break
   else:raise AssertionError((n,k))
   # Full coverage of all smaller lengths follows by padding.
   assert rr==reach(n,k,L,F,a,True)
   assert L==low or not reach(n,k,L-1,F,a,True)
   seed=EX[n] if n==k and n<len(EX) else anchor11 if n==k==11 else 0
   if seed and n<len(EX):assert L<=seed
   F[n].append(max(L,seed))
   if n==k:R.append(dict(n=n,derived=L,lower=F[n][k],latest_candidates=rr,seed=seed))
 return F,R
def upper(n):
 if n<len(EX):return EX[n]
 a=ceildiv(3*n*n-7*n+19,3)
 if 11<=n<=15:a=min(a,{11:101,12:121,13:144,14:169,15:196}[n])
 for s in range(2,(n-2)//4+1):
  mod=2*s-1;d=(4-n)%mod
  # Tan Theorem 26 proof, retain actual residue distance rather than worst d.
  z=Fraction(n*n)-Fraction((5*s-3)*n,mod)+Fraction(2*s*s+9*s-7+d*(2*s*s-4*s+2),mod)
  a=min(a,math.ceil(z))
 return a
def davies(N,anchor11):
 a=list(EX)
 if anchor11:a.append(anchor11)
 for n in range(len(a),N+1):
  m=n-1;B=a[-1]
  L=next(L for L in range(B+m+1,n*n+1) if any(r*(L-r-B+m)>=B+m for r in range(1,L-m-B+1)))
  a.append(L)
 return a
def controls(F):
 # Independent exact word DP for each actual partial universe and all
 # consecutive pivot cuts, both full and projected partial obligations.
 W=T.load()
 W[10]=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
 W[3]=(0,1,2,0,1,0,2);W[2]=(0,1,0);W[1]=(0,)
 cases=0;cuts=0;partial=0
 for n,w in sorted(W.items()):
  L=len(w);e=T.dp(w,n);l=T.dp(w,n,True);assert e[-1]<=L and l[-1]>=0
  for k in range(1,n+1):
   p=max(e[s] for s in range(1<<n) if s.bit_count()==k)
   q=L-min(l[s] for s in range(1<<n) if s.bit_count()==k)
   assert p>=F[n][k] and q>=F[n][k];partial+=2
  if n>=2:
   m=n-1;A=[None]+[cut_table(m,d,F) for d in range(1,m+1)]
   for x in range(n):
    v=[i for i,a in enumerate(w) if a==x];r=len(v);t=L-r
    for j in range(r-1):
     p=v[j]-j;q=L-v[j+1]-1-(r-j-2)
     for d in range(1,m+1):
      a=A[d];assert q>=a[min(p,len(a)-1)] and p>=a[min(q,len(a)-1)],(n,x,j,d,p,q)
      cuts+=1
    # Actual latest-first and reverse-latest pivot feasibility.
   for u in (w,w[::-1]):
    x=max(range(n),key=lambda a:u.index(a))
    for k in range(2,n+1):
     assert u.count(x) in reach(n,k,L,F,A[k-1]),(n,k,x)
     cases+=1
 # Exact brute-force partial universality controls, all words up to
 # stated length. Check every actual complete partial word against F.
 brute=0
 for n,maxlen in ((1,4),(2,6),(3,7),(4,6)):
  P={k:list(itertools.permutations(range(n),k)) for k in range(1,n+1)}
  for L in range(maxlen+1):
   for w in itertools.product(range(n),repeat=L):
    e=T.dp(w,n)
    for k in P:
     def sub(p):
      i=0
      for a in w:
       if i<len(p) and p[i]==a:i+=1
      return i==len(p)
     actual=all(sub(p) for p in P[k])
     assert actual==(max(e[s] for s in range(1<<n) if s.bit_count()==k)<=L)
     if actual:assert L>=F[n][k]
     brute+=1
 print("PASS controls partial boundaries",partial,"pivot cuts",cuts,"latest-first",cases,"literal partial",brute,flush=True)
 return dict(partial=partial,cuts=cuts,latest=cases,literal=brute)
def main():
 a=argparse.ArgumentParser();a.add_argument("out");a.add_argument("--max-n",type=int,default=30);args=a.parse_args();t=time.monotonic()
 assert args.max_n>=15
 allrows={};mat={}
 for anchor in (0,100,101):
  F,R=table(args.max_n,anchor);mat[str(anchor)]=F
  D=davies(args.max_n,anchor)
  rows=[dict(n=n,lower=F[n][n],upper=upper(n),davies=D[n]) for n in range(1,args.max_n+1)]
  assert all(r["lower"]<=r["upper"] for r in rows)
  allrows[str(anchor)]=rows
  print("ANCHOR",anchor,[(r["n"],r["lower"],r["upper"],r["davies"]) for r in rows if r["n"]>=11],flush=True)
 c=controls(mat["100"])
 # Do NOT run positive controls on the conditional f11=101 branch
 # as an assumed lower bound on 11 is unproved; actual W101 is okay.
 o=dict(schema="uw-family-partial-bounds/v1",anchors={"0":"published f1..10","100":"plus internal f11>=100","101":"conditional f11>=101"},rows=allrows,partial=mat,controls=c,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),witness_sha=T.PIN)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==o
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS full triangular calculation and independent boundary replays",args.max_n,"sha",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-t,3),flush=True)
if __name__=="__main__":main()
