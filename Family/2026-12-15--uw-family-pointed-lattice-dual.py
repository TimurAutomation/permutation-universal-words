"""Exact pointed-subset residual automaton and completion-order dual.
For every n,k, no factorial expansion in the main engine. All words used
in literal controls are verified by an independent original-domain DP.
No claim of a new diagonal minimum from a state-space representation.
"""
import argparse,bisect,collections,hashlib,itertools,json,runpy,time
from pathlib import Path
from functools import lru_cache as cache
HERE=Path(__file__).parent;PRE="2026-12-15--uw-family-"
def path(s):return HERE/(PRE+s)
PINS={"transfer.py":"91ba7c46b07f045ed1bcabe9ee281194d5e41bc18d4e79949e9094cd9c69af26","paired-projection-composition.json":"633753ce60e81cfe04d3c479bd8e634b4deba431b8cc102851077917df7b3863"}
for s,h in PINS.items():assert hashlib.sha256(path(s).read_bytes()).hexdigest()==h
T=runpy.run_path(str(path("transfer.py")));dp=T["dp"]
@cache(None)
def masks(n,k):
 N=1<<n;all0=sum(1<<s for s in range(N) if s.bit_count()<=k)
 a=tuple(sum(1<<s for s in range(N) if s>>x&1 and s.bit_count()<=k) for x in range(n))
 return all0,a
def initial(n,k):return masks(n,k)[1]
def step(v,a,n,k):
 # R_a(S) is a remaining obligation for all S permutations starting a.
 # Downward closure under taking subsequences is canonical.
 # Non-a rows remain unchanged; an a-first requirement survives iff
 # it is implied by an unchanged y-first requirement on S union {y}.
 z=0
 for y,b in enumerate(v):
  if y!=a:z|=b>>(1<<y)
 z&=masks(n,k)[1][a]
 assert z&~v[a]==0
 return v[:a]+(z,)+v[a+1:]
def run(w,n,k):
 v=initial(n,k)
 for a in w:v=step(v,a,n,k)
 return v
def states(w,n,k):
 out=[initial(n,k)]
 for a in w:out.append(step(out[-1],a,n,k))
 return out
def complete(c,n,k):
 A,M=masks(n,k);z=A
 for a in range(n):z&=c[a]|(A^M[a])
 return z
def cover_step(c,a,n,k):
 # C_a(S): all permutations on S ending a are embedded.
 A,M=masks(n,k);z=((complete(c,n,k)&(A^M[a]))<<(1<<a))&M[a]
 assert c[a]&~z==0
 return c[:a]+(z,)+c[a+1:]
def covers(w,n,k):
 c=(0,)*n;out=[c]
 for a in w:
  c=cover_step(c,a,n,k);out.append(c)
 return out
def meet(v,c):return all(a&~b==0 for a,b in zip(v,c))
def le(v,u):return all(a&~b==0 for a,b in zip(v,u))
def bit_words(v,n):
 # Independent literal decoder used only on small alphabets.
 out=set()
 for x,b in enumerate(v):
  while b:
   t=b&-b;b-=t;s=t.bit_length()-1
   assert s>>x&1
   out.update((x,*p) for p in itertools.permutations(a for a in range(n) if s>>a&1 and a!=x))
 return out
def subseq(p,w):
 i=0
 for a in w:
  if i<len(p) and p[i]==a:i+=1
 return i==len(p)
def literal_residual(w,n,k):
 out=set()
 for p in itertools.permutations(range(n),k):
  i=0
  for a in w:
   if i<k and a==p[i]:i+=1
  q=p[i:]
  for j in range(1,len(q)+1):out.update(itertools.combinations(q,j))
 return out
def separator(v,u,n):
 # If v is not contained in u, find a continuation satisfying u but
 # not v. Every word avoiding target t of length m factors into m
 # blocks excluding the next t symbol, separated by the first m-1
 # greedy matched symbols. Repeated alphabet blocks contain ALL
 # avoiding words of bounded length n.
 a=next(i for i in range(n) if v[i]&~u[i]);b=v[a]&~u[a];s=(b&-b).bit_length()-1
 t=(a,*(x for x in range(n) if x!=a and s>>x&1))
 q=[]
 for i,x in enumerate(t):
  q.extend(tuple(y for y in range(n) if y!=x)*n)
  if i+1<len(t):q.append(x)
 assert not subseq(t,q)
 # Check through the actual transition engine, not a presumed state.
 p,r=v,u
 for a in q:p=step(p,a,n,n);r=step(r,a,n,n)
 assert any(p) and not any(r)
 return tuple(q)
def exact_bfs(n,k):
 s=initial(n,k);D={s:0};parent={};Q=collections.deque([s]);target=(0,)*n
 while Q:
  v=Q.popleft();d=D[v]
  for a in range(n):
   z=step(v,a,n,k)
   if z not in D:D[z]=d+1;parent[z]=(v,a);Q.append(z)
 assert target in D
 z=target;w=[]
 while z!=s:z,a=parent[z];w.append(a)
 w=tuple(reversed(w));assert len(w)==D[target]
 assert all(dp(w,n)[s]<=len(w) for s in range(1<<n) if s.bit_count()==k)
 return D[target],len(D),w,D
def dual(order,n,k,weights=None):
 N=1<<n;order=tuple(order);expected={s for s in range(N) if s.bit_count()<=k};assert len(order)==len(expected) and set(order)==expected and order[0]==0
 pos={s:i for i,s in enumerate(order)}
 assert all(pos[s^(1<<a)]<pos[s] for s in order for a in range(n) if s>>a&1)
 points=[];cert=[]
 for a in range(n):
  b=1<<a;last=0;z=[];rows=[]
  for s in order:
   if s&b and pos[s^b]>=last:
    last=pos[s];z.append(last);rows.append((s^b,s));points.append((last,a))
  assert all(pos[u]<pos[v] for u,v in rows)
  assert all(pos[v]<=pos[p] for (_,v),(p,_) in zip(rows,rows[1:]))
  for s in order:
   if s&b:
    j=bisect.bisect_right(z,pos[s^b]);assert j<len(z) and z[j]<=pos[s]
  cert.append(tuple(rows))
 w=tuple(a for _,a in sorted(points))
 if weights is None:weights=(1,)*n
 return w,sum(weights[a] for a in w),tuple(cert)
def witnesses():
 W=T["load"]();W[10]=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"));W[9]=tuple(map(int,"801234560781234506871234058612307485612038475610283456107823456108"));W[3]=(0,1,0,2,0,1,0)
 return W
def controls():
 rows=[];stats=collections.Counter()
 # Full small state graph, original literal residuals and exact shortest paths.
 for n in range(1,5):
  for k in range(1,n+1):
   L,c,w,D=exact_bfs(n,k);rows.append((n,k,L,c,w));stats["reachable_states"]+=c
   # Compare every small word through length<=5, independent permutation
   # greedy residual oracle, and direct DP for the full selected order.
   for length in range(6):
    for p in itertools.product(range(n),repeat=length):
     v=run(p,n,k);assert v in D
     assert bit_words(v,n)==literal_residual(p,n,k)
     stats["literal_prefixes"]+=1
   print("PASS exact graph",n,k,L,c,flush=True)
  # Explicit distinct-state separation, both directions if incomparable.
  if n<=3:
   for v,u in itertools.permutations(D,2):
    if not le(v,u):separator(v,u,n);stats["separators"]+=1
 # Whole published literal words, every cut and actual negative deletion.
 for n,w in sorted(witnesses().items()):
  T["check"](w,n);v=states(w,n,n);c=covers(w[::-1],n,n);assert not any(v[-1])
  for i,s in enumerate(v):
   assert meet(s,c[len(w)-i]);stats["actual_cuts"]+=1
  E=dp(w,n);order=sorted(range(1<<n),key=lambda s:(E[s],s));z,C,_=dual(order,n,n);T["check"](z,n);assert C<=len(w)
  ranked=sorted(order,key=lambda s:(s.bit_count(),E[s],s));y,J,_=dual(ranked,n,n);T["check"](y,n)
  stats["dual_words"]+=2
  # Exact negative control from every one-token deletion for n<=12.
  # For larger words sample endpoints and middle, explicitly bounded.
  I=range(len(w)) if n<=12 else (0,len(w)//2,len(w)-1)
  for i in I:
   q=w[:i]+w[i+1:];a=not any(run(q,n,n));b=dp(q,n)[-1]<=len(q);assert a==b
   # Meet check on the actual prefix and suffix after omitting token i.
   assert meet(v[i],c[len(w)-i-1])==b
   stats["deleted_controls"]+=1;stats["deleted_negative"]+=not b
  rows.append(("witness",n,len(w),C,J))
  print("PASS real word",n,len(w),"dual",C,"ranked",J,flush=True)
 assert [r[3] for r in rows if isinstance(r[0],int) and r[0]==r[1]]==[2,6,44,2014]
 return rows,dict(stats)
def main():
 a=argparse.ArgumentParser();a.add_argument("out");args=a.parse_args();t=time.monotonic();rows,stats=controls()
 o=dict(schema="uw-family-pointed-lattice-dual/v1",pins=PINS,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),rows=rows,stats=stats)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS",stats,"seconds",round(time.monotonic()-t,3),"sha",hashlib.sha256(p.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
