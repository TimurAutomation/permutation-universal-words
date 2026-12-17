"""Exact mixed-frequency gap/path theory. Fixed rare skeleton, arbitrary
normal rounds, and actual distinct-letter words via disjoint missing sets.
Analytic certificates for rare caps (2,3) at ALL k>=3.
No assertion of an improved diagonal f(n) from these templates."""
import argparse,collections,hashlib,itertools,json,math,runpy,time
from pathlib import Path
from functools import lru_cache as cache
HERE=Path(__file__).parent;P="2026-12-15--uw-family-"
def path(s):return HERE/(P+s)
PINS={"normal-template-controls.py":"456f1c89a8ad6cc1b01fec62814b3523efae3bdb846a4f65a361c39519123afa","pointed-lattice-dual.py":"29bbba0d8d141779692bbab210428535aeaa57ce8ba12ac6de83f065721c0c50","paired-projection-composition.json":"633753ce60e81cfe04d3c479bd8e634b4deba431b8cc102851077917df7b3863"}
for s,h in PINS.items():assert hashlib.sha256(path(s).read_bytes()).hexdigest()==h
N=runpy.run_path(str(path("normal-template-controls.py")));A=runpy.run_path(str(path("pointed-lattice-dual.py")));T=A["T"];F=json.loads(path("paired-projection-composition.json").read_text())["partial"]["100"]
def edges(v,r,p,S):
 # (next position, next rare-set, required missing high interval
 # [lo,hi) of gap indices, number of appended rare letters).
 # next position None = terminal failure, interval None = empty high word.
 M=len(v)
 yield None,S,(p+1,M+1),0
 for a in range(r):
  if S>>a&1:continue
  U=S|(1<<a);I=[i for i in range(p+1,M) if v[i]==a]
  yield None,U,(p+1,I[-1]+1) if I else None,1
  for j,q in enumerate(I):
   yield q,U,(p+1,I[j-1]+1) if j else None,1
@cache(None)
def terms(v,r,tagged=False):
 M=len(v)
 def term(I,s):
  return tuple(int(I is not None and I[0]<=j<I[1]) for j in range(M+1))+(s+int(I is not None),s)
 @cache(None)
 def rec(p,S):
  out=set()
  for q,U,I,s in edges(v,r,p,S):
   a=term(I,s)
   if q is None:out.add(a)
   else:
    for b in rec(q,U):out.add(tuple(x+y for x,y in zip(a,b)))
  assert all(all(x in (0,1) for x in a[:-2]) for a in out)
  out=sorted(out,key=lambda a:(sum(a[:-1]),a));keep=[]
  for a in out:
   if not any((not tagged or a[-1]==b[-1]) and all(x<=y for x,y in zip(b[:-1],a[:-1])) for b in keep):keep.append(a)
  return tuple(keep)
 return rec(-1,0)
def cost(a,x):return a[-2]+sum(b*c for b,c in zip(a[:-2],x))
def shortest(v,x,r):return min(cost(a,x) for a in terms(v,r))
def template(v,x,r):
 return tuple(a for j,t in enumerate(x) for a in (r,)*t+((v[j],) if j<len(v) else ()))
def independent_shortest(w,r):
 k=w.count(r)+1+r;D=N["dptemplate"](w,r,k)
 return min(s.bit_count()+t for s in range(1<<r) for t,z in enumerate(D[s]) if s.bit_count()+t<=k and z>len(w))
def compositions(n,k):
 if k==1:yield (n,);return
 for a in range(n+1):
  for t in compositions(n-a,k-1):yield (a,)+t
def grouped(w,E):
 E=tuple(E);H=sorted(set(w)-set(E));m={a:i for i,a in enumerate(E)}
 v=tuple(m[a] for a in w if a in m);G={a:[0]*(len(v)+1) for a in H};i=0
 for a in w:
  if a in m:i+=1
  else:G[a][i]+=1
 D=collections.defaultdict(list)
 for a,x in G.items():D[tuple(x)].append(a)
 return v,D
def actual_min_missing(w,n,R):
 R=tuple(sorted(R));H=tuple(a for a in range(n) if a not in R);r=len(R);m=len(H)
 a={x:i for i,x in enumerate(R)};b={x:i for i,x in enumerate(H)}
 v=[];G=[[]]
 for x in w:
  if x in a:v.append(a[x]);G.append([])
  else:G[-1].append(b[x])
 v=tuple(v);M=len(v)
 @cache(None)
 def missing(I):
  if I is None:return (0,)
  lo,hi=I;u=tuple(x for g in G[lo:hi] for x in g)
  D=T["dp"](u,m);L=len(u)
  return tuple(s for s in range(1,1<<m) if D[s]>L and all(D[s^(1<<j)]<=L for j in range(m) if s>>j&1))
 @cache(None)
 def go(p,S,V):
  z=n+1
  for q,U,I,s in edges(v,r,p,S):
   for mask in missing(I):
    if mask&V:continue
    a=mask.bit_count()+s
    if q is None:z=min(z,a)
    else:z=min(z,a+go(q,U,V|mask))
  return z
 return go(-1,0,0),go.cache_info().currsize,missing.cache_info().currsize
def original_min(w,n):
 return min((s.bit_count() for s,x in enumerate(T["dp"](w,n)) if x>len(w)),default=n+1)
# Exact analytic lower certificates. Each row "mask" + offset >=k.
# Weighted sums cover each gap coefficient at most denominator.
CERT={
 (0,1,0,1,1):(1,(("000111",2,1),("001000",2,1),("110000",2,1))),
 (0,1,1,0,1):(2,(("000011",2,2),("001100",2,1),("110100",3,1),("111000",2,1))),
 (0,1,1,1,0):(1,(("000001",2,1),("011100",2,1),("100000",2,1))),
 (1,0,0,1,1):(1,(("000011",2,1),("011000",2,1),("100000",2,1))),
 (1,0,1,0,1):(5,(("001001",3,3),("001110",2,1),("010011",3,2),("011100",2,1),("100100",3,3),("110010",3,2)))}
ALT=(1,0,1,0,1)
BASE={3:(1,0,1,0,1,0),4:(1,0,1,1,0,1),5:(1,1,1,2,0,1),6:(1,1,2,2,1,1),7:(2,1,2,2,1,2),8:(3,1,3,2,2,2),9:(3,1,3,3,2,3)}
INC=(3,1,2,2,1,3)
def beta(k):return max(k,(12*k-34+4)//5)
def optimal_gaps(k):
 if k<=4:return BASE[k]
 t,u=divmod(k-5,5)
 return tuple(a+t*b for a,b in zip(BASE[5+u],INC))
def check_formula():
 V=sorted({v for v in itertools.permutations((0,0,1,1,1)) if v<=v[::-1]});assert len(V)==6
 out=[]
 for v in V:
  Q={(a[:-2],a[-2]-1) for a in terms(v,2)}
  if v not in CERT:
   assert v==(0,0,1,1,1) and shortest(v,(100,)*6,2)<=2
   continue
  d,C=CERT[v];cover=[0]*6;c=s=0
  for mask,b,t in C:
   u=tuple(map(int,mask));assert (u,b) in Q
   cover=[a+t*x for a,x in zip(cover,u)];s+=t;c+=t*b
  assert max(cover)<=d
  # Each certificate is >= alternating rational bound for k>=3.
  assert 5*s>=12*d and 3*(5*s-12*d)>=5*c-34*d
  out.append((v,d,s,c,sorted(Q)))
 assert sum(INC)==12 and all(sum(b*c for b,c in zip(a[:-2],INC))>=5 for a in terms(ALT,2))
 for k in range(3,10):
  x=BASE[k];assert sum(x)==beta(k) and shortest(ALT,x,2)>k
 # The preceding finite bases + componentwise period increment prove
 # ALL k. Actual checks beyond the bases are independent regressions.
 for k in range(3,31):
  x=optimal_gaps(k);w=template(ALT,x,2)
  assert sum(x)==beta(k) and independent_shortest(w,2)>k
  if k<=12:
   q=tuple(b for a in w for b in (range(2,k) if a==2 else (a,)))
   assert T["dp"](q,k)[-1]<=len(q)
 return out
def residual_opt(k,caps):
 # Independent exact literal-pattern residual search, min dummy count.
 r=len(caps);D={p for s in range(min(r,k)+1) for pos in itertools.combinations(range(k),s) for order in itertools.permutations(range(r),s) for p in (tuple(order[pos.index(i)] if i in pos else r for i in range(k)),)}
 Q=tuple(sorted({q[i:] for q in D for i in range(len(q))}));ix={p:i for i,p in enumerate(Q)};S=sum(1<<ix[p] for p in D)
 H=[sum(1<<i for i,p in enumerate(Q) if p[0]==a) for a in range(r+1)]
 M=[{i:0 if len(p)==1 else 1<<ix[p[1:]] for i,p in enumerate(Q) if p[0]==a} for a in range(r+1)]
 @cache(None)
 def step(s,a):
  u=s&H[a];z=s^u
  while u:
   b=u&-u;u-=b;z|=M[a][b.bit_length()-1]
  return z
 @cache(None)
 def go(s,c):
  if not s:return 0
  if any(not c[a] and s&H[a] for a in range(r)):return 1000000
  z=1000000
  for a in range(r+1):
   if a<r and not c[a] or not s&H[a]:continue
   t=step(s,a)
   if t==s:continue
   q=c[:a]+(c[a]-1,)+c[a+1:] if a<r else c
   z=min(z,int(a==r)+go(t,q))
  return z
 z=go(S,tuple(caps))
 return z,go.cache_info().currsize
def finite_types():
 # At cap b=beta(k)-1, pad normal counts to b. For a fixed rare
 # skeleton and exact gap vector, a shortest absent pattern with t
 # normal requests allows at most t-1 labels of that type. Sum these
 # capacities over ALL types. If no rare-only obstruction, finite bound.
 out=[]
 for k in range(3,10):
  b=beta(k)-1;rows=[]
  for v in sorted(CERT):
   Q=[(tuple(i for i,c in enumerate(a[:-2]) if c),a[-2],a[-1]) for a in terms(v,2,True)]
   d=collections.Counter()
   for x in compositions(b,6):
    t=min((z-s for I,c,s in Q if (z:=c+sum(x[i] for i in I))<=k),default=k+1)
    assert 1<=t<=k;d[t]+=1
   assert sum(d.values())==math.comb(b+5,5)
   rows.append((v,sum((t-1)*a for t,a in d.items()),sorted(d.items())))
  h=max(a for _,a,_ in rows)
  out.append((k,b,h,h+3,rows))
  print("FINITE TYPE LIMIT",k,b,"max H",h,"all n >=",h+3,flush=True)
 return out
def controls():
 C=collections.Counter()
 for r,maxlen,B in ((0,0,6),(1,4,5),(2,4,5),(3,4,3)):
  for M in range(maxlen+1):
   for v in itertools.product(range(r),repeat=M):
    for b in range(B+1):
     for x in compositions(b,M+1):
      assert shortest(v,x,r)==independent_shortest(template(v,x,r),r),(v,x,r)
      C["template_controls"]+=1
 # Exact shortest absent length in actual words, not only full coverage.
 for n in range(1,4):
  for length in range(6):
   for w in itertools.product(range(n),repeat=length):
    d=original_min(w,n)
    for r in range(1,min(2,n)+1):
     for R in itertools.combinations(range(n),r):
      z,s,c=actual_min_missing(w,n,R);assert z==d,(w,R,z,d)
      C["actual_small"]+=1
 W=A["witnesses"]()
 for n,w in sorted(W.items()):
  # Existing actual universal words, not synthetic tournament.
  for e in range(0,min(2,n-1)+1):
   for E in itertools.combinations(range(n),e):
    v,D=grouped(w,E)
    for x,G in D.items():
     h=len(G);q=template(v,x,e);K=e+h
     Z=N["dptemplate"](q,e,K)
     assert all(Z[s][t]<=len(q) for s in range(1<<e) for t in range(h+1) if s.bit_count()+t<=K)
     C["literal_gap_classes"]+=1;C["literal_gap_members"]+=h
     if h>=3 and C["actual_clone_expansions"]<24:
      z=tuple(b for a in q for b in (range(e,e+h+1) if a==e else (a,)))
      assert all(d<=len(z) for m,d in enumerate(T["dp"](z,e+h+1)) if m.bit_count()==3)
      C["actual_clone_expansions"]+=1
  if n in (9,10,11,12):
   R=tuple(sorted(range(n),key=lambda a:(w.count(a),a))[:2])
   for u in (w,w[:len(w)//2]+w[len(w)//2+1:]):
    a,s,c=actual_min_missing(u,n,R);b=original_min(u,n)
    assert a==b,(n,R,a,b)
    C["literal_path_words"]+=1;C["literal_path_states"]+=s;C["literal_path_intervals"]+=c
  print("PASS real word",n,flush=True)
 for k in range(3,13):
  z,c=residual_opt(k,(2,3));assert z==beta(k);C["independent_pair_states"]+=c
 for k in range(2,9):
  for a in range(1,5):
   z,c=residual_opt(k,(a,));assert z==max(k,k-2+(k+a-1)//a);C["single_formula_states"]+=c
 print("PASS controls",dict(C),flush=True)
 return dict(C)
def main():
 a=argparse.ArgumentParser();a.add_argument("out");args=a.parse_args();t=time.monotonic()
 c=check_formula();print("PASS analytic period certificate, all k>=3",flush=True)
 s=controls();v=finite_types()
 o=dict(schema="uw-family-mixed-gap-path/v1",pins=PINS,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),certificates=c,base=BASE,increment=INC,controls=s,type_limits=v)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-t,3),flush=True)
if __name__=="__main__":main()
