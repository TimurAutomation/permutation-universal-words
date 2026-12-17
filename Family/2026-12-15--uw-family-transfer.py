"""Exact cross-alphabet transfer, not proof of optimality.
Parse literal published witnesses only; never execute downloaded code.
"""
import ast,itertools,json,hashlib,time
from pathlib import Path
from collections import Counter
HERE=Path(__file__).parent
SOURCE=HERE/"2026-12-15--uw-family-A062714-witnesses.txt"
PIN="6972c2bb7440d19c3458b3f3a87cc07a25d8276f4b95afc8cc1d3288ff67ab2e"
def load():
 assert hashlib.sha256(SOURCE.read_bytes()).hexdigest()==PIN
 W={}
 for node in ast.parse(SOURCE.read_text(encoding="utf-8-sig")).body:
  if isinstance(node,ast.Assign) and len(node.targets)==1 and isinstance(node.targets[0],ast.Name):
   name=node.targets[0].id
   if name.startswith("W") and name[1:].isdigit() and 11<=int(name[1:])<=15:
    n=int(name[1:]);w=tuple(a-1 for a in ast.literal_eval(node.value));assert set(w)==set(range(n));W[n]=w
 assert set(W)==set(range(11,16))
 return W
def dp(w,n,back=False):
 L=len(w)
 if back:
  # Independent recurrence of worst latest start, sentinel -1.
  prev=[[-1]*n for _ in range(L+1)]
  for i,a in enumerate(w):
   prev[i+1]=prev[i][:];prev[i+1][a]=i
  d=[L]*(1<<n)
  for m in range(1,1<<n):
   z=L
   for a in range(n):
    if m>>a&1:
     p=d[m^(1<<a)];z=min(z,prev[p][a] if p>=0 else -1)
   d[m]=z
  return d
 nx=[[L+1]*n for _ in range(L+2)]
 for i in range(L-1,-1,-1):
  nx[i]=nx[i+1][:];nx[i][w[i]]=i+1
 e=[0]*(1<<n)
 for m in range(1,1<<n):
  u=m;z=0
  while u:
   b=u&-u;u-=b;z=max(z,nx[e[m^b]][b.bit_length()-1])
  e[m]=z
 return e
def check(w,n):
 assert dp(w,n)[-1]<=len(w) and dp(w,n,True)[-1]>=0
def run():
 W=load();rows=[];best={};t=time.monotonic()
 for n,w in sorted(W.items()):
  L=len(w);e=dp(w,n);l=dp(w,n,True);assert e[-1]<=L and l[-1]>=0
  pre=[[0]*n]
  for a in w:
   v=pre[-1][:];v[a]+=1;pre.append(v)
  print("WITNESS",n,L,"PASS forward/backward",flush=True)
  for k in range(10,n):
   b=(L+1,None);cnt=0
   for G in itertools.combinations(range(n),n-k):
    mask=sum(1<<a for a in G);S=mask
    while True:
     T=mask^S;i=e[S];j=l[T];assert i<=j
     z=j-i-sum(pre[j][a]-pre[i][a] for a in G);cnt+=1
     if z<b[0]:b=(z,(G,S,T,i,j))
     if not S:break
     S=(S-1)&mask
   z,(G,S,T,i,j)=b;H=tuple(a for a in range(n) if a not in G)
   v=tuple(H.index(a) for a in w[i:j] if a in H);assert len(v)==z;check(v,k)
   assert cnt==__import__("math").comb(n,n-k)*2**(n-k)
   # Independent enumeration by assigning each removed label to left or right.
   z2=L+1;c2=0
   for G0 in itertools.combinations(range(n-1,-1,-1),n-k):
    for roles in itertools.product((0,1),repeat=n-k):
     S0=sum(1<<a for a,r in zip(G0,roles) if r==0);T0=sum(1<<a for a,r in zip(G0,roles) if r==1)
     z2=min(z2,sum(a not in G0 for a in w[e[S0]:l[T0]]));c2+=1
   assert (z,cnt)==(z2,c2)
   row=dict(source_n=n,target_n=k,length=z,choices=cnt,removed=G,left_mask=S,right_mask=T,cut=(i,j),word=v)
   rows.append(row)
   print("TRANSFER",n,"to",k,"min",z,"choices",cnt,flush=True)
   if k not in best or z<best[k]["length"]:best[k]=row
 print("BEST",[(k,v["length"],v["source_n"]) for k,v in sorted(best.items())],"choices",sum(v["choices"] for v in rows),"seconds",round(time.monotonic()-t,3),flush=True)
 return dict(schema="uw-family-transfer/v1",source_sha=PIN,rows=rows,best=best,choices=sum(v["choices"] for v in rows))
if __name__=="__main__":
 import sys
 out=run();p=Path(sys.argv[1])
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(out))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(out,f,separators=(",",":"))
