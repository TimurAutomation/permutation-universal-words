"""Fixed-k eventual linearity: finite normal-round template controls.
Proof in companion report; computation is regression/transfer, not proof
of the Ramsey theorem or the unresolved k=9 optimum.
"""
from itertools import combinations,product,permutations
from collections import Counter
import json,math,hashlib,time
from pathlib import Path
HERE=Path(__file__).parent
PRE="2026-12-15--uw-family-"
def pair_patterns(k):
 for pos in combinations(range(2*k),k):
  S=set(pos);yield tuple(int(i not in S) for i in range(2*k))
def merge3(w,k):
 c=[0,0];d=[[],[]]
 for z in w:d[z].append(c[1-z]);c[z]+=1
 a,b=d;out=[None]*(3*k)
 for j,offs in enumerate(([(2*x) for x in a], [x+y for x,y in zip(a,b)],[(2*x) for x in b])):
  for i,t in enumerate(offs):
   p=i+t
   if out[p] is not None:return None
   out[p]=j
 if None in out:return None
 if any(tuple(I.index(x) for x in out if x in I)!=w for I in ((0,1),(0,2),(1,2))):return None
 return tuple(out)
def layers(k):
 # Generate independently: every composition of k and direction per run.
 out=set();single=set()
 for mask in range(1<<(k-1)):
  lengths=[];p=0
  for i in range(1,k):
   if mask>>(i-1)&1:lengths.append(i-p);p=i
  lengths.append(k-p)
  for ds in product((0,1),repeat=len(lengths)):
   w=tuple(x for a,d in zip(lengths,ds) for x in (d,1-d) for _ in range(a))
   assert w not in out;out.add(w)
   if len(lengths)==k:single.add(w)
 return out,single
def dptemplate(w,e,k,back=False):
 if back:w=w[::-1]
 L=len(w);nx=[[L+1]*(e+1) for _ in range(L+2)]
 for i in range(L-1,-1,-1):nx[i]=nx[i+1][:];nx[i][w[i]]=i+1
 E=[[0]*(k+1) for _ in range(1<<e)]
 for m in range(1<<e):
  for t in range(k-m.bit_count()+1):
   z=nx[E[m][t-1]][e] if t else 0
   u=m
   while u:
    b=u&-u;u-=b;z=max(z,nx[E[m^b][t]][b.bit_length()-1])
   E[m][t]=z
 return E
def complete(w,e,k,back=False):
 E=dptemplate(w,e,k,back)
 return all(E[m][k-m.bit_count()]<=len(w) for m in range(1<<e) if m.bit_count()<=k)
def expand(w,e,k,n,ds=None):
 if ds is None:ds=(0,)*k
 z=[];i=0
 for a in w:
  if a==e:
   H=range(e,n) if not ds[i] else range(n-1,e-1,-1);z.extend(H);i+=1
  else:z.append(a)
 assert i==k
 return tuple(z)
def partial(w,n,k,back=False):
 if back:w=w[::-1]
 L=len(w);nx=[[L+1]*n for _ in range(L+2)]
 for i in range(L-1,-1,-1):nx[i]=nx[i+1][:];nx[i][w[i]]=i+1
 E=[0]*(1<<n)
 for m in range(1,1<<n):
  pc=m.bit_count()
  if pc>k:continue
  E[m]=max(nx[E[m^(1<<i)]][i] for i in range(n) if m>>i&1)
  if pc==k and E[m]>L:return False
 return True
def sub(p,w):
 i=0
 for a in w:
  if i<len(p) and p[i]==a:i+=1
 return i==len(p)
def brute_template(w,e,k):
 for t in range(k+1):
  for I in combinations(range(e),k-t):
   for p in set(permutations((*I,*(e,)*t))):
    if not sub(p,w):return False
 return True
def multiset(v):
 w=[]
 def rec():
  if not any(v):yield tuple(w);return
  for a in range(len(v)):
   if v[a]:
    v[a]-=1;w.append(a);yield from rec();w.pop();v[a]+=1
 return rec()
def base(k):
 # Zalinescu alpha blocks, before inserting extra exceptional symbol.
 e=k-2;out=[e]
 for j in range(1,k):
  if j<=2:a=0;z=e
  elif j>=k-2:a=3;z=e
  else:a=(k-j+1)%e;z=e-1
  out.extend((a+i)%e for i in range(z));out.append(e)
 return tuple(out)
def insertion(w,e,k):
 L=len(w);E=dptemplate(w,e,k);R=dptemplate(w,e,k,True)
 assert complete(w,e,k)
 I=set()
 for m in range(1<<e):
  t=k-1-m.bit_count()
  if t<0:continue
  a=m
  while True:
   b=m^a
   for i in range(t+1):
    p,q=E[a][i],L-R[b][t-i]
    if p>q:return None
    I.add((p,q))
   if not a:break
   a=(a-1)&m
 pts=[];p=-1;dual=[]
 for a,b in sorted(I,key=lambda q:(q[1],q[0])):
  if a>p:pts.append(b);p=b;dual.append((a,b))
 assert all(any(a<=p<=b for p in pts) for a,b in I)
 assert all(b<c for (_,b),(c,_) in zip(dual,dual[1:]))
 z=[]
 for i in range(L+1):
  if i in pts:z.append(e)
  if i<L:z.append(e+1 if w[i]==e else w[i])
 assert complete(z,e+1,k) and complete(z,e+1,k,True)
 return tuple(z),pts,dual,len(I)
def sliding(k,e,F):
 # Every consecutive s+1 gaps of a valid template has all s-orders.
 # Max over disjoint partition of the k+1 gaps.
 B=[0]*(k+2)
 for j in range(1,k+2):
  B[j]=max(B[j-s-1]+F[e][s] for s in range(min(e,j-1)+1))
 return B[-1]
def main():
 t=time.monotonic();counts=[]
 for k in range(1,10):
  L,S=layers(k);yes=set()
  for w in pair_patterns(k):
   z=merge3(w,k)
   if z is not None:yes.add(w)
  assert yes==L and len(L)==2*3**(k-1) and len(S)==2**k
  counts.append([k,math.comb(2*k,k),len(L),len(S)])
 print("PASS homogeneous pair types",counts,flush=True)
 total=0;expanded=0
 for k in range(1,5):
  for e in range(min(2,k-1)+1):
   for v in product(range(1,k),repeat=e):
    for j,w in enumerate(multiset(list(v)+[k])):
     if k==4 and e==2 and j%37:continue
     z=complete(w,e,k);assert z==complete(w,e,k,True)==brute_template(w,e,k);total+=1
     for ds in product((0,1),repeat=k):
      q=expand(w,e,k,e+k,ds)
      assert z==partial(q,e+k,k)
      expanded+=1
 print("PASS exact template equivalence",total,expanded,flush=True)
 seeds=[]
 for k in (7,8,9,10):
  w=base(k);z,pts,dual,N=insertion(w,k-2,k)
  assert len(z)=={7:39,8:52,9:67,10:83}[k]
  for n in (k,k+1,k+3):
   q=expand(z,k-1,k,n);assert partial(q,n,k) and partial(q,n,k,True)
  seeds.append(dict(k=k,base=w,template=z,insertions=pts,disjoint_intervals=dual,intervals=N,length=len(z),deficit=k*k-len(z)))
  print("PASS template seed",k,len(z),len(pts),N,flush=True)
 f=json.loads((HERE/(PRE+"partial-bounds.json")).read_text())["partial"]["100"]
 gaps=[]
 for e in range(9):
  x=sliding(9,e,f);gaps.append([e,x,9*e-15,9*e-15>=x])
 assert [r[0] for r in gaps if r[-1]]==[7,8]
 print("PASS k9 deficit15 template gap screen",gaps,flush=True)
 o=dict(schema="uw-family-normal-template/v1",pair_types=counts,small_templates=total,expanded_controls=expanded,seeds=seeds,k9_gap_bounds=gaps,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest())
 p=HERE/(PRE+"normal-template-controls.json")
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as h:json.dump(o,h,separators=(",",":"))
 print("PASS",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-t,3),flush=True)
if __name__=="__main__":main()
