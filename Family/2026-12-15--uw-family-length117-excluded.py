"""Exact bridge refutation of length 117 on 12 labels.
Independent pair constraints and upper/lower interval propagation.
No 11-letter optimality assumption: only f(11)>=100 and min frequency 6
for hypothetical W100, proved previously. Full original domain covered.
"""
import argparse,hashlib,itertools,json,runpy,time,math
from pathlib import Path
from functools import lru_cache as cache
HERE=Path(__file__).parent
P="2026-12-14--universal-word-11-";Q="2026-12-15--uw-family-"
def path(s):return HERE/s
PINS={
 Q+"complete-cover-bounds.py":"5344ccf3f5b51a033ef00eb8e6769a4145325a806c46b1ab2cb682662275f575",
 Q+"complete-cover-bounds.json":"2884e71b4b7e25b297d369ddf7e4806023f494afefd8ebf64271760bfb37be5c",
 "cut-bounds.txt":"7ec4fbe192ee6ab9f178b6d6bc51df863667f16f1a8aab73701bcb2c9be581e2"}
def sha(s):return hashlib.sha256(path(s).read_bytes()).hexdigest()
for s,h in PINS.items():
 if sha(s)!=h:raise ValueError("pin "+s)
G=runpy.run_path(str(path(Q+"complete-cover-bounds.py")));F=json.loads(path(Q+"complete-cover-bounds.json").read_text())["partial"]["100"];B=tuple(v[-1] for v in F)
T=G["M"]["T"]
RECT=tuple(tuple(map(int,line.split())) for line in path("cut-bounds.txt").read_text().splitlines())
assert len(RECT)==142 and len({(n,e,f,p) for n,e,f,p,_,_ in RECT})==142
UNFLAGGED=tuple((n,p,b) for n,e,f,p,_,b in RECT if not (e or f))
@cache(None)
def table(m):
 return tuple(G["cut"](m,m,F))
@cache(None)
def cut(m,p,q,strong=True):
 if p<0 or q<0:return False
 A=table(m)
 if q<A[min(p,len(A)-1)]:return False
 return not strong or not any(m==n and ((p<=x and q<y) or (q<=x and p<y)) for n,x,y in UNFLAGGED)
@cache(None)
def qmin(m,p,strong=True):
 # Grant q>=B[m], since sufficient actual universality of Q is not
 # inferred; this is only an optimistic length predicate.
 if p<0:return B[m]+1
 return next(q for q in range(B[m]+1) if cut(m,p,q,strong))
@cache(None)
def pmin(m,q,strong=True):
 if q<0:return B[m]+1
 return next(p for p in range(B[m]+1) if cut(m,p,q,strong))
def windows(w,pi,back=False):
 # Enumerate ALL placements of the two-letter order and discard any
 # window properly containing another. No producer's greedy window
 # routine used. Each retained start/end is strictly increasing.
 a,b=pi;W=[(i,j) for i in range(len(w)) for j in range(i+1,len(w)) if w[i]==a and w[j]==b]
 out=sorted((i,j) for i,j in W if not any(i<=u and v<=j and (u,v)!=(i,j) for u,v in W))
 assert out and all(a<c and b<d for (a,b),(c,d) in zip(out,out[1:]))
 return out
def constraints(n,L,r,s,w):
 m=n-1;H=L-r-s;u=n-2;lo=[0]*len(w);hi=[H]*len(w);E=[]
 I=[i for i,a in enumerate(w) if a==0];J=[i for i,a in enumerate(w) if a==1]
 if w[:2]!=(1,0) or w[-2:]!=(0,1):return None
 def lower(i,z):lo[i]=max(lo[i],z)
 def upper(i,z):hi[i]=min(hi[i],z)
 def exact(i,z):lower(i,z);upper(i,z)
 # Original initial and terminal permutations, common x latest-new.
 # y is latest-new in U[:|U|-m], so it directly precedes first x.
 exact(J[0],u);exact(I[0],u);exact(I[-1],H-u)
 for i in range(2,len(w)):lower(i,u)
 for i in range(len(w)-2):upper(i,H-u)
 lower(J[-1],H-u)
 # Original individual pivots. Counts of the OTHER rare symbol are
 # translated exactly into the same high coordinate.
 for z,V in ((0,I),(1,J)):
  D=L-len(V)
  ct=lambda i:sum(a!=z for a in w[:i])
  upper(V[0],D-B[m]-ct(V[0]));lower(V[-1],B[m]-ct(V[-1]))
  for i,j in zip(V,V[1:]):E.append((i,j,m,ct(i),D-ct(j)))
 # Every xy and yx composite order, exact minimal embedding windows.
 for pi in ((0,1),(1,0)):
  W=windows(w,pi)
  upper(W[0][1],H-B[u]);lower(W[-1][0],B[u])
  for (i,_),(_,j) in zip(W,W[1:]):E.append((i,j,u,0,H))
 # U has length L-r. Its prefix and suffix after deleting the
 # opposite end cover have length L-r-m; both are universal on m.
 # The first/last y is removed respectively. The high count is H-u.
 for V,offset in ((J[:-1],0),(J[1:],u)):
  D=H-u
  upper(V[0],offset+D-B[u]);lower(V[-1],offset+B[u])
  for i,j in zip(V,V[1:]):E.append((i,j,u,-offset,offset+D))
 return lo,hi,tuple(sorted(set(E)))
def solve(C,strong=True,back=False):
 lo,hi,E=C;lo=list(lo);hi=list(hi);N=len(lo)
 if any(a>b for a,b in zip(lo,hi)):return None
 # This is exact feasibility of the relaxed monotone constraints:
 # upper vector is the greatest fixed point, lower the least.
 while True:
  old=tuple(lo if back else hi)
  if back:
   for i in range(N-1):lo[i+1]=max(lo[i+1],lo[i])
   for i,j,m,a,b in reversed(E):lo[i]=max(lo[i],pmin(m,b-lo[j],strong)-a)
  else:
   for i in range(N-2,-1,-1):hi[i]=min(hi[i],hi[i+1])
   for i,j,m,a,b in E:hi[j]=min(hi[j],b-qmin(m,hi[i]+a,strong))
  if any(a>b for a,b in zip(lo,hi)):return None
  z=lo if back else hi
  if tuple(z)==old:
   assert all(a<=b for a,b in zip(z,z[1:]))
   assert all(cut(m,z[i]+a,b-z[j],strong) for i,j,m,a,b in E)
   return tuple(z)
def actual_controls():
 W=T.load();W[10]=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
 # Artificial but exact universal words are useful positive controls
 # of the specific structural bridge. All targets embed in one
 # distinct full-alphabet round per letter.
 for n in range(3,10):
  a=tuple(range(n));W[n]=a*(n-1)+a[::-1]
 count=0;relations=0
 for n,w in sorted(W.items()):
  T.check(w,n)
  for z in (w,w[::-1]):
   x=max(range(n),key=lambda a:z.index(a));y0=min(range(n),key=lambda a:len(z)-1-z[::-1].index(a))
   if x!=y0 or z.index(x)!=n-1 or z[::-1].index(x)!=n-1:continue
   U=tuple(a for a in z if a!=x);m=n-1;P0=U[:-m];Q0=U[m:]
   # Explicit alphabet relabel and universality of both actual projections.
   H=tuple(a for a in range(n) if a!=x)
   for v in (P0,Q0):T.check(tuple(H.index(a) for a in v),m)
   y=P0[m-1];r=z.count(x);s=z.count(y)
   if r<2 or s<3:continue
   w0=[];h=[];t=0
   for a in z:
    if a==x or a==y:w0.append(int(a==y));h.append(t)
    else:t+=1
   C=constraints(n,len(z),r,s,tuple(w0))
   assert C is not None
   lo,hi,E=C
   assert all(a<=b<=c for a,b,c in zip(lo,h,hi))
   for i,j,m,a,b in E:
    assert cut(m,h[i]+a,b-h[j],True),(n,i,j,m,a,b,h)
    relations+=1
   assert solve(C,True) is not None and solve(C,True,True) is not None
   count+=1
 return count,relations
def main():
 a=argparse.ArgumentParser();a.add_argument("out");args=a.parse_args();start=time.monotonic()
 # Recompute the exact original structural bridge (not a conditional
 # assumption f(11)=100). If W117 exists, its x has r=6 and is latest
 # both ways; its two length100 projections must exist.
 n,L=12,117;m=11;A=table(m)
 assert G["preliminary"](n,n,L,F,A)==(6,)
 assert G["preliminary"](n,n,L,F,A,True)==(6,)
 assert L-6-B[11]==11 and B[11]==100 and B[10]==83
 # For an arbitrary pivot in a hypothetical 100-letter word, its
 # first nonpivot prefix is at most 100-r-f(10). No opening cover
 # assumption is used, since a chosen low-count symbol need not be
 # latest-first. Each consecutive gap obeys the cut, and its final
 # prefix is at least f(10). These five exact upper traces rule out r<=5.
 traces=[]
 for r0 in range(1,6):
  total=100-r0; trace=[total-B[10]]
  for _ in range(r0-1):
   trace.append(total-qmin(10,trace[-1]))
  assert trace[-1]<B[10]
  traces.append(trace)
 assert [row[-1] for row in traces]==[16,35,52,68,82]
 print("PASS minimum multiplicity six on eleven labels at length 100",traces,flush=True)
 rows=[]
 for s in (7,8):
  N=6+s;out=[];weak=[];total=0
  for I in itertools.combinations(range(2,N-2),4):
   w=tuple(0 if i in (1,N-2,*I) else 1 for i in range(N))
   assert w.count(0)==6 and w.count(1)==s
   C=constraints(12,117,6,s,w);assert C is not None
   z=solve(C);zz=solve(C,True,True)
   if z is not None or zz is not None:raise AssertionError(("survivor",s,w,z,zz))
   if solve(C,False) is not None:weak.append(w)
   out.append(w);total+=1
  assert total==math.comb(s+2,4)
  print("PASS",s,"all",total,"excluded; weaker scalar survivors",len(weak),flush=True)
  rows.append(dict(y_count=s,total=total,excluded=out,weak_survivors=weak))
 c,d=actual_controls();print("PASS actual bridge controls",c,d,flush=True)
 o=dict(schema="uw12-length117-excluded/v1",pins=PINS,source_sha=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),lower=118,minimum_multiplicity_traces=traces,rows=rows,controls=c,relations=d)
 p=Path(args.out)
 if p.exists():assert json.loads(p.read_text())==json.loads(json.dumps(o))
 else:
  with p.open("x",encoding="utf-8") as f:json.dump(o,f,separators=(",",":"))
 print("PASS f12>=118; sha",hashlib.sha256(p.read_bytes()).hexdigest(),"seconds",round(time.monotonic()-start,3),flush=True)
if __name__=="__main__":main()
