"""Exact joint count relaxation of the six UW11 length-99 profiles.
No order-level feasibility is inferred.  Standard library only.
The old count certificate supplies pinned f-values and its two partition routines.
"""
import argparse, hashlib, importlib.util, itertools, json
from collections import Counter
from functools import lru_cache as cache
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-cut-certificate.py"
PIN="748fa4b44eac782f7940967b9349eddce5a0d2c0d579dd0bcfeaf094a6bd1c23"
if hashlib.sha256(PRE.read_bytes()).hexdigest()!=PIN:raise ValueError("base certificate source changed")
spec=importlib.util.spec_from_file_location("uw_base",PRE)
B=importlib.util.module_from_spec(spec);spec.loader.exec_module(B)
F=B.F
PROFILES=((39,39,24,24),(39,39,24,25),(39,39,25,25),(39,40,24,25),(39,40,25,25),(40,40,25,25))
MASKS={n:tuple(tuple(i for i in range(n) if m>>i&1) for m in range(1<<n)) for n in (9,10)}
def ordered(v):return tuple(sorted(v))
def sub(v,S):return tuple(v[i] for i in S)
def add(a,b):return tuple(x+y for x,y in zip(a,b))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def dec(a,k=1):return tuple(x-k for x in a)
@cache(None)
def C(v):
    # v sorted. Davies' decreasing-first-appearance deletion condition.
    if not B.c2(v):return False
    return len(v)<2 or all(C(ordered(v[:i]+dec(v[i+1:]))) for i in range(len(v)))
@cache(None)
def D(v,end):
    return C(v) and (not end or len(v)<3 or C(dec(v[:-2])))
@cache(None)
def H(v,end=True):
    # Hereditary strengthening: all subsets, via monotonicity and smallest k entries.
    return D(v,end) and (not v or H(v[:-1],end))
@cache(None)
def minimal_bad(v,end):
    n=len(v);masks=MASKS[n];full=(1<<n)-1;bad=[False]*(full+1);out=[]
    for i in range(1,full+1):
        if any(bad[i^(1<<j)] for j in masks[i]):bad[i]=True
        elif not D(sub(v,masks[i]),end):bad[i]=True;out.append(masks[full^i])
    return tuple(out)
def cut(a,b,e1=True,e2=True):
    # If left fails on a minimal subset, right must pass on its complement.
    # H is hereditary, so this is equivalent to all-subset H disjunctions.
    order=tuple(sorted(range(len(a)),key=lambda i:(a[i],i)))
    a,b=sub(a,order),sub(b,order)
    return all(H(ordered(sub(b,S)),e2) for S in minimal_bad(a,e1))
def cut_direct(a,b,e1=True,e2=True):
    n=len(a);ms=MASKS[n];full=(1<<n)-1
    return all(H(ordered(sub(a,S)),e1) or H(ordered(sub(b,ms[full^i])),e2)
               for i,S in enumerate(ms))
def multiset_align(p,q,independent=False):
    # Up to simultaneous relabeling preserving p. No sorted-alignment assumption
    # after this step. Enumerate actual relative labels.
    if independent:
        keys=sorted(set(q));c=Counter(q);v=[]
        def rec(i):
            if i==len(p):yield tuple(v);return
            for x in keys:
                if not c[x] or (i and p[i-1]==p[i] and v[-1]>x):continue
                c[x]-=1;v.append(x)
                yield from rec(i+1)
                v.pop();c[x]+=1
        yield from rec(0)
    else:
        def rec(left,v):
            i=len(v)
            if not left:yield v;return
            for j,x in enumerate(left):
                if j and x==left[j-1]:continue
                if i and p[i-1]==p[i] and v[-1]>x:continue
                yield from rec(left[:j]+left[j+1:],v+(x,))
        yield from rec(q,())
def bounded(lo,hi,s,groups=None,independent=False):
    if any(a>b for a,b in zip(lo,hi)):return
    n=len(lo)
    if independent:
        # Enumerate from right to left, distinct recursion and canonical check.
        low=[0];high=[0]
        for a,b in zip(lo,hi):low.append(low[-1]+a);high.append(high[-1]+b)
        def rec(i,s,v):
            if i<0:
                if not s:yield v
                return
            a=max(lo[i],s-high[i]);b=min(hi[i],s-low[i])
            if groups is not None and i<n-1 and groups[i]==groups[i+1]:b=min(b,v[0])
            for x in range(a,b+1):yield from rec(i-1,s-x,(x,)+v)
        yield from rec(n-1,s,())
    else:
        low=[0]*(n+1);high=[0]*(n+1)
        for i in range(n-1,-1,-1):low[i]=low[i+1]+lo[i];high[i]=high[i+1]+hi[i]
        def rec(i,s,v):
            if i==n:
                if not s:yield v
                return
            a=max(lo[i],s-high[i+1]);b=min(hi[i],s-low[i+1])
            if groups is not None and i and groups[i]==groups[i-1]:a=max(a,v[-1])
            for x in range(a,b+1):yield from rec(i+1,s-x,v+(x,))
        yield from rec(0,s,())
def central(P,Q,independent=False):
    gen=(lambda s:sorted(v for v in B.descending(s,10,s) if v[0]>=3)) if independent else (lambda s:B.parts(s,10,3))
    # Direct all-subset comparison on the small sorted catalogues; actual
    # alignments use the minimal-failure optimisation, then direct audit.
    left=gen(P);right=gen(Q);pairs=[];sorted_pairs=[];alignments=0;endpoint=0
    for p in left:
        for q in right:
            good=cut(p,q)
            if independent and good!=cut_direct(p,q):raise ValueError("sorted cut mismatch")
            if not good:continue
            sorted_pairs.append((p,q))
            for v in multiset_align(p,q,independent):
                alignments+=1
                if not any(x==y==3 for x,y in zip(p,v)):continue
                endpoint+=1
                good=cut(p,v)
                if independent and good!=cut_direct(p,v):raise ValueError("actual cut mismatch")
                if good:pairs.append((p,v))
    return dict(sorted_pairs=sorted(sorted_pairs),alignments=alignments,endpoint_alignments=endpoint,pairs=sorted(pairs))
def outer(p,q,g,k,L,independent):
    h=add(q,g);hi=dec(p);lo=tuple(max(2,x+y-(L-60)) for x,y in zip(p,h));out=[]
    for u in bounded(lo,hi,k,independent=independent):
        r=ordered(add(minus(p,u),h))
        if r[-1]+r[-2]>L-52 or not H(r[:8]):continue
        good=cut(u,h)
        # Direct verification for accepted cuts; rejected cuts have a concrete
        # minimal-failure subset, whose complement fails the hereditary test.
        if independent and good and not cut_direct(u,h):raise ValueError("outer cut mismatch")
        if good:out.append(u)
    return sorted(out)
def endpoint_test(p,q,g,u,v,y,independent=False):
    def delete(a,d=0):return dec(tuple(x for i,x in enumerate(a) if i!=y),d)
    T=add(add(p,q),g)
    if not H(ordered((6,)+delete(T,1)),True) or not H(ordered(delete(T,2)),False):return False
    if not H(ordered(delete(minus(T,v),1))[:7],False):return False
    for a,b in ((delete(u,1),delete(add(q,g))),(delete(p,1),delete(q)),(delete(add(p,g),1),delete(v))):
        good=cut(a,b,False,True)
        if independent and good and not cut_direct(a,b,False,True):raise ValueError("endpoint cut mismatch")
        if not good:return False
    return True
def compute(profile,pairs,independent=False):
    P,Q,c,d=profile
    rows=[];stats=dict(central_alignments=len(pairs),gap_vectors=0,seven_copy_endpoint=0,universal_total=0,left_exists=0,both_exists=0,uv_pairs=0,both_endpoints=0,central_triples=0)
    for p,q in pairs:
        ys0=tuple(i for i in range(10) if p[i]==q[i]==3)
        hi=tuple(min(32-c-y,32-d-x) for x,y in zip(p,q))
        for g in bounded((1,)*10,hi,93-P-Q,tuple(zip(p,q)),independent):
            stats["gap_vectors"]+=1
            ys=tuple(i for i in ys0 if g[i]==1)
            if not ys:continue
            stats["seven_copy_endpoint"]+=1;T=add(add(p,q),g)
            if not H(ordered(dec(T))):continue
            stats["universal_total"]+=1
            us=outer(p,q,g,c,93-c,independent)
            if not us:continue
            stats["left_exists"]+=1
            vs=outer(q,p,g,d,93-d,independent)
            if not vs:continue
            stats["both_exists"]+=1
            got=False
            for u,v in itertools.product(us,vs):
                stats["uv_pairs"]+=1
                y=tuple(i for i in ys if endpoint_test(p,q,g,u,v,i,independent))
                z=tuple(i for i in ys if endpoint_test(q,p,g,v,u,i,independent))
                if not y or not z:continue
                stats["both_endpoints"]+=1;got=True
                rows.append(dict(p=p,q=q,g=g,u=u,v=v,T=T,y=y,z=z))
            if got:stats["central_triples"]+=1
    rows.sort(key=lambda r:tuple(r[k] for k in ("p","q","g","u","v")))
    return dict(profile=profile,stats=stats,rows=rows)
def controls():
    W=tuple(map(int,"01234567890123456780293451670823451960782134506978231405678213904567823109456782301"))
    if len(W)!=83 or not B.earliest_start(tuple(x+1 for x in W),10):raise ValueError("real positive word")
    # Actual universal word and every subset projection; begins in a permutation.
    counts=tuple(W.count(i) for i in range(10))
    if not H(ordered(counts),True):raise ValueError("real positive projection")
    # Published actual complementary 9-cut. The 11-letter side starts with
    # a repeat, so no additional endpoint-permutation assumption.
    P=tuple(map(int,"80123456788"));Q=tuple(map(int,"817562340835716428036574182356740814372568047135286"))
    a=tuple(P.count(i) for i in range(9));b=tuple(Q.count(i) for i in range(9))
    if not cut(a,b,False,False) or not cut_direct(a,b,False,False):raise ValueError("real positive cut")
    if H((2,2,2),False) or H((3,3,3,3),False):raise ValueError("negative capacity")
    # Negative bounded domain and alignment controls.
    if tuple(bounded((2,2),(2,2),3)):raise ValueError("impossible sum accepted")
    p=(3,3,4,4);q=(3,3,4,4)
    if sorted(multiset_align(p,q))!=sorted(multiset_align(p,q,True)):raise ValueError("alignment control")
    return "PASS"
def main():
    parser=argparse.ArgumentParser();parser.add_argument("mode",choices=("generate","verify"));parser.add_argument("output");parser.add_argument("--profile",type=int,choices=range(6));a=parser.parse_args()
    target=Path(a.output);independent=a.mode=="verify"
    chosen=PROFILES if a.profile is None else (PROFILES[a.profile],)
    catalogs={};cases=[]
    for profile in chosen:
        key=profile[:2]
        if key not in catalogs:catalogs[key]=central(*key,independent)
        res=compute(profile,catalogs[key]["pairs"],independent);cases.append(res)
        print(json.dumps({"profile":profile,**res["stats"]}),flush=True)
    obj=dict(schema="uw11-joint-refinement-v1",base_sha256=PIN,source_sha256=hashlib.sha256(Path(__file__).read_bytes()).hexdigest(),controls=controls(),central=[dict(budget=k,**v) for k,v in sorted(catalogs.items())],cases=cases)
    canonical=json.loads(json.dumps(obj))
    if independent:
        stored=json.loads(target.read_text(encoding="utf-8"))
        if stored!=canonical:raise ValueError("certificate content or exhaustive enumeration mismatch")
        # Mutation controls: lost surviving row, wrong count, changed label vector.
        import copy
        for kind in ("row","count","label"):
            tampered=copy.deepcopy(stored);c=next((x for x in tampered["cases"] if x["rows"]),None)
            if kind=="row" and c is not None:c["rows"].pop()
            elif kind=="count" or c is None:tampered["cases"][0]["stats"]["gap_vectors"]+=1
            else:c["rows"][0]["g"][0]+=1
            if tampered==canonical:raise ValueError("tamper accepted "+kind)
        print("PASS independent replay; 3 tamper controls rejected",flush=True)
    else:
        with target.open("x",encoding="utf-8") as f:json.dump(canonical,f,separators=(",",":"))
    print("certificate_sha256",hashlib.sha256(target.read_bytes()).hexdigest(),flush=True)
if __name__=="__main__":main()
