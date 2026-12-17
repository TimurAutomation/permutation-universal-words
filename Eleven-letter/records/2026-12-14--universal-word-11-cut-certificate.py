"""One-off exact count-cut certificate, not a word-order or Lean solver.
Usage: py -3 -B <this-file> generate <new.json>
       py -3 -B <this-file> verify <new.json>
All arithmetic integral. Source W11: OEIS A062714/a062714_1.txt (Kumar Aman).
"""
import json, sys, hashlib
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path
F=(0,1,3,7,12,19,28,39,52,66,83)
M=10
FULL=(1<<M)-1
CUTS=((28,49),(25,52),(24,53),(38,39),(36,40),(23,54),(22,55),(21,56))
W=(1,2,3,4,5,6,7,8,9,10,11,3,2,1,4,5,8,7,6,9,2,10,3,11,1,4,7,5,8,2,6,9,3,10,4,1,11,5,7,2,8,9,6,3,4,10,1,5,2,7,11,8,3,9,6,4,10,1,2,5,7,3,8,9,11,4,6,2,1,10,5,3,7,9,8,1,4,2,11,6,3,10,5,9,7,4,8,1,2,3,11,6,10,5,7,9,8,1,4,2,3)
SUB=tuple(tuple(i for i in range(M) if mask>>i&1) for mask in range(1<<M))
@lru_cache(None)
def c(v):
    k=len(v)
    if not k:return True
    s=sum(v)
    if min(v)<=0 or s<F[k] or max(v)<k:return False
    if k==1:return True
    a=F[k-1]; m=k-1
    return all(r*(s-r-a+m)>=a+m for r in v)
@lru_cache(None)
def parts(s,k,lo=1):
    if k==0:return ((),) if s==0 else ()
    return tuple((a,)+b for a in range(lo,s//k+1) for b in parts(s-a,k-1,a))
def candidate(s,t):
    return [v for v in parts(s,M) if all(c(v[:k]) for k in range(1,M+1) if t-k<F[M-k])]
@lru_cache(None)
def bad(v):
    b=0
    for i,ix in enumerate(SUB):
        if not c(tuple(v[j] for j in ix)):b|=1<<i
    return b
@lru_cache(None)
def reversed_bad(v):
    b=0
    for i,ix in enumerate(SUB):
        if not c(tuple(v[j] for j in ix)):b|=1<<(FULL^i)
    return b
def build(p,q):
    a,b=candidate(p,q),candidate(q,p)
    bb=[reversed_bad(v) for v in b]
    rows=[]
    for u in a:
        z=bad(u); row=[]
        for v,h in zip(b,bb):
            both=z&h
            if not both:raise RuntimeError(('capacity survivor, not excluded',p,q,u,v))
            row.append((both&-both).bit_length()-1)
        rows.append(row)
    return dict(p=p,q=q,left=a,right=b,masks=rows)

# Independent enumeration: descending partitions with bounded largest part.
# Independent predicate: use sorted min/max and smallest coefficient r.
def descending(s,k,hi):
    if k==0:
        if s==0:yield ()
        return
    for a in range(min(hi,s-k+1),(s+k-1)//k-1,-1):
        for v in descending(s-a,k-1,a):yield v+(a,)
def c2(v):
    k=len(v)
    if k==0:return True
    a=sorted(v); s=sum(a)
    if a[0]<1 or s<F[k] or a[-1]<k:return False
    if k==1:return True
    # r*(s-r-F[k-1]+k-1) is concave in r; its minimum is at an endpoint.
    h=s-F[k-1]+k-1
    return min(a[0]*(h-a[0]),a[-1]*(h-a[-1]))>=F[k-1]+k-1
def candidates2(s,t):
    out=[]
    for v in descending(s,M,s):
        if not any(t-k<F[M-k] and not c2(v[:k]) for k in range(1,M+1)):
            out.append(v)
    return sorted(out)
def verify_case(obj):
    p,q=obj['p'],obj['q']
    a=[tuple(v) for v in obj['left']];b=[tuple(v) for v in obj['right']]
    if a!=candidates2(p,q) or b!=candidates2(q,p):raise ValueError('incomplete or altered vectors')
    if len(obj['masks'])!=len(a):raise ValueError('row count')
    for u,row in zip(a,obj['masks']):
        if len(row)!=len(b):raise ValueError('column count')
        for v,mask in zip(b,row):
            if type(mask)!=int or not 0<=mask<=FULL:raise ValueError('invalid mask')
            # Do not use the producer subset table or cached predicate.
            left=[x for i,x in enumerate(u) if (mask//(2**i))%2]
            right=[x for i,x in enumerate(v) if not (mask//(2**i))%2]
            if c2(left) or c2(right):raise ValueError('bad refutation mask')
    return dict(p=p,q=q,left=len(a),right=len(b),pairs=len(a)*len(b))
def earliest_start(w,n):
    # Independent from source's forward-endpoint DP.
    # B[S] = minimum, over all S-orders, of rightmost greedy start (0 = failure).
    # Starting with letter a before a worst suffix: monotone previous occurrence.
    prev=[[0]*(n+1)]
    for i,a in enumerate(w,1):
        row=prev[-1].copy();row[a]=i;prev.append(row)
    B=[0]*(1<<n);B[0]=len(w)+1
    for mask in range(1,1<<n):
        B[mask]=min(prev[max(B[mask^(1<<(a-1))]-1,0)][a] for a in range(1,n+1) if mask>>(a-1)&1)
    return B[-1]
def direct(w,order):
    j=0
    for a in w:
        if j<len(order) and a==order[j]:j+=1
    return j==len(order)
def missing(w,n):
    # Recover a missing order by recursively taking the worst suffix.
    from bisect import bisect_left
    positions={a:[i+1 for i,b in enumerate(w) if a==b] for a in range(1,n+1)}
    @lru_cache(None)
    def worst(s):
        if not s:return len(w)+1,()
        options=[]
        for a in s:
            j,tail=worst(tuple(x for x in s if x!=a))
            ix=bisect_left(positions[a],j)
            options.append((positions[a][ix-1] if ix else 0,(a,)+tail))
        return min(options)
    j,order=worst(tuple(range(1,n+1)))
    return order if j==0 else ()
def controls():
    if len(W)!=101 or set(W)!=set(range(1,12)) or earliest_start(W,11)<=0:raise ValueError('W11')
    for w,n in [((1,2,3,1,2,1,3),3),((1,2,3),3),((1,2,3,1,2,1,3),4)]:
        expected=all(direct(w,p) for p in permutations(range(1,n+1)))
        if bool(earliest_start(w,n))!=expected:raise ValueError('small word control')
    failures=[]
    for i in range(len(W)):
        d=W[:i]+W[i+1:]
        if earliest_start(d,11)>0:raise ValueError('unexpected 100 witness')
        failures.append(i)
    order=missing(W[:-1],11)
    if not order or direct(W[:-1],order) or not direct(W,order):raise ValueError('missing order control')
    # Actual cut from Davies Lemma 7(b), not merely a feasible count vector.
    P=tuple(map(int,'80123456788'));Q=tuple(map(int,'817562340835716428036574182356740814372568047135286'))
    def signatures(w,alphabet):
        return {s:all(direct(w,p) for p in permutations(s)) for k in range(len(alphabet)+1) for s in combinations(alphabet,k) if k<=2}
    # Check all subsets using reverse DP on relabelled projection (rather than factorial enumeration).
    def univ(w,s):
        if not s:return True
        label={a:i+1 for i,a in enumerate(s)}
        return bool(earliest_start(tuple(label[a] for a in w if a in label),len(s)))
    alphabet=tuple(range(9))
    for k in range(10):
        for s in combinations(alphabet,k):
            other=tuple(a for a in alphabet if a not in s)
            if not univ(P,s) and not univ(Q,other):raise ValueError('real positive cut')
    pp=sorted(P.count(a) for a in alphabet);qq=sorted(Q.count(a) for a in alphabet)
    for k in range(10):
        for ss in combinations(range(9),k):
            if not c2([pp[i] for i in ss]) and not c2([qq[i] for i in range(9) if i not in ss]):raise ValueError('alignment positive control')
    # Boundary count-survivor controls (not actual complementary words).
    survivors=[((1,2,2,2,2,2,3,3,3,5),(3,4,4,4,5,5,6,6,6,10)),((2,2,3,3,3,4,4,4,4,10),(2,2,3,3,3,4,4,4,4,10))]
    for a,b in survivors:
        for i in range(1<<M):
            if not c2([a[j] for j in range(M) if i>>j&1]) and not c2([b[j] for j in range(M) if not i>>j&1]):raise ValueError('boundary control')
    return {'w11_length':len(W),'w11_sha256_csv':hashlib.sha256(','.join(map(str,W)).encode()).hexdigest(),'worst_latest_start':earliest_start(W,11),'single_deletion_failures':len(failures),'last_deletion_missing_order':order,'davies_real_cut':'PASS','boundary_capacity_survivors':'PASS','small_direct_controls':'PASS'}
def main():
    mode,filename=sys.argv[1:];path=Path(filename)
    if mode=='generate':
        obj={'schema':'uw11-cut-capacity-v1','f':F,'cases':[build(p,q) for p,q in CUTS]}
        with path.open('x',encoding='utf-8') as fp:json.dump(obj,fp,separators=(',',':'))
        print('generated',path,'sha256',hashlib.sha256(path.read_bytes()).hexdigest())
    elif mode=='verify':
        obj=json.loads(path.read_text(encoding='utf-8'))
        if obj['schema']!='uw11-cut-capacity-v1' or tuple(obj['f'])!=F or tuple((x['p'],x['q']) for x in obj['cases'])!=CUTS:raise ValueError('wrong scope')
        result=[verify_case(case) for case in obj['cases']]
        # Negative controls for actual certificate: altered mask, omitted vector, omitted row.
        import copy
        for kind in ('mask','vector','row'):
            x=copy.deepcopy(obj['cases'][0])
            if kind=='mask':x['masks'][0][0]=0
            elif kind=='vector':x['left'].pop()
            else:x['masks'].pop()
            try:verify_case(x)
            except ValueError:pass
            else:raise ValueError('tamper accepted: '+kind)
        print(json.dumps({'status':'PASS','cuts':result,'total_pairs':sum(x['pairs'] for x in result),'controls':controls(),'negative_certificate_mutations':3,'certificate_sha256':hashlib.sha256(path.read_bytes()).hexdigest(),'script_sha256':hashlib.sha256(Path(__file__).read_bytes()).hexdigest()},indent=2))
    else:raise ValueError(mode)
if __name__=='__main__':main()
