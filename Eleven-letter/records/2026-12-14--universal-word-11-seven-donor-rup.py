"""Independent exact proof of the sole external frequency profile
(4,4,6,6,6,6,7), using explicit endpoint enumeration and a token-order CNF.
Proofs are positive RUP and checked independently by propagation.
No smaller excluded-profile catalogue is used.
"""
import argparse,hashlib,importlib.util,itertools,json,sys
from functools import lru_cache as cache
from pathlib import Path
HERE=Path(__file__).parent
PRE=HERE/"2026-12-14--universal-word-11-window-proof.py"
sp=importlib.util.spec_from_file_location("uw_wp",PRE); WP=importlib.util.module_from_spec(sp);sp.loader.exec_module(WP)
V=(4,4,6,6,6,6,7);N=7;FULL=127
F=(0,1,3,7,12,19,28,39)
SUB=tuple(tuple(i for i in range(N) if m>>i&1) for m in range(1<<N))
def subm(m):
    s=m
    while True:
        yield s
        if not s:break
        s=(s-1)&m
def necessary(v):
    return WP.hereditary(tuple(sorted(v)),False)
def one(x):return tuple(int(i==x) for i in range(N))
def minus(a,b):return tuple(x-y for x,y in zip(a,b))
def selected(a,m):return tuple(a[i] for i in SUB[m])
def endpoint_shapes():
    # The first/last-new letter has count <=5, hence is 0 or 1.
    # Through that letter all symbols occur, with at most one duplicate.
    # All endpoint pairs are generated, then quotiented by full columns.
    e=[]
    for x in range(N):
        slack=sum(V)-V[x]-(N-1)-F[N-1]
        if slack<0:continue
        for d in (-1,*range(N)):
            if d==x or (d!=-1 and slack<1):continue
            w=tuple(1+int(i==d) for i in range(N))
            ds=(1<<x,)+tuple((1<<a)|(1<<b) for a,b in itertools.combinations([i for i in range(N) if i!=x and w[i]==1],2))
            e.append((x,w,ds))
    seen=set();rejected=[];kept=[]
    for (x,l,ld),(y,r,rd) in itertools.product(e,repeat=2):
        c=tuple(sorted((V[i],int(x==i),l[i],int(y==i),r[i]) for i in range(N)))
        key=min(c,tuple(sorted((v,j,b,i,a) for v,i,a,j,b in c)))
        if key in seen:continue
        seen.add(key)
        # Reconstruct from canonical columns, with local counts in that labeling.
        v=tuple(t[0] for t in key);x=next(i for i,t in enumerate(key) if t[1]);y=next(i for i,t in enumerate(key) if t[3])
        l=tuple(t[2] for t in key);r=tuple(t[4] for t in key)
        ld=(1<<x,)+tuple((1<<a)|(1<<b) for a,b in itertools.combinations([i for i in range(N) if i!=x and l[i]==1],2))
        rd=(1<<y,)+tuple((1<<a)|(1<<b) for a,b in itertools.combinations([i for i in range(N) if i!=y and r[i]==1],2))
        mid=minus(minus(v,l),r)
        fail=None
        if min(mid)<0:fail=("negative",)
        else:
            for tag,w,ds in (("left",l,ld),("right",r,rd)):
                for s in ds:
                    if not necessary(selected(minus(v,w),FULL^s)):fail=(tag,s);break
                if fail:break
            if not fail:
                for a,b in itertools.product(ld,rd):
                    if not a&b and not necessary(selected(mid,FULL^a^b)):fail=("middle",a,b);break
        if fail:rejected.append(dict(columns=key,reason=fail));continue
        B=(minus(l,one(x)),one(x),mid,one(y),minus(r,one(y)))
        kept.append(dict(columns=key,blocks=B,x=x,y=y))
    kept.sort(key=lambda t:t["columns"]);rejected.sort(key=lambda t:t["columns"])
    return dict(raw_ends=len(e),total=len(seen),rejected=rejected,kept=kept)
class CNF:
    def __init__(self,B,n=N):
        self.B=B;self.n=n;self.var=1;self.clauses=[]
        self.letter=[];self.block=[];self.groups=[[] for _ in range(n)]
        for b,row in enumerate(B):
            for a,c in enumerate(row):
                for _ in range(c):
                    self.groups[a].append(len(self.letter));self.letter.append(a);self.block.append(b)
        L=len(self.letter);self.before=[[ -1 for _ in range(L)] for _ in range(L)]
        for i,j in itertools.combinations(range(L),2):
            v=self.fresh() if self.block[i]==self.block[j] and self.letter[i]!=self.letter[j] else 1
            self.before[i][j]=v;self.before[j][i]=-v
        for b in range(len(B)):
            ids=[i for i,k in enumerate(self.block) if k==b]
            for i,j,k in itertools.combinations(ids,3):
                a,d,c=self.before[i][j],self.before[j][k],self.before[i][k]
                self.add((-a,-d,c));self.add((a,d,-c))
    def fresh(self):self.var+=1;return self.var
    def add(self,x):
        x=set(x)
        if 1 in x or any(-i in x for i in x):return
        x.discard(-1);self.clauses.append(tuple(sorted(x)))
    def and_(self,a,b):
        if a==-1 or b==-1:return -1
        if a==1:return b
        if b==1:return a
        z=self.fresh();self.add((-z,a));self.add((-z,b));return z
    @cache(None)
    def U(self,reverse,lo,hi,endpoint,mask):
        # A true literal guarantees every permutation of mask strictly
        # before endpoint in the reading direction within the region.
        if not mask:return 1
        be=self.block[endpoint]
        low,high=(be,hi) if reverse else (lo,be)
        S=[a for a in range(self.n) if mask>>a&1]
        counts=[sum(self.B[b][a] for b in range(low,high+1)) for a in S]
        if min(counts)<=0 or (len(S)<len(F) and sum(counts)<F[len(S)]) or max(counts)<len(S):return -1
        req=[]
        for a in S:
            smaller=mask^(1<<a);opts=[]
            # Last guaranteed candidate dominates all earlier ones.
            prev=[]
            group=self.groups[a][::-1] if reverse else self.groups[a]
            for q in group:
                if not lo<=self.block[q]<=hi:continue
                rel=self.before[endpoint][q] if reverse else self.before[q][endpoint]
                if rel==-1:continue
                if rel==1:prev=[]
                prev.append((q,rel))
            for q,rel in prev:
                z=self.and_(rel,self.U(reverse,lo,hi,q,smaller))
                if z==1:opts=[1];break
                if z!=-1:opts.append(z)
            if opts==[1]:continue
            if not opts:return -1
            req.append(opts)
        if not req:return 1
        if len(req)==1 and len(req[0])==1:return req[0][0]
        u=self.fresh()
        for opts in req:self.add((-u,*opts))
        return u
    def require(self,lo,hi,mask,pivot=None):
        if pivot is None:
            pivot=min((i for i in range(self.n) if mask>>i&1),key=lambda a:sum(self.B[b][a] for b in range(lo,hi+1)))
        if not mask>>pivot&1:raise ValueError("pivot scope")
        p=[i for i in self.groups[pivot] if lo<=self.block[i]<=hi]
        if not p:self.add(());return
        rest=mask^(1<<pivot)
        self.add((self.U(True,lo,hi,p[0],rest),))
        self.add((self.U(False,lo,hi,p[-1],rest),))
        for a,b in zip(p,p[1:]):
            for s in subm(rest):
                self.add((self.U(False,lo,hi,a,s),self.U(True,lo,hi,b,rest^s)))
    def digest(self):
        return hashlib.sha256(("p cnf %s %s\n"%(self.var,len(self.clauses))+"".join(" ".join(map(str,c))+" 0\n" for c in self.clauses)).encode()).hexdigest()
    def word(self,model):
        pos=set(model);ids=list(range(len(self.letter)))
        def rank(i):return sum((self.before[j][i]==1 or self.before[j][i] in pos) for j in ids if j!=i)
        return tuple(self.letter[i]+1 for i in sorted(ids,key=rank))
def formula(t):
    m=CNF(t["blocks"]);x,y=t["x"],t["y"]
    m.require(0,4,FULL,x);m.require(2,4,FULL^(1<<x));m.require(0,2,FULL^(1<<y))
    if x!=y:m.require(2,2,FULL^(1<<x)^(1<<y))
    return m
def solver_import():
    root=HERE.parent.parent
    sys.path.insert(0,str(root/".tools/pysat-1.9.dev25"))
    from pysat.solvers import Glucose4,Minisat22
    return Glucose4,Minisat22
def rup(clauses,claims):
    _,Minisat22=solver_import()
    if not claims or claims[-1]:raise ValueError("missing empty")
    with Minisat22(bootstrap_with=clauses) as s:
        for i,c in enumerate(claims):
            if 0 in c or any(-x in c for x in c):raise ValueError("bad claim")
            ok,_=s.propagate(assumptions=[-x for x in c])
            if ok:raise ValueError("non-RUP clause "+str(i))
            s.add_clause(c)
def controls():
    G,M=solver_import()
    # Actual universal length-7 word on 3 letters (fixed blocks).
    w=(0,1,2,0,1,0,2)
    B=tuple(tuple(int(i==a) for i in range(3)) for a in w)
    p=CNF(B,3);p.require(0,len(B)-1,7)
    with M(bootstrap_with=p.clauses) as s:
        if not s.solve():raise ValueError("positive word rejected")
    # Negative fixed word; deliberately insufficient permutations.
    B=tuple(tuple(int(i==a) for i in range(3)) for a in (0,1,2,0,1,2))
    p=CNF(B,3);p.require(0,len(B)-1,7)
    with M(bootstrap_with=p.clauses) as s:
        if s.solve():raise ValueError("negative word accepted")
    # A simple genuine RUP contradiction and altered false proof.
    rup(((2,),(-2,)),[[]])
    try:rup(((2,),),[[]])
    except ValueError:pass
    else:raise ValueError("false proof accepted")
def main():
    a=argparse.ArgumentParser();a.add_argument("mode",choices=("enum","generate","verify"));a.add_argument("file");a.add_argument("--case",type=int,choices=range(6));a.add_argument("--budget",type=int,default=30000);args=a.parse_args();path=Path(args.file)
    E=endpoint_shapes();cases=E["kept"]
    if len(cases)!=6:raise ValueError("case count")
    if args.mode=="enum":
        with path.open("x",encoding="utf-8") as f:json.dump(E,f,separators=(",",":"))
        print(json.dumps({"raw_ends":E["raw_ends"],"canonical":E["total"],"rejected":len(E["rejected"]),"kept":len(cases)}),flush=True);return
    controls()
    if args.case is None:raise ValueError("specify exact case")
    i=args.case;m=formula(cases[i]);sha=m.digest()
    print(json.dumps(dict(case=i,vars=m.var,clauses=len(m.clauses),cnf_sha256=sha)),flush=True)
    if args.mode=="generate":
        G,_=solver_import()
        with G(bootstrap_with=m.clauses,with_proof=True) as s:
            s.conf_budget(args.budget);res=s.solve_limited()
            if res is None:print("UNKNOWN conflict budget",flush=True);return
            if res:
                w=m.word(s.get_model())
                if not WP.J.B.earliest_start(w,7):raise ValueError("SAT false word")
                print("SAT",w,flush=True);return
            proof=s.get_proof() or []
        claims=[]
        for ln in proof:
            if ln.startswith("d "):continue
            v=list(map(int,ln.split()))
            if not v or v[-1]!=0 or 0 in v[:-1]:raise ValueError("proof format")
            claims.append(v[:-1])
        if not claims or claims[-1]:claims.append([])
        rup(m.clauses,claims)
        obj=dict(schema="uw11-independent-seven-profile-rup-v1",case=i,columns=cases[i]["columns"],cnf_sha256=sha,claims=claims)
        with path.open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
        print("PASS UNSAT RUP",len(claims),hashlib.sha256(path.read_bytes()).hexdigest(),flush=True)
    else:
        obj=json.loads(path.read_text(encoding="utf-8"))
        if obj["schema"]!="uw11-independent-seven-profile-rup-v1" or obj["case"]!=i or obj["cnf_sha256"]!=sha or obj["columns"]!=json.loads(json.dumps(cases[i]["columns"])):raise ValueError("proof scope")
        rup(m.clauses,obj["claims"])
        print("PASS independent RUP",len(obj["claims"]),flush=True)
if __name__=="__main__":main()
