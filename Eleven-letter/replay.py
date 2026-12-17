import json, sys, bisect, subprocess, tempfile, hashlib
from pathlib import Path
p=Path(__file__).resolve().parent/'records'
prefix='2026-12-14--universal-word-11-'
word=(1,2,3,4,5,6,7,8,9,10,11,3,2,1,4,5,8,7,6,9,2,10,3,11,1,4,7,5,8,2,6,9,3,10,4,1,11,5,7,2,8,9,6,3,4,10,1,5,2,7,11,8,3,9,6,4,10,1,2,5,7,3,8,9,11,4,6,2,1,10,5,3,7,9,8,1,4,2,11,6,3,10,5,9,7,4,8,1,2,3,11,6,10,5,7,9,8,1,4,2,3)
def finish(w,n=11):
    pos=[[i for i,a in enumerate(w,1) if a==b]+[len(w)+1] for b in range(1,n+1)]
    f=[0]*(1<<n)
    for s in range(1,len(f)):
        f[s]=max(a[min(bisect.bisect_right(a,f[s^(1<<j)]),len(a)-1)] for j,a in enumerate(pos) if s>>j&1)
    return f[-1]
assert len(word)==101 and set(word)==set(range(1,12))
assert finish(word)<=101 and finish(word[::-1])<=101 and finish(word[:-1])==101
print(f'W101 PASS: forward={finish(word)}, reverse={finish(word[::-1])}; deletion rejected',flush=True)
def run(script,*args):
    subprocess.run([sys.executable,'-B',p/(prefix+script+'.py'),*(str(x) for x in args)],check=True)
if len(sys.argv)>1 and sys.argv[1]=='--witness-only':
    sys.exit(0)
for script, cert in [('cut-certificate','cut-certificate'),('min-three-cut','min-three-cut-certificate'),('composite-pivot','nine-cut-certificate'),('joint-refinement','joint-refinement-certificate'),('window-proof','window-proof-v2')]:
    run(script,'verify',p/(prefix+cert+'.json'))
with tempfile.TemporaryDirectory() as td:
    dest=Path(td)/'receipt.json'
    run('residual-orbits',dest)
    a=json.loads(dest.read_bytes()); b=json.loads((p/(prefix+'residual-orbits.json')).read_bytes())
    assert a==b, 'Residual orbit catalogue changed'
    run('seven-donor-coverage',Path(td)/'coverage.json')
    for i in range(6):
        run('seven-donor-rup','verify',p/(prefix+f'seven-donor-case{i}.json'),'--case',str(i))
subprocess.run([sys.executable,'-B',Path(__file__).with_name('verify-final-cuts.py'),p/(prefix+'residual-orbits.json')],check=True)
print('All length-99 replay stages PASS without external capacity catalogue',flush=True)
