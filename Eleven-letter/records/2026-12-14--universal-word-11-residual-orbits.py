"""Canonical remaining templates, including fixed endpoint labels and reversal."""
import argparse,hashlib,itertools,json
from pathlib import Path
HERE=Path(__file__).parent
CP=HERE/"2026-12-14--universal-word-11-joint-refinement-certificate.json"
WP=HERE/"2026-12-14--universal-word-11-window-proof-v2.json"
PINS=("e72d73a7fa505bc10a3dea36b371dc4eea1d75e882907408da56322a9be3faa9","b56c2b1e085d13ce33ea1a2640fbc3171ba2624a2b207e04dd80a3c08c2a3227")
def load(p,pin):
    if hashlib.sha256(p.read_bytes()).hexdigest()!=pin:raise ValueError("input pin")
    return json.loads(p.read_text(encoding="utf-8"))
def columns(row,y,z):
    p,q,g,u,v=(row[k] for k in ("p","q","g","u","v"))
    return [(u[i]-1,p[i]-u[i],g[i],q[i]-v[i],v[i]-1,int(i==y),int(i==z)) for i in range(10)]
def rev(c):
    return (*c[:5][::-1],c[6],c[5])
def key(c):
    return min(tuple(sorted(c)),tuple(sorted(map(rev,c))))
def main():
    a=argparse.ArgumentParser();a.add_argument("output");args=a.parse_args()
    joint,proof=load(CP,PINS[0]),load(WP,PINS[1])
    groups={}
    for i,j,y,z in proof["remaining"]:
        row=joint["cases"][i]["rows"][j]
        c=columns(row,y,z)
        if any(min(col[:5])<1 for col in c) or tuple(map(sum,zip(*c)))!=(15,15,13,15,15,1,1):raise ValueError("bad profile")
        k=key(c);groups.setdefault(k,[]).append((i,j,y,z))
    # Independent equivalence: each group can be matched by a letter bijection
    # either directly or after reversal, with both endpoint roles preserved.
    for k,members in groups.items():
        for i,j,y,z in members:
            c=columns(joint["cases"][i]["rows"][j],y,z)
            if sorted(c)!=list(k) and sorted(rev(v) for v in c)!=list(k):raise ValueError("orbit mismatch")
    if sum(map(len,groups.values()))!=len(proof["remaining"]):raise ValueError("coverage")
    obj=dict(schema="uw11-residual-orbits-v1",input_pins=PINS,classes=[dict(columns=k,representative=v[0],members=v) for k,v in sorted(groups.items())])
    with Path(args.output).open("x",encoding="utf-8") as f:json.dump(obj,f,separators=(",",":"))
    print(json.dumps({"input":len(proof["remaining"]),"classes":len(groups),"sizes":[len(x) for x in groups.values()],"representatives":[v[0] for v in groups.values()]}))
if __name__=="__main__":main()
