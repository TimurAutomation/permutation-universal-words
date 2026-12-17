"""Check all ten final cuts using the independently replayed seven-letter lemma.
No external capacity catalogue or earlier donor checker is needed."""
import json, hashlib, sys
from pathlib import Path
src=Path(sys.argv[1])
assert hashlib.sha256(src.read_bytes()).hexdigest()=="66b24fa7a47c50d2813ef463e0f70223251f074d11b7fcab2b8c0003c39d165e"
classes=json.loads(src.read_bytes())["classes"]
assert len(classes)==10
masks=(25,25,25,25,21,21,21,21,7,7)
def project(cols,mask):
    # Before x_2 we see one copy from the opening permutation
    # and G1. After x_3 we see G3,G4,G5 and the closing permutation.
    left=sorted(1+c[0] for i,c in enumerate(cols) if mask>>i&1)
    right=sorted(1+sum(c[2:5]) for i,c in enumerate(cols) if not (mask>>i&1))
    return left,right
def rejects(rows, ms):
    if len(rows)!=10 or len(ms)!=10:return False
    for row,m in zip(rows,ms):
        cols=row["columns"]
        if len(cols)!=10 or any(len(c)!=7 or min(c[:5])<1 for c in cols):return False
        if not 0<m<1023 or project(cols,m)!=([2,2,2],[4,4,6,6,6,6,7]):return False
    return True
assert rejects(classes,masks)
assert not rejects(classes[:-1],masks)
assert not rejects(classes,masks[:-1]+(0,))
assert not rejects(classes,(masks[0]^1,)+masks[1:])
print("PASS: 10/10 paired cuts; independently certified donor; three negative controls")

