"""Record a construction only after independent binary row-span and column checks."""
import json
from collections import Counter
from pathlib import Path
from gate4_audit import words

ROOT=Path(__file__).resolve().parent
def verify(g,source):
    assert len(g)==9 and all(len(r)==75 and set(r)<={0,1} for r in g)
    cols=[sum(r[j]<<i for i,r in enumerate(g)) for j in range(75)]
    assert 0 not in cols and len(set(cols))==75
    w=words(g)
    a=Counter(x.bit_count() for x in w[1:])
    assert len(set(w))==512 and min(a)==34 and all(k%2==0 for k in a)
    support=next(x for x in w if x.bit_count()==34)
    i=(support&-support).bit_length()-1
    h=[r[:i]+r[i+1:] for r in g]
    v=words(h)
    b=Counter(x.bit_count() for x in v[1:])
    assert len(set(v))==512 and min(b)==33
    data=dict(source=source,generator75=g,generator74=h,punctured_index=i,weights75=a,weights74=b,
              rank75=9,rank74=9,checked_nonzero_each=511)
    path=ROOT/"gate7_witness.json"
    if not path.exists(): path.write_text(json.dumps(data,indent=1)+"\n")
