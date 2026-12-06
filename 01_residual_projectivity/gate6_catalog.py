"""Reconstruct the eligible length-40 seed catalog from exact local exchanges."""
import json
import subprocess
from collections import Counter
from pathlib import Path
from functools import reduce
from operator import xor

ROOT = Path(__file__).resolve().parent
CAT = ROOT / 'gate6_catalog.json'
FIFTH = [1,2,4,8,16,32,33,34,39,41,42,44,45,49,50,52,54,56,59,61,62,63,64,64,95,99,100,101,102,104,107,110,111,112,115,117,119,121,122,124]

def checked(seed_id, columns, discovery):
    columns = sorted(columns)
    assert len(columns) == 40 and all(0 < c < 128 for c in columns)
    assert max(Counter(columns).values()) <= 2
    rows = [sum(((v>>i)&1)<<j for j,v in enumerate(columns)) for i in range(7)]
    span = [0]
    for row in rows:
        span += [w^row for w in span]
    wt = Counter(w.bit_count() for w in span[1:])
    assert len(set(span)) == 128 and min(wt) == 18 and all(w%2==0 for w in wt)
    hull_size = sum(all((w&r).bit_count()%2 == 0 for r in rows) for w in span)
    h = hull_size.bit_length()-1
    assert 1<<h == hull_size
    return dict(seed_id=seed_id, columns=columns, hull=h, weight_enumerator=dict(sorted(wt.items())),
                rank=7, minimum_distance=18, eligible=True, discovery=discovery)

def save(data):
    pending = CAT.with_suffix('.pending')
    data['hull_counts'] = dict(sorted(Counter(s['hull'] for s in data['seeds']).items()))
    pending.write_text(json.dumps(data,indent=1)+'\n')
    pending.replace(CAT)

def initial():
    seeds = []
    for s in json.loads((ROOT/'gate2_sample.json').read_text())['seeds']:
        c = s['columns'].copy()
        assert c.count(0)==1
        c.remove(0)
        seeds.append(checked(s['id'], c, dict(source='gate2_sample.json')))
    seeds.append(checked('explicit-05', FIFTH, dict(source='supplied matrix')))
    return dict(seeds=seeds, closed23=[], published_hulls={"1":33,"3":62,"5":77})

def close23():
    data=json.loads(CAT.read_text())
    for i,seed in enumerate(data['seeds']):
        name=seed['seed_id']
        if name in data['closed23']:
            continue
        payload = [f"{len(data['seeds'])} {i}"] + [' '.join(map(str,s['columns'])) for s in data['seeds']]
        proc=subprocess.run(['./gate6_exchange'],input='\n'.join(payload)+'\n',cwd=ROOT,
                            check=True,capture_output=True,text=True)
        accepted={}
        for line in proc.stdout.splitlines():
            marker, size, *tail=line.split()
            n=int(size)
            vals=list(map(int,tail))
            if marker=='C':
                accepted[n]=vals[0]
            else:
                assert marker=='N' and len(vals)==2*n and reduce(xor,vals)==0
                rm,add=vals[:n],vals[n:]
                columns=seed['columns'].copy()
                for v in rm:
                    columns.remove(v)
                columns.extend(add)
                new_id=f"S{len(data['seeds'])+1:03}"
                data['seeds'].append(checked(new_id,columns,dict(parent=name,removed=rm,added=add)))
        assert set(accepted)=={2,3}
        seed['two_three_exchange_neighbors']=accepted
        data['closed23'].append(name)
        save(data)
        print(name,len(data['seeds']),data['hull_counts'],flush=True)

if __name__ == '__main__':
    import argparse
    p=argparse.ArgumentParser()
    p.add_argument('--init', action='store_true')
    args=p.parse_args()
    if not CAT.exists():
        save(initial())
    if not args.init:
        close23()
