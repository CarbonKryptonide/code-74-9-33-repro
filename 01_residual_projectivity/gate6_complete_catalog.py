"""Merge the four-column switches and independently check the final GL(7,2) partition."""
import json
from collections import Counter, defaultdict
from functools import reduce
from operator import xor
from gate6_catalog import CAT, ROOT, checked, initial, save

V = range(128)
DOT = [sum(1 << y for y in V if (v & y).bit_count() % 2) for v in V]

def labels(columns):
    counts = Counter(columns)
    ws = [sum((v & y).bit_count() % 2 for v in columns) for y in V]
    levels = sorted(set(ws))
    masks = [sum(1 << y for y,w in enumerate(ws) if w == k) for k in levels]
    colors = [(v==0, counts[v], tuple((DOT[v]&m).bit_count() for m in masks)) for v in V]
    return (tuple(sorted(Counter(ws).items())),tuple(sorted(colors))),colors

def equivalent(src,dst):
    # Map independent source vectors to independent target vectors. Every
    # new coset must preserve colors, including the input multiplicities.
    fibers = defaultdict(list)
    for v,c in enumerate(dst): fibers[c].append(v)
    span=[0]
    layers=[]
    for j in range(7):
        v=min(set(V)-set(span),key=lambda u:(len(fibers[src[u]]),u))
        coset=[v^u for u in span]
        layers.append((fibers[src[v]],[src[u] for u in coset]))
        span+=coset
    def visit(j,image):
        if j==7: return True
        options,colors=layers[j]
        for v in options:
            if v in image: continue
            new=[v^u for u in image]
            if all(dst[u]==c for u,c in zip(new,colors)) and visit(j+1,image+new): return True
        return False
    return visit(0,[0])

def main():
    data=json.loads(CAT.read_text())
    seeds=data["seeds"]
    if len(seeds)==167:
        assert len(data["closed23"])==167
        candidates=json.loads((ROOT/"gate6_switch_candidates.json").read_text())
        assert len(candidates)==5
        for c in candidates:
            seeds.append(checked(f"S{len(seeds)+1:03}",c["columns"],c["discovery"]))
    assert len(seeds)==172
    supplied=initial()["seeds"]
    seen={}
    by_invariant=defaultdict(list)
    queries=0
    for i,s in enumerate(seeds):
        sid=s["seed_id"]
        assert sid not in seen
        cols=s["columns"]
        d=s["discovery"]
        if i<5: assert supplied[i]["columns"]==cols
        else:
            original=seen[d["parent"]].copy()
            a,b=d["removed"],d["added"]
            assert len(a)==len(b) and reduce(xor,a)==reduce(xor,b)
            for u in a: original.remove(u)
            assert sorted(original+b)==cols
        cert=checked(sid,cols,d)
        assert cert["hull"]==s["hull"] and cert["eligible"] and s["eligible"]
        key,color=labels(cols)
        for previous in by_invariant[key]:
            queries+=1
            assert not equivalent(color,previous),sid
        by_invariant[key].append(color)
        seen[sid]=cols
    assert Counter(s["hull"] for s in seeds)=={1:33,3:62,5:77}
    data["independent_catalog_check"]=dict(classes=172,eligible=172,
        pairs=172*171//2,distinct_invariant_values=len(by_invariant),
        collision_pairs_checked_by_full_linear_map_search=queries,
        published_hull_counts_match=True)
    save(data)
    print(data["independent_catalog_check"])

if __name__=="__main__": main()
