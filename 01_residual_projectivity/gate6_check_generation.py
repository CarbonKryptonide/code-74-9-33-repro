"""Independently replay all residual partitions and reconcile the dual-distance-two parent count."""
import json
import time
from collections import Counter
from gate6_audit import ROOT, digest, load, partition

def main():
    start=time.monotonic()
    index=load("gate6_orbits_index.json")
    seeds=load("gate6_catalog.json")["seeds"]
    assert len(seeds)==172 and [s["seed_id"] for s in seeds]==index["seed_ids"]
    normalized=orbits=0
    checks=[]
    for s,info in zip(seeds,index["seeds"],strict=True):
        path="gate6_orbits/"+s["seed_id"]+".json"
        m=load(path)
        reps=partition(s,m,True)
        assert info=={k:m[k] for k in info} and reps
        orbits+=len(reps)
        normalized+=m["normalized_extensions"]
        checks.append(dict(seed_id=s["seed_id"],manifest_sha256=digest(path),orbits=len(reps)))
    assert normalized==index["normalized_extensions"] and orbits==index["exact_orbits"]
    out=load("gate6_parent_count_witness.json")
    cols=out["columns42"]
    freq=Counter(cols)
    weights=Counter(sum((v&y).bit_count()%2 for v in cols) for y in range(1,256))
    assert len(cols)==42 and 0 not in freq and sorted(freq.values())==[1]*38+[2]*2
    assert min(weights)==18 and all(w%2==0 for w in weights)
    assert dict(weights)=={int(k):n for k,n in out["weights"].items()}
    assert orbits+1==352798
    audit=dict(eligible_seeds=len(seeds),normalized_extensions=normalized,exact_orbits=orbits,
               two_pair_parent_classes_witnessed=1,published_dual_distance_two_total=352798,
               elapsed_seconds=time.monotonic()-start,manifests=checks)
    (ROOT/"gate6_generation_audit.json").write_text(json.dumps(audit,indent=1)+"\n")
    print({k:v for k,v in audit.items() if k!="manifests"})

if __name__=="__main__": main()
