"""Try rank-one four-column exchanges from the current catalog."""
import json
import os
import subprocess
from pathlib import Path

root = Path(__file__).resolve().parent
os.chdir(root)
subprocess.run(["g++","-std=c++20","-O3","-march=native","gate6_switch.cpp","-o","gate6_switch"],
               env={**os.environ,"TMPDIR":str(root)},check=True)
seeds=json.loads(Path("gate6_catalog.json").read_text())["seeds"]
seeds=seeds[:next((i for i,s in enumerate(seeds) if len(s["discovery"].get("removed",[]))==4),len(seeds))]
payload=str(len(seeds))+"\n"+"".join(" ".join(map(str,s["columns"]))+"\n" for s in seeds)
proc=subprocess.run(["./gate6_switch"],input=payload,text=True,capture_output=True,check=True)
new=[]
for line in proc.stdout.splitlines():
    i,p,*removed=map(int,line.split())
    parent=seeds[i]
    cols=parent["columns"].copy()
    added=[v^p for v in removed]
    for v in removed: cols.remove(v)
    new.append(dict(columns=sorted(cols+added),
                    discovery=dict(parent=parent["seed_id"],removed=removed,added=added,translation=p)))
Path("gate6_switch_candidates.json").write_text(json.dumps(new,indent=1)+"\n")
print(len(new),"new classes")
