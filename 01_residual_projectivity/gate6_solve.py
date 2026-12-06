"""Gate 6 native projective lift search, one durable JSONL ledger per seed (WSL)."""
import argparse
import fcntl
import json
import os
import time
from collections import Counter, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime
from pathlib import Path

from gate3_driver import ROOT, make_payload, solve
from gate4_audit import words
from gate4_batch import ACCEPTED, complete, emit, read_rows, sha, utc

ORBITS = ROOT / "gate6_orbits"
DECISIONS = ROOT / "gate6_decisions"
FIFTH = "explicit-05"


def write_json(path, data):
    pending = path.with_suffix(".pending")
    pending.write_text(json.dumps(data, separators=(",", ":")) + "\n")
    pending.replace(path)


def verify_sat(columns, lift, key):
    g = lift["generator"]
    assert len(g) == 9 and all(len(r) == 75 and set(r) <= {0,1} for r in g)
    assert g[0] == [1]*34 + [0]*41
    packed = [sum(g[b+1][i]<<b for b in range(8)) for i in range(75)]
    assert packed[34:] == columns and len(set(packed[:34])) == 34
    span = words(g)
    weights75 = Counter(w.bit_count() for w in span[1:])
    assert len(set(span)) == 512 and min(weights75) == 34 and all(w%2 == 0 for w in weights75)
    puncture = g[0].index(1)
    h = [row[:puncture]+row[puncture+1:] for row in g]
    span = words(h)
    weights74 = Counter(w.bit_count() for w in span[1:])
    assert len(set(span)) == 512 and min(weights74) == 33
    write_json(ROOT / "gate6_witness.json", dict(orbit_key=key,generator75=g,rank75=9,
        checked75=511,weights75=weights75,punctured_index=puncture,generator74=h,rank74=9,
        checked74=511,weights74=weights74))


def run(row, limit):
    start = time.perf_counter()
    try:
        return solve(row["columns"], timeout=limit, command=["./gate3_walsh"])
    except Exception as exc:
        return dict(status="ERROR", search_complete=False, error=repr(exc), cpu_seconds=None,
                    wall_seconds=time.perf_counter()-start)


def run_seed(path, jobs, limits, old):
    seed = path.stem
    manifest_sha = sha(path)
    data = json.loads(path.read_text())
    assert data["seed_id"] == seed
    reps = {r["orbit_key"]:r for r in data["representatives"]}
    assert len(reps) == len(data["representatives"])
    if seed == FIFTH:
        assert len(reps) == 28 and Counter(r["orbit_size"] for r in reps.values()) == {60:26,30:2}
    ledger = DECISIONS / (seed + ".jsonl")
    events = read_rows(ledger)
    latest = {}
    for event in events:
        k = event["orbit_key"]
        assert k in reps and event["solver_sha256"] == ACCEPTED and event["manifest_sha256"] == manifest_sha
        assert k not in latest or not complete(latest[k])
        assert event["attempt"] == latest.get(k,{}).get("attempt",0)+1
        latest[k] = event
    summary_path = DECISIONS / (seed + ".summary.json")
    if summary_path.exists():
        earlier = json.loads(summary_path.read_text())
        assert earlier["manifest_sha256"] == manifest_sha
        if earlier["decided"] == len(reps) and len(latest) == len(reps) and all(complete(r) for r in latest.values()):
            return earlier
    started, opened = time.perf_counter(), utc()
    sessions_path = DECISIONS / (seed + ".sessions.jsonl")
    emit(sessions_path,dict(event="start",utc=opened,jobs=jobs,manifest_sha256=manifest_sha,limits=limits))

    def save(k, result, origin, limit):
        record = {**result,"origin":origin,"timeout_seconds":limit,"seed_id":seed,"orbit_key":k,
                  "solver_sha256":ACCEPTED,"manifest_sha256":manifest_sha,"recorded_utc":utc(),
                  "session":opened,"attempt":latest.get(k,{}).get("attempt",0)+1}
        emit(ledger,record)
        latest[k] = record
        events.append(record)

    if seed in old:
        s4, rows4, results4, sha4 = old[seed]
        assert data["columns40"] == [v for v in s4["seed_columns"] if v] and reps.keys() == rows4.keys()
        for k,r in reps.items():
            assert r["columns"] == rows4[k]["columns"] and r["orbit_size"] == rows4[k]["orbit_size"]
            rec = results4[k]
            assert rec["orbit_key"] == k and rec["status"] == "UNSAT" and rec["search_complete"]
            if k not in latest:
                save(k,{f:rec[f] for f in ("status","search_complete","cpu_seconds","wall_seconds")}
                     | {"gate4_results_sha256":sha4,"gate4_origin":rec["origin"]},"gate4",rec["timeout_seconds"])

    sat = any(r.get("verified_sat") for r in latest.values())
    for limit in limits:
        if sat: break
        pending = deque(k for k in reps if k not in latest or
                        (not complete(latest[k]) and latest[k]["timeout_seconds"] < limit))
        if not pending: continue
        print(utc(),seed,"pool",len(pending),"limit",limit,flush=True)
        with ThreadPoolExecutor(max_workers=jobs) as pool:
            running = {}
            while pending or running:
                while pending and len(running)<jobs:
                    k = pending.popleft()
                    running[pool.submit(run,reps[k],limit)] = k
                finished,_ = wait(running,return_when=FIRST_COMPLETED)
                for f in finished:
                    k = running.pop(f)
                    result = f.result()
                    if result["status"] == "SAT":
                        try:
                            verify_sat(reps[k]["columns"],result["lift"],k)
                        except Exception as exc:
                            result.update(status="ERROR",error=f"SAT reconstruction: {exc!r}")
                        else:
                            result["verified_sat"] = True
                            sat = True
                            pending.clear()
                    save(k,result,"fresh",limit)
                    if not complete(result) or sat:
                        print(utc(),k,result["status"],limit,flush=True)
    elapsed = time.perf_counter()-started
    emit(sessions_path,dict(event="finish",session=opened,utc=utc(),seed_wall_seconds=elapsed))
    # Include interrupted sessions up to their latest committed record.
    logs = read_rows(sessions_path)
    finishes = {s["session"]:s["seed_wall_seconds"] for s in logs if s["event"]=="finish"}
    wall = 0
    for s in logs:
        if s["event"] == "start":
            sid = s["utc"]
            endpoint = max((e["recorded_utc"] for e in events if e["session"]==sid),default=sid)
            wall += finishes.get(sid,(datetime.fromisoformat(endpoint)-datetime.fromisoformat(sid)).total_seconds())
    fresh = [r for r in events if r["origin"]=="fresh"]
    unresolved = sorted(k for k in reps if k not in latest or not complete(latest[k]))
    summary = dict(seed_id=seed,solver_sha256=ACCEPTED,manifest_sha256=manifest_sha,orbits=len(reps),
                   decided=len(reps)-len(unresolved),unresolved=unresolved,
                   statuses=dict(Counter(r["status"] for r in latest.values())),
                   fresh_decisions=sum(r["origin"]=="fresh" and bool(complete(r)) for r in latest.values()),
                   reused_decisions=sum(r["origin"]=="gate4" for r in latest.values()),
                   fresh_attempts=dict(Counter(r["status"] for r in fresh)),
                   fresh_native_cpu_seconds=sum(r["cpu_seconds"] or 0 for r in fresh),
                   fresh_attempts_missing_cpu=sum(r["cpu_seconds"] is None for r in fresh),
                   elapsed_active_seconds=wall)
    write_json(summary_path,summary)
    print(utc(),seed,"end",len(latest),"unresolved",len(unresolved),flush=True)
    return summary


def main(args):
    assert ACCEPTED == sha(ROOT/"gate3_walsh")
    DECISIONS.mkdir(exist_ok=True)
    m4 = json.loads((ROOT/"gate4_manifest.json").read_text())
    d4 = json.loads((ROOT/"gate4_results.json").read_text())
    assert d4["solver_sha256"] == ACCEPTED and d4["manifest_sha256"] == sha(ROOT/"gate4_manifest.json")
    lookup = {r["orbit_key"]:r for r in d4["decisions"]}
    sha4 = sha(ROOT/"gate4_results.json")
    old = {s["seed_id"]:(s,{r["orbit_key"]:r for r in m4["representatives"] if r["seed_id"]==s["seed_id"]},
                         lookup,sha4) for s in m4["seeds"]}
    visited = set()
    while True:
        files = sorted(ORBITS.glob("*.json"),key=lambda p:(p.stem!=FIFTH,p.stem not in old,p.stem))
        if FIFTH not in visited:
            files = [p for p in files if p.stem==FIFTH]
        if args.seed:
            if args.seed != FIFTH:
                pilot = json.loads((DECISIONS/(FIFTH+".summary.json")).read_text())
                assert pilot["statuses"] == {"UNSAT":28} and pilot["decided"] == 28
                files = [ORBITS/(args.seed+".json")]
            else: files = [ORBITS/(FIFTH+".json")]
        pending = [p for p in files if p.stem not in visited and p.exists()]
        if not pending:
            end = ROOT/"gate6_orbits_index.json"
            if args.seed or (end.exists() and set(json.loads(end.read_text())["seed_ids"]) == visited):
                return
            time.sleep(2)
            continue
        for path in pending:
            record = run_seed(path,args.jobs,args.limits,old)
            if record["statuses"].get("SAT"): return
            if record["unresolved"]:
                print("Persistent outliers in",path.stem,flush=True)
                if path.stem==FIFTH: raise RuntimeError("Fifth-seed pilot unresolved")
            visited.add(path.stem)
            if args.seed: return


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs",type=int,default=10)
    parser.add_argument("--limits",type=int,nargs="+",default=[90,600,3600])
    parser.add_argument("--seed")
    parser.add_argument("--payload",metavar="ORBIT_KEY")
    args = parser.parse_args()
    if args.payload:
        tag = args.payload.split(":")[0]
        rows = json.loads((ORBITS/(tag+".json")).read_text())["representatives"]
        row = next(r for r in rows if r["orbit_key"]==args.payload)
        print(make_payload(row["columns"],args.limits[0]),end="")
    else:
        if args.jobs<=0 or not args.limits or min(args.limits)<=0 or args.limits!=sorted(set(args.limits)):
            parser.error("positive worker count and increasing positive deadlines required")
        with (ROOT/"gate6_solve.lock").open("a") as lock:
            fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
            main(args)
