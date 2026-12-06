"""Checkpoint the projective-parent family using the accepted Gate 3 solver under WSL."""

import argparse
import fcntl
import json
import os
from collections import Counter, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime
from time import perf_counter

from gate3_driver import ROOT, make_payload, solve
from gate4_batch import ACCEPTED, complete, emit, read_rows, sha, utc

MANIFEST = ROOT / "gate5_manifest.json"
MAPPINGS = ROOT / "gate5_pilots.json"
ATTEMPTS = ROOT / "gate5_attempts.jsonl"
SESSIONS = ROOT / "gate5_sessions.jsonl"
PILOTS = ROOT / "gate3_benchmark.json"


def run_one(row, limit):
    started = perf_counter()
    try:
        result = solve(row["columns"], timeout=limit, projective=True, minimum_distance=34,
                       command=["./gate3_walsh"])
    except Exception as exc:
        # Keep a failed case on record so a larger-budget retry or inspection can resolve it.
        result = {"status": "ERROR", "search_complete": False, "error": repr(exc),
                  "cpu_seconds": None, "wall_seconds": perf_counter() - started}
    return {**result, "origin": "fresh", "timeout_seconds": limit}


def main(args):
    started, opened = perf_counter(), utc()
    pilot = json.loads(PILOTS.read_text())
    assert sha(ROOT / "gate3_walsh") == pilot["environment"]["build"]["binary_sha256"] == ACCEPTED
    manifest = json.loads(MANIFEST.read_text())
    reps = manifest["representatives"]
    by_key = {r["orbit_key"]: r for r in reps}
    assert len(manifest["parents"]) == 75 and len(reps) == len(by_key) == 2890
    assert sum(len(r["orbit_members"]) for r in reps) == 3150
    mappings = json.loads(MAPPINGS.read_text())["mappings"]
    pilot_ids = {m["orbit_key"]: m["pilot_id"] for m in mappings}
    assert len(pilot_ids) == len(set(pilot_ids.values())) == len(mappings)
    assert set(pilot_ids) <= by_key.keys()
    eligible = {f"{prefix}{i:02d}" for prefix in ("R","P") for i in range(1,13)}
    assert set(pilot_ids.values()) <= eligible
    archive = {r["id"]: r for r in pilot["records"] if r["id"] in eligible}
    identity = dict(manifest_sha256=sha(MANIFEST), mappings_sha256=sha(MAPPINGS),
                    solver_sha256=ACCEPTED, archive_sha256=sha(PILOTS))
    attempts = read_rows(ATTEMPTS)
    latest = {}
    for a in attempts:
        k = a["orbit_key"]
        assert all(a[f] == v for f,v in identity.items())
        assert by_key[k]["parent_id"] == a["parent_id"] and a["pilot_id"] == pilot_ids.get(k)
        assert k not in latest or not complete(latest[k])
        assert a["attempt"] == latest.get(k, {}).get("attempt", 0) + 1
        latest[k] = a
    emit(SESSIONS, {"event": "start", "session": opened, "utc": opened, "jobs": args.jobs,
                    "limits": args.limits, "allowed_cpus": sorted(os.sched_getaffinity(0)),
                    "checkpoint_rows": len(attempts), **identity})

    def save(k, fields):
        record = {**identity, "session": opened, "orbit_key": k, "parent_id": by_key[k]["parent_id"],
                  "pilot_id": pilot_ids.get(k), "attempt": latest.get(k, {}).get("attempt", 0) + 1,
                  "recorded_utc": utc(), **fields}
        emit(ATTEMPTS, record)
        attempts.append(record)
        latest[k] = record

    for k, name in pilot_ids.items():
        archived = archive[name]
        if k not in latest and archived["status"] == "UNSAT" and archived["search_complete"]:
            save(k, {**archived, "origin": "reused",
                     "timeout_seconds": pilot["environment"]["native_deadline_seconds"]})
    sat = any(r.get("verified_sat") for r in latest.values())
    for limit in args.limits:
        if sat:
            break
        pending = deque(k for k in by_key if k not in latest or
                        (not complete(latest[k]) and latest[k]["timeout_seconds"] < limit))
        print(utc(), "pending", len(pending), "limit", limit, flush=True)
        with ThreadPoolExecutor(max_workers=args.jobs) as pool:
            running = {}
            while pending or running:
                while pending and len(running) < args.jobs:
                    k = pending.popleft()
                    running[pool.submit(run_one, by_key[k], limit)] = k
                finished, _ = wait(running, return_when=FIRST_COMPLETED)
                for future in finished:
                    k = running.pop(future)
                    result = future.result()
                    if result["status"] == "SAT":
                        from gate5_audit import verify_sat
                        try:
                            verify_sat(by_key[k]["columns"], result["lift"], k)
                        except Exception as exc:
                            result.update(status="ERROR", error=f"Independent witness check: {exc!r}")
                        else:
                            result["verified_sat"] = True
                            sat = True
                            pending.clear()
                    save(k, result)
                    if not complete(result) or sat or len(latest) % 250 == 0:
                        print(utc(), k, result["status"], len(latest), flush=True)
    elapsed, closed = perf_counter()-started, utc()
    emit(SESSIONS, {"event": "finish", "session": opened, "utc": closed, "wall_seconds": elapsed,
                    "checkpoint_rows": len(attempts), **identity})
    log = read_rows(SESSIONS)
    fresh = [r for r in attempts if r["origin"] == "fresh"]
    reused = [r for r in attempts if r["origin"] == "reused"]
    sessions = []
    for start in (event for event in log if event["event"] == "start"):
        sid = start["session"]
        end = next((e for e in log if e["event"] == "finish" and e["session"] == sid), None)
        if end:
            wall = end["wall_seconds"]
            finish = end["utc"]
        else:
            finish = max((a["recorded_utc"] for a in attempts if a["session"] == sid), default=sid)
            wall = (datetime.fromisoformat(finish)-datetime.fromisoformat(sid)).total_seconds()
        sessions.append({**start, "finish": finish, "wall_seconds": wall, "interrupted": end is None})
    result = {**identity, "decisions": [latest[k] for k in by_key if k in latest],
              "missing": sorted(by_key.keys()-latest.keys()),
              "unresolved": sorted(k for k,r in latest.items() if not complete(r)),
              "statuses": dict(Counter(r["status"] for r in latest.values())),
              "fresh_attempts": len(fresh), "reused": len(reused),
              "fresh_solver_cpu_seconds": sum(r["cpu_seconds"] or 0 for r in fresh),
              "fresh_attempts_without_cpu_measurement": sum(r["cpu_seconds"] is None for r in fresh),
              "reused_archive_cpu_seconds": sum(r["cpu_seconds"] for r in reused),
              "sessions": sessions, "batch_wall_seconds": sum(s["wall_seconds"] for s in sessions)}
    target = ROOT / "gate5_results.json"
    temp = target.with_suffix(".pending")
    temp.write_text(json.dumps(result,separators=(",",":"))+"\n")
    temp.replace(target)
    print(utc(), result["statuses"], "missing", len(result["missing"]),
          "unresolved", len(result["unresolved"]), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=10)
    parser.add_argument("--limits", type=int, nargs="+", default=[90,600,3600])
    parser.add_argument("--payload", metavar="ORBIT_KEY")
    parser.add_argument("--timeout", type=int, default=90)
    args = parser.parse_args()
    if args.payload:
        row = next(r for r in json.loads(MANIFEST.read_text())["representatives"]
                   if r["orbit_key"] == args.payload)
        print(make_payload(row["columns"],args.timeout),end="")
    else:
        if args.jobs < 1 or min(args.limits) < 1 or args.limits != sorted(set(args.limits)):
            parser.error("positive worker count and strictly increasing positive limits required")
        with (ROOT / "gate5_batch.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            main(args)
