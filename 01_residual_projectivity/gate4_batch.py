"""Decide the four-seed Gate 4 manifest using the accepted Gate 3 executable (WSL)."""

import argparse
import fcntl
import hashlib
import json
import os
from collections import Counter, defaultdict, deque
from concurrent.futures import FIRST_COMPLETED, ThreadPoolExecutor, wait
from datetime import datetime, timezone
from pathlib import Path
from time import perf_counter

from gate3_driver import ROOT, make_payload, solve


ATTEMPTS = ROOT / "gate4_attempts.jsonl"
SESSIONS = ROOT / "gate4_sessions.jsonl"
SEEDS = [f"cyclic-D40-{i:02}" for i in (3, 1, 2, 4)]
ACCEPTED = "91b238690df9a7310e454ad9ada95063df572803abe8ca6c1e784fecf6134802"


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def emit(path, row):
    with path.open("a", encoding="utf-8") as stream:
        stream.write(json.dumps(row, separators=(",", ":")) + "\n")
        stream.flush()
        os.fsync(stream.fileno())


def read_rows(path):
    if not path.exists():
        return []
    with path.open(encoding="utf-8") as stream:
        return [json.loads(line) for line in stream]


def utc():
    return datetime.now(timezone.utc).isoformat()


def complete(r):
    return r["status"] == "UNSAT" and r["search_complete"] or r["status"] == "SAT" and r.get("verified_sat")


def main(args):
    started = perf_counter()
    opened = utc()
    manifest_path = ROOT / "gate4_manifest.json"
    manifest_hash = sha(manifest_path)
    pilot = json.loads((ROOT / "gate3_benchmark.json").read_text())
    assert sha(ROOT / "gate3_walsh") == pilot["environment"]["build"]["binary_sha256"] == ACCEPTED
    reps = json.loads(manifest_path.read_text())["representatives"]
    by_key = {r["orbit_key"]: r for r in reps}
    assert len(reps) == len(by_key) == 2374
    assert Counter(r["seed_id"] for r in reps) == dict(zip(SEEDS, (39, 168, 833, 1334)))
    old = {p["id"]: p for p in pilot["records"] if p["parent_stratum"] == "one_repeated_pair"}
    matched = [r["pilot_id"] for r in reps if r.get("pilot_id")]
    assert len(matched) == len(set(matched)) and set(matched) <= old.keys()
    pilot_hash = sha(ROOT / "gate3_benchmark.json")
    env = {"manifest_sha256": manifest_hash, "solver_sha256": ACCEPTED}
    events = read_rows(ATTEMPTS)
    latest = {}
    for event in events:
        k = event["orbit_key"]
        assert k in by_key and by_key[k]["seed_id"] == event["seed_id"]
        assert all(event[f] == v for f, v in env.items())
        if k in latest and complete(latest[k]):
            raise ValueError(f"duplicate completed decision for {k}")
        latest[k] = event

    def save(r, fields):
        k = r["orbit_key"]
        event = {**env, "orbit_key": k, "seed_id": r["seed_id"], "pilot_id": r.get("pilot_id"),
                 "attempt": latest.get(k, {}).get("attempt", 0) + 1, "recorded_utc": utc(), **fields}
        emit(ATTEMPTS, event)
        latest[k] = event
        events.append(event)

    def run_one(r, limit):
        before = perf_counter()
        try:
            result = solve(r["columns"], timeout=limit, projective=True, minimum_distance=34,
                           command=["./gate3_walsh"])
            if result["status"] == "SAT":
                from gate4_audit import verify_sat
                verify_sat(r["columns"], result["lift"], r["orbit_key"])
                result["verified_sat"] = True
        except Exception as exc:
            result = {"status": "ERROR", "search_complete": False, "error": repr(exc),
                      "cpu_seconds": None, "wall_seconds": perf_counter()-before}
        return {**result, "origin": "fresh", "timeout_seconds": limit}

    for seed in SEEDS:
        seed_reps = [r for r in reps if r["seed_id"] == seed]
        for r in seed_reps:
            if r["orbit_key"] in latest or not r.get("pilot_id"):
                continue
            archived = old[r["pilot_id"]]
            if archived["status"] == "UNSAT" and archived["search_complete"]:
                save(r, {**archived, "origin": "reused", "archive_sha256": pilot_hash,
                         "timeout_seconds": pilot["environment"]["native_deadline_seconds"]})
        for limit in args.limits:
            if any(v["status"] == "SAT" and complete(v) for v in latest.values()):
                break
            pending = deque(r for r in seed_reps if
                            r["orbit_key"] not in latest or (not complete(latest[r["orbit_key"]]) and
                            latest[r["orbit_key"]]["timeout_seconds"] < limit))
            if not pending:
                continue
            print(utc(), seed, "queue", len(pending), "deadline", limit, flush=True)
            with ThreadPoolExecutor(max_workers=args.jobs) as pool:
                running = {}
                while pending or running:
                    while pending and len(running) < args.jobs:
                        r = pending.popleft()
                        running[pool.submit(run_one, r, limit)] = r
                    finished, _ = wait(running, return_when=FIRST_COMPLETED)
                    for future in finished:
                        r = running.pop(future)
                        fields = future.result()
                        save(r, fields)
                        if fields["status"] == "SAT" and fields["verified_sat"]:
                            pending.clear()
                        if not complete(fields) or fields["status"] == "SAT" or len(latest) % 100 == 0:
                            print(utc(), r["orbit_key"], fields["status"], len(latest), flush=True)
        if any(v["status"] == "SAT" and complete(v) for v in latest.values()):
            break
    elapsed = perf_counter() - started
    emit(SESSIONS, {**env, "start": opened, "finish": utc(), "wall_seconds": elapsed,
                    "jobs": args.jobs, "limits": args.limits, "allowed_cpus": sorted(os.sched_getaffinity(0))})
    sessions = read_rows(SESSIONS)
    fresh = [e for e in events if e["origin"] == "fresh"]
    reused = [e for e in events if e["origin"] == "reused"]
    missing = sorted(by_key.keys() - latest.keys())
    unresolved = sorted(k for k,r in latest.items() if not complete(r))
    result = {**env, "decisions": [latest[r["orbit_key"]] for r in reps if r["orbit_key"] in latest],
              "missing": missing, "unresolved": unresolved,
              "statuses": dict(Counter(r["status"] for r in latest.values())),
              "fresh_attempts": len(fresh), "reused": len(reused),
              "fresh_solver_cpu_seconds": sum(e["cpu_seconds"] or 0 for e in fresh),
              "fresh_attempts_without_cpu_measurement": sum(e["cpu_seconds"] is None for e in fresh),
              "reused_archive_cpu_seconds": sum(e["cpu_seconds"] for e in reused),
              "sessions": sessions, "batch_wall_seconds": sum(x["wall_seconds"] for x in sessions)}
    target = ROOT / "gate4_results.json"
    temp = ROOT / "gate4_results.pending"
    temp.write_text(json.dumps(result, separators=(",", ":")) + "\n")
    temp.replace(target)
    print(utc(), result["statuses"], "missing", len(missing), "unresolved", len(unresolved), flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--jobs", type=int, default=8)
    parser.add_argument("--limits", type=int, nargs="+", default=[40, 180, 900])
    parser.add_argument("--payload", metavar="ORBIT_KEY", help="write exact production input to stdout")
    parser.add_argument("--timeout", type=int, default=180, help="deadline for --payload")
    args = parser.parse_args()
    if args.payload:
        reps = json.loads((ROOT / "gate4_manifest.json").read_text())["representatives"]
        row = next(r for r in reps if r["orbit_key"] == args.payload)
        print(make_payload(row["columns"],args.timeout),end="")
    else:
        if args.jobs < 1 or not args.limits or min(args.limits) < 1 or args.limits != sorted(set(args.limits)):
            parser.error("positive worker count and strictly increasing positive limits required")
        with (ROOT / "gate4_batch.lock").open("a") as lock:
            fcntl.flock(lock, fcntl.LOCK_EX | fcntl.LOCK_NB)
            main(args)
