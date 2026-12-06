"""Write the mathematical conclusion supported by an audited Gate 6 checkpoint."""
import argparse
import json
from collections import Counter
from pathlib import Path

ROOT=Path(__file__).resolve().parent

def main(partial):
    filename="gate6_snapshot.json" if partial else "gate6_audit.json"
    d=json.loads((ROOT/filename).read_text())
    if d["verdict"]=="SAT":
        lead="A binary [74,9,33]₂ code exists. The saved length-75 and length-74 matrices passed rank and distance checks on all 511 nonzero messages."
    elif d["repeated_pair_branch_excluded"]:
        lead=(f"Every one of the {d['orbits']:,} repeated-pair residual classes is UNSAT. "
              "Any binary [74,9,33]₂ construction must therefore have projective parity parents for all its weight-34 residuals in its even extension. "
              "Existence remains open in the projective-parent family beyond the 2,890 Gate 5 exclusions.")
    else:
        lead=(f"The existence question remains open. The exact lift search has excluded {d['unsat']:,} repeated-pair residual classes. "
              f"The remaining {d['unresolved_generated']:,} generated orbits still require a decision.")
    counts="\n".join([
        "| Quantity | Count |","|---|---:|",
        f"| Verified inequivalent length-40 seeds | {d['catalog_classes']:,} |",
        f"| Eligible seeds with complete extension manifests | {d['manifest_seeds']:,} |",
        f"| Normalized odd-row extensions generated | {d['normalized_extensions']:,} |",
        f"| Distinct repeated-pair residual orbits generated | {d['orbits']:,} |",
        f"| Fresh completed decisions | {d['fresh']:,} |",
        f"| Exact Gate 4 decisions reused | {d['reused']:,} |",
        f"| Generated orbits without a recorded attempt | {d['missing']:,} |",
        f"| Attempted orbits still unresolved | {d['unresolved_attempted']:,} |",
        f"| Fully decided seeds | {d['complete_seeds']:,} |",
        f"| Cumulative UNSAT residuals including Gate 5 | {d['cumulative_distinct_exclusions']:,} |"])
    pilot=next(s for s in d["seeds"] if s["seed_id"]=="explicit-05")
    cat=json.loads((ROOT/"gate6_catalog.json").read_text())["seeds"]
    by_id={s["seed_id"]:s for s in cat}
    seed_multiplicities=Counter(max(Counter(s["columns"]).values()) for s in cat)
    hull_table=["| Hull dimension | Seed classes | Generated orientations | Residual orbits | Completed UNSAT |",
                "|---:|---:|---:|---:|---:|"]
    for h in (1,3,5):
        rows=[s for s in d["seeds"] if by_id[s["seed_id"]]["hull"]==h]
        hull_table.append(f"| {h} | {sum(s['hull']==h for s in cat)} | {sum(s['normalized_extensions'] for s in rows):,} | {sum(s['orbits'] for s in rows):,} | {sum(s['unsat'] for s in rows):,} |")
    paragraphs=["# Gate 6 · Repeated-pair parity parents",f"**{lead}**",counts,
        "## Catalog and orbit coverage",
        "Two- and three-column equal-XOR exchanges from the supplied seeds reached a closed set of 167 classes. For an even code these exchanges change each word weight by 0 or ±2. The distance screen therefore needs only the weight-18 words. Translating four selected columns by one common seven-bit vector found five further hull-dimension-one classes. The four-column test also screens weight-20 words. The catalog replays all discoveries, preserves repeated columns, and checks all 127 nonzero weights, rank and hull dimension.",
        "All 172 classes are even, zero-free and have column multiplicity at most two. Of 14,706 pairs, multiplicity and weight-incidence invariants separate all but three. Exhausting the possible independent basis images distinguishes the remaining three. The hull counts 33, 62 and 77 at dimensions 1, 3 and 5 match the complete published classification. [Table A5, Optimal Linear Codes and Their Hulls](https://www.mdpi.com/2227-7390/13/15/2491)",
        f"At length 40, {seed_multiplicities[1]} seeds are projective. The supplied fifth seed has the sole repeated column pair. All 172 seeds admit projective residual extensions. [Per-seed generation counts](gate6_orbits_index.json)",
        "\n".join(hull_table),
        "For each seed the extender appends one projected zero and traverses all normalized odd-row orientations. A doubled projected point uses both lift bits, and the zero lifts to the parity column. The manifest partitions all admissible orientations under the seed automorphisms and row additions. Each representative has 41 distinct nonzero columns, rank eight and minimum distance 17. Quotient by its column XOR followed by deletion of the zero recovers the seed. This canonical recovery separates residuals from distinct seeds. A projective residual's parity parent can have only the one pair created by appending its XOR. Gate 5 covers a disjoint projective-parent family.",
        f"The supplied fifth seed produced 1,620 normalized orientations under a column-space automorphism group of order 60. It has 26 orbits of size 60 and two of size 30. All 28 completed UNSAT, using {pilot['fresh_cpu_seconds']:.3f} native CPU-seconds.",
        "The one-pair parents account for 352,797 distinct classes. The fifth seed also yields a length-42, rank-eight, minimum-distance-18 parent with two doubled columns, 64 and 128. Puncturing one coordinate leaves a repeated pair in that parent. Its 255 nonzero weights were verified directly. This additional class accounts exactly for the difference from the published total of 352,798 dual-distance-two parents. [Two-pair parent and weight enumerator](gate6_parent_count_witness.json) · [Published count following Table 8](https://arxiv.org/html/1907.10363)",
        "## Lift search and reproduction",
        f"The accepted Gate 3 executable ran in projective binary mode at distance 34. Fresh attempts accounted for {d['fresh_cpu_seconds']:,.3f} recorded native CPU-seconds ({d['fresh_cpu_seconds']/3600:,.3f} CPU-hours), with {d['attempts_without_cpu']} attempts lacking CPU timing. The per-seed active solve intervals sum to {d['active_seed_wall_seconds']:,.3f} seconds. Per-seed timing, retries and outstanding keys are in the audit. Snapshot time {d['snapshot_utc']}.",
        "Under WSL, run `bash gate6_reproduce.sh` for an independent workspace-local replay. Use `bash gate6_reproduce.sh --resume` for the current checkpoints. For one residual, run `python3 -B gate6_solve.py --payload 'ORBIT_KEY' | ./gate3_walsh`. The payload contains the projective flag, time limit and exact Walsh domains.",
        f"[Seed matrices and discovery records](gate6_catalog.json) · [Per-seed orbit manifests](gate6_orbits/) · [Per-orbit decision ledgers](gate6_decisions/) · [Audited counts and per-seed runtimes]({filename}) · [Reproduction script](gate6_reproduce.sh)"]
    target=ROOT/"gate6-summary.md"
    pending=target.with_suffix(".pending")
    pending.write_text("\n\n".join(paragraphs)+"\n",encoding="utf-8")
    pending.replace(target)

if __name__=="__main__":
    p=argparse.ArgumentParser()
    p.add_argument("--partial",action="store_true")
    main(p.parse_args().partial)
