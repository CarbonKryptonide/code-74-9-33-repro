# Pillar 1: Residual Projectivity (Gates 1–6)

## Main Result

Every weight-34 residual of an even projective binary linear $[75,9,34]_2$ code (equivalently every minimum-weight residual of a $[74,9,33]_2$ code) has dual distance $d^\perp \ge 3$; equivalently, its $[42,8,18]_2$ parity-check extension is **projective**.

- Complete classification of all **172** even $[40,7,18]_2$ seeds (`gate6_catalog.json`) and their **352,797** non-equivalent single-repeated-pair ($d^\perp = 2$) $[41,8,17]_2$ residual orbits (`gate6_orbits_index.json`), plus the unique double-pair witness (`gate6_parent_count_witness.json`), matching the 352,798 count in Bouyukliev–Jaffe–Vavrek / `arXiv:1907.10363` Table 8.
- Exact Walsh-slack exclusion of all **352,797** single-pair orbits (cumulative distinct exclusions across Gates 1–6: **358,777**), zero unresolved orbits (`gate6_audit.json`).
- Frozen exact C++20 solver: `gate3_walsh.cpp` (frozen binary SHA-256 recorded in `gate3_build.json`: `91b238690df9a7310e454ad9ada95063df572803abe8ca6c1e784fecf6134802`).

## Key Files

- `gate3_walsh.cpp`, `gate3_build.json`, `gate3_verify.py`, `gate3_verify_regression.json`: Exact solver source, digest metadata, and regression controls.
- `gate1.py`, `verify_walsh.py`, `walsh_search.cpp`, `gate1-certificate.json`: Gate 1 Grassl $[42,8,18]_2$ benchmark & integer Walsh certificate.
- `gate4_audit.json`, `gate5_audit.json`, `gate6_audit.json`, `gate6_generation_audit.json`: Audited completion records.
- `gate6_reproduce.sh`: End-to-end replay script (use `--pilot` for single-seed replay).

> **Archive note**: To keep this repository lightweight (<35 MB for GitHub/Zenodo), the raw 374 MB per-orbit decision logs (`gate6_decisions/` and `gate6_orbits/`) are omitted from the core Git tree and preserved in the full archival release. All source code, the complete 172-seed catalog, orbit index, and audited summary digests are included here.
