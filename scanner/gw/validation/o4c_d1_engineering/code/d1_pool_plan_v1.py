#!/usr/bin/env python3
"""D1-0 candidate-pool inventory only. No waveform calls, fits, simulations or strain reads.

Reads historical PE posterior columns (only when explicitly authorized), frozen
source bytes and historical cache metadata. Outputs row indices and parameter
fingerprints, never numerical posterior parameters. This is a DRAFT candidate
ledger, not a proof of usable or previously untouched waveform pools.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from pathlib import Path
import re
import sys
import time

import numpy as np

VERSION = "1.0"
SEED = 20261001  # frozen Module 1 posterior permutation, NOT a new simulation seed
N_BASIS = 800
RESERVE = 1024  # candidate buffer; must later prove it contains historical C/E/F/G
CAP = 400      # candidate cap per stage/family, proposal only
NEED_VALID = 100
FAMILIES = ("XPHM", "EOB")
POOLS = ("calibration_XPHM", "calibration_EOB", "check_XPHM", "check_EOB")
COUNTS = {"search": 24, "confirm": 20}
FIELDS = ("chirp_mass", "mass_ratio", "a_1", "a_2", "tilt_1", "tilt_2",
          "phi_12", "phi_jl", "theta_jn", "phase", "luminosity_distance",
          "ra", "dec", "psi", "geocent_time")
SOURCE = ("module1_run.py", "module1_event.py", "module1_catalog.py",
          "module1_offsource.py", "module1_calibration.py", "module1_cosmo.py",
          "f3_derivatives.py", "residual_check.py")
V1 = "22a5127d30e414a39bc13eea3317735cc364693be1b1686e71d251275cc466c9"
V2 = "143141d531472dd115baced0585e0e3489ff480e0e2d79cabc358b60e28323c0"
V3 = "5dba18e7e787f01528d833d20ee26386f5f18f6783f052621d92b2a785e26c4e"
EVENT = re.compile(r"GW(?:15|16|17|18|19|20|21|22|23)\d{4}(?:_\d{6})?\Z")


def sha(path, normalize=False):
    if normalize:
        return hashlib.sha256(path.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
    h = hashlib.sha256()
    with path.open("rb") as f:
        for b in iter(lambda: f.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def safe_path(root, relative):
    p = (root / relative).resolve(strict=True)
    if not p.is_relative_to(root.resolve(strict=True)) or not p.is_file():
        raise ValueError(f"not a regular file inside permitted root: {relative}")
    return p


def local_name(s):
    if not s or Path(s).name != s or "\\" in s or "/" in s or s in (".", ".."):
        raise ValueError("invalid local file/label")
    return s


def source_chain(root):
    h = hashlib.sha256()
    for name in SOURCE:
        h.update(name.encode() + b"\0" + sha(safe_path(root, name), True).encode() + b"\n")
    v1 = h.hexdigest()
    v2 = hashlib.sha256((v1 + sha(safe_path(root, "module2_run.py"), True)).encode()).hexdigest()
    v3 = hashlib.sha256((v2 + sha(safe_path(root, "module3_run.py"), True)).encode()).hexdigest()
    if (v1, v2, v3) != (V1, V2, V3):
        raise ValueError("historical source chain mismatch")
    return {"v1": v1, "v2": v2, "v3": v3}


def read_json(p):
    return json.loads(p.read_text(encoding="utf-8-sig"))


def exact_fingerprints(matrix):
    # Same numeric input conversion as historical float(tab[k][j]).
    # Exact duplicate detection, not a claim about physical waveform equivalence.
    a = np.array(matrix, dtype="<f8", order="C", copy=True)
    a[a == 0] = 0.0  # canonicalize signed zero
    finite = np.isfinite(a).all(axis=1)
    ids = [hashlib.sha256(row.tobytes()).hexdigest() if ok else None
           for row, ok in zip(a, finite)]
    return ids


def candidates(matrix, likelihood, basis_end, exclusion_end, cap=CAP):
    size = len(matrix)
    if matrix.shape != (size, len(FIELDS)) or likelihood.shape != (size,):
        raise ValueError("posterior shape mismatch")
    if not np.isfinite(likelihood).all():
        raise ValueError("nonfinite likelihood; historical argmax cannot be verified")
    if not 0 < basis_end <= exclusion_end <= size:
        raise ValueError("invalid exclusion boundary")
    ref = int(np.argmax(likelihood))
    perm = np.random.default_rng(SEED).permutation(size)
    ids = exact_fingerprints(matrix)
    if ids[ref] is None:
        raise ValueError("nonfinite reference parameters")
    excluded = set(ids[int(j)] for j in perm[:exclusion_end]) | {ids[ref]}
    excluded.discard(None)
    seen = set(excluded)
    pools = {p: [] for p in POOLS}
    nonfinite = excluded_duplicate = candidate_duplicate = 0
    for pos in range(exclusion_end, size):
        j = int(perm[pos])
        fp = ids[j]
        if fp is None:
            nonfinite += 1
            continue
        if fp in seen:
            if fp in excluded:
                excluded_duplicate += 1
            else:
                candidate_duplicate += 1
            continue
        # Fill disjoint lists in fixed permutation order; no waveform results used.
        unfinished = next((p for p in POOLS if len(pools[p]) < cap), None)
        if unfinished is None:
            # All candidates chosen; continue only to count the remaining distinct rows.
            seen.add(fp)
            continue
        pools[unfinished].append({"row": j, "permutation_position": pos, "parameter_sha256": fp})
        seen.add(fp)
    all_rows = [r for p in pools.values() for r in p]
    assert len({r["row"] for r in all_rows}) == len(all_rows)
    assert len({r["parameter_sha256"] for r in all_rows}) == len(all_rows)
    assert not ({r["parameter_sha256"] for r in all_rows} & excluded)
    return {
        "reference_row": ref,
        "basis_prefix_end_upper": basis_end,
        "excluded_prefix_end_exclusive": exclusion_end,
        "distinct_finite_unexcluded_parameter_rows": len(seen - excluded),
        "nonfinite_rows_after_prefix": nonfinite,
        "exact_duplicates_of_excluded_parameters": excluded_duplicate,
        "exact_duplicates_of_eligible_parameters": candidate_duplicate,
        "pool_counts": {p: len(v) for p, v in pools.items()},
        "all_candidate_caps_met": all(len(v) == cap for v in pools.values()),
        "candidate_row_and_exact_parameter_disjointness": True,
        "pools": pools,
    }


def read_posterior(p, label):
    import h5py

    def child(g, key):
        # No HDF5 soft/external links or virtual/external storage.
        if not isinstance(g.get(key, getlink=True), h5py.HardLink):
            raise ValueError(f"not an internal HDF5 object: {key}")
        d = g[key]
        if isinstance(d, h5py.Dataset) and (d.is_virtual or d.external):
            raise ValueError(f"external or virtual dataset: {key}")
        return d

    keys = FIELDS + ("log_likelihood",)
    with h5py.File(p, "r") as f:
        ps = child(child(f, local_name(label)), "posterior_samples")
        if isinstance(ps, h5py.Dataset) and ps.dtype.names:
            if not set(keys).issubset(ps.dtype.names):
                raise ValueError("missing required posterior fields")
            arr = ps.fields(list(keys))[()]
            cols = [np.asarray(arr[k], dtype=np.float64) for k in keys]
        elif isinstance(ps, h5py.Group):
            names = [s.decode() if isinstance(s, bytes) else str(s)
                     for s in child(ps, "parameter_names")[()]]
            if len(set(names)) != len(names) or not set(keys).issubset(names):
                raise ValueError("missing or duplicate posterior names")
            ds = child(ps, "samples")
            if ds.ndim != 2 or ds.shape[1] != len(names):
                raise ValueError("invalid posterior matrix")
            indices = [names.index(k) for k in keys]
            ordered = sorted(indices)
            a = ds[:, ordered]
            cols = [np.asarray(a[:, ordered.index(i)], dtype=np.float64) for i in indices]
        else:
            raise ValueError("unsupported posterior structure")
    return np.column_stack(cols[:-1]), cols[-1]


def inspect_event(root, pe_root, rec, f5row, f5_sha):
    ev, label = rec["event"], rec["label"]
    if not EVENT.fullmatch(ev) or f5row["xphm_label"] != label or "XPHM" not in label:
        raise ValueError("not a historical XPHM event/label")
    stem = local_name(ev + "__" + label.replace(":", "_"))
    meta_path = safe_path(root, "cache_module1/" + stem + ".json")
    m = read_json(meta_path)
    if sha(meta_path) != rec["cache_meta_sha256"]:
        raise ValueError("basis metadata changed since preflight")
    if not (m["event"] == ev and m["label"] == label and m["code_sha256"] == V1
            and m["f5_sha256"] == f5_sha and m["seed"] == SEED and m["n"] == N_BASIS
            and m["cache_version"] == 1 and m["nsamp"] == rec["posterior_rows"]):
        raise ValueError("basis metadata mismatch")
    n, fails, nsamp = m["n"], m["fails"], m["nsamp"]
    if not all(type(x) is int for x in (n, fails, nsamp)) or fails < 0:
        raise ValueError("invalid metadata counts")
    basis_end = 2 * n + fails
    # The v2 D-generation membership rule was positional if build had zero
    # failures, otherwise sequential usable count. Bound its consumed prefix
    # via successful counts and batch size (25), without opening D arrays.
    dp = safe_path(root, "cache_module2/" + stem + "_D.json")
    d = read_json(dp)
    if not (d["event"] == ev and d["label"] == label and d["code_sha256_v1"] == V1
            and d["code_sha256_v2"] == V2 and d["rule"] == "cross-sets-refined-isolated-v2"
            and d["build_fails"] == fails and d["n_D"] == 400
            and d["membership_by_position"] == (fails == 0)):
        raise ValueError("v2 D metadata mismatch")
    d_fails = d["fails"]
    if type(d_fails) is not int or d_fails < 0:
        raise ValueError("invalid D failure count")
    d_end = 2 * n if fails == 0 else n + d["n_D"] + d_fails + 24
    exclusion_end = max(basis_end + RESERVE, d_end)
    if exclusion_end >= nsamp:
        raise ValueError("no rows beyond conservative historical prefix")
    pe_name = local_name(f5row["file"].split(" ")[0])
    if pe_name != m["pe_file"] or Path(pe_name).suffix.lower() not in (".h5", ".hdf5"):
        raise ValueError("unexpected PE filename")
    pe = safe_path(pe_root, pe_name)
    pe_sha = sha(pe)
    if pe_sha != m["pe_sha256"]:
        raise ValueError("PE bytes differ from historical cache record")
    # Verify original basis archive bytes, without loading its arrays.
    basis_npz = safe_path(root, "cache_module1/" + stem + ".npz")
    if sha(basis_npz) != m["npz_sha256"]:
        raise ValueError("basis NPZ bytes differ from cache record")
    matrix, likelihood = read_posterior(pe, label)
    if len(matrix) != nsamp:
        raise ValueError("historical posterior row count mismatch")
    out = candidates(matrix, likelihood, basis_end, exclusion_end)
    out.update({
        "event": ev, "label": label, "pe_file": pe.name, "pe_sha256": pe_sha,
        "basis_meta_sha256": sha(meta_path), "basis_npz_sha256": m["npz_sha256"],
        "v2_D_meta_sha256": sha(dp), "v2_D_prefix_end_upper": d_end,
        "historical_CEFG_reserve_end_exclusive": basis_end + RESERVE,
        "historical_CEFG_exclusion_verified": False,
        "exact_generated_waveform_identity_verified": False,
        "waveform_generation_capacity_verified": False,
    })
    return out


def self_test():
    n = 120
    a = np.arange(n * len(FIELDS), dtype=float).reshape(n, len(FIELDS))
    y = np.arange(n, dtype=float)
    p = np.random.default_rng(SEED).permutation(n)
    a[p[22]] = a[p[0]]     # duplicate of excluded row
    a[p[23]] = a[p[21]]    # duplicate later in candidate region
    a[p[24], 0] = np.nan
    o = candidates(a, y, 10, 20, cap=8)
    assert o["all_candidate_caps_met"] and o["candidate_row_and_exact_parameter_disjointness"]
    assert o["exact_duplicates_of_excluded_parameters"] >= 1
    assert o["exact_duplicates_of_eligible_parameters"] >= 1
    assert o["nonfinite_rows_after_prefix"] >= 1
    assert o["reference_row"] not in [r["row"] for v in o["pools"].values() for r in v]
    assert o == candidates(a, y, 10, 20, cap=8)
    s = candidates(a, y, 10, 20, cap=1000)
    assert not s["all_candidate_caps_met"]
    z = np.zeros((2, len(FIELDS)))
    z[1, 0] = -0.0
    assert len(set(exact_fingerprints(z))) == 1
    print("SYNTHETIC ARRAY SELF-TEST: PASS (no historical PE or waveforms)")
    try:
        import h5py
    except ImportError:
        print("SYNTHETIC HDF5 SELF-TEST: SKIPPED (h5py unavailable)")
        return 0
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        fp = Path(td) / "dummy.h5"
        a = np.arange(60 * len(FIELDS), dtype=float).reshape(60, len(FIELDS))
        y = np.arange(60, dtype=float)
        keys = FIELDS + ("log_likelihood",)
        with h5py.File(fp, "w") as f:
            rec = np.empty(60, dtype=[(k, "f8") for k in keys])
            for i, k in enumerate(FIELDS):
                rec[k] = a[:, i]
            rec["log_likelihood"] = y
            f.create_group("compound").create_dataset("posterior_samples", data=rec)
            g = f.create_group("matrix").create_group("posterior_samples")
            # Deliberately reverse the columns to test order restoration.
            g.create_dataset("parameter_names", data=np.array(keys[::-1], dtype="S"))
            g.create_dataset("samples", data=np.column_stack((a, y))[:, ::-1])
        for lab in ("compound", "matrix"):
            aa, yy = read_posterior(fp, lab)
            assert np.array_equal(a, aa) and np.array_equal(y, yy)
    print("SYNTHETIC HDF5 SELF-TEST: PASS")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--root", type=Path, default=Path.home() / "gw")
    ap.add_argument("--pe-dir", type=Path, default=Path.home() / "gwdata/pe")
    ap.add_argument("--preflight", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--authorize-historical-pe-only", action="store_true")
    ap.add_argument("--self-test", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if not args.authorize_historical_pe_only or not args.preflight or not args.out:
        ap.error("requires explicit historical PE-only authorization, --preflight and --out")
    root, pe_root = args.root.resolve(strict=True), args.pe_dir.resolve(strict=True)
    if root.name != "gw" or pe_root.name != "pe" or pe_root.parent.name != "gwdata":
        ap.error("expected historical gw and gwdata/pe roots")
    if args.out.exists():
        ap.error("output already exists; preserve the previous record")
    if args.out.parent.resolve(strict=True).is_relative_to(root):
        ap.error("write only outside the historical source/cache directory")
    pf = read_json(args.preflight)
    if pf.get("status") != "D1_0_METADATA_CHECKS_PASS_PENDING_POOL_PROVENANCE" or pf["blockers"]:
        ap.error("preflight not passed")
    out = {
        "stage": "D1-0", "version": VERSION, "scope": "historical PE candidate inventory, draft",
        "script_sha256": sha(Path(__file__)),
        "preflight_sha256": sha(args.preflight),
        "python": sys.executable, "numpy": np.__version__,
        "source_chain": source_chain(root), "blockers": [],
        "selection_policy": {"basis_seed": SEED, "reserve_post_basis": RESERVE,
                             "candidate_cap_per_family_per_pool": CAP,
                             "usable_target_per_family_per_pool": NEED_VALID,
                             "candidate_policy": "fixed permutation; four disjoint exact-parameter pools"},
        "execution_authorized": False, "waveform_generation": False,
        "simulation": False, "strain_access": False,
        "cohorts": {},
    }
    f5 = safe_path(root, "f5/f5_results.csv")
    f5_sha = sha(f5)
    if f5_sha != pf["f5_sha256"]:
        ap.error("historical f5 differs from preflight")
    rows = {}
    with f5.open(encoding="utf-8", newline="") as f:
        for row in csv.DictReader(f):
            ev = row["commonName"]
            if ev in rows:
                ap.error("duplicate f5 event")
            rows[ev] = row
    seen = set()
    cohorts = {}
    for coh, expected in COUNTS.items():
        cc = pf["cohorts"][coh]
        cohort_file = safe_path(root, f"primary_{coh}_xphm.txt")
        if sha(cohort_file) != cc["cohort_file_sha256"]:
            ap.error("cohort list changed since preflight")
        listed = [e.strip() for e in cohort_file.read_text(encoding="utf-8").strip().split(",")]
        if (len(listed) != expected or len(set(listed)) != expected or set(listed) & seen
                or listed != [x["event"] for x in cc["events"]]
                or not all(EVENT.fullmatch(e) for e in listed)):
            ap.error("historical cohort identity mismatch")
        seen.update(listed)
        cohorts[coh] = cc["events"]
    t = time.monotonic()
    for coh, records in cohorts.items():
        out["cohorts"][coh] = cres = {"events": []}
        for j, rec in enumerate(records, 1):
            ev = rec["event"]
            print(f"[{coh} {j}/{len(records)}] {ev}", file=sys.stderr, flush=True)
            try:
                event = inspect_event(root, pe_root, rec, rows[ev], f5_sha)
                if not event["all_candidate_caps_met"]:
                    out["blockers"].append(f"{coh}/{ev}: proposed candidate cap not met")
                cres["events"].append(event)
            except Exception as e:
                out["blockers"].append(f"{coh}/{ev}: {type(e).__name__}: {e}")
                cres["events"].append({"event": ev, "status": "BLOCKED"})
        cres["events_with_candidate_caps"] = sum(x.get("all_candidate_caps_met", False) for x in cres["events"])
        cres["events_total"] = len(records)
        cres["min_distinct_finite_unexcluded_rows"] = min(
            (x["distinct_finite_unexcluded_parameter_rows"] for x in cres["events"]
             if "distinct_finite_unexcluded_parameter_rows" in x), default=None)
    out["status"] = ("D1_POOL_PLAN_BLOCKED" if out["blockers"]
                     else "D1_POOL_CANDIDATES_READY_PENDING_PROVENANCE_AND_CAPACITY")
    out["pending"] = [
        "Verify historical C/E/F/G consumed prefix from provenance or an explicitly approved bounded replay.",
        "Check actual historical cohort file identities against frozen tag if not independently established.",
        "Check older exploratory use where required; this is not proof of global historical non-use.",
        "Confirm numerical environment and permutation compatibility; exact parameter hashes do not prove physical waveform equivalence.",
        "After review and separate approval, generation-only capacity probe (especially the known difficult EOB cases); no substitution.",
        "Freeze actual successful waveform IDs, verify generated-waveform duplicates and pool disjointness before any D1-A fit.",
    ]
    out["elapsed_seconds"] = round(time.monotonic() - t, 3)
    with args.out.open("x", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
        f.write("\n")
    print(json.dumps({"status": out["status"], "blockers": out["blockers"],
                      "cohorts": {c: {k: v for k, v in d.items() if k != "events"}
                                  for c, d in out["cohorts"].items()},
                      "output": str(args.out), "elapsed_seconds": out["elapsed_seconds"]}, indent=2))
    return 2 if out["blockers"] else 0


if __name__ == "__main__":
    sys.exit(main())
