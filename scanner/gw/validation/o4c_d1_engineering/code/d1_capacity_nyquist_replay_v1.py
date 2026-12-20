#!/usr/bin/env python3
"""D1-0 engineering replay: narrow repair of the existing EOB Nyquist retry.

Original files, tags, grids, samples, settings and candidate ledger stay intact.
Only the isolated worker sees an in-memory copy of residual_check.py with a
narrow ValueError handler added to its existing 1x/2x/4x retry. No noise,
strain, fits, Lambda statistic or new candidate draws. Explicit authorization.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
import time
import types

sys.dont_write_bytecode = True

PROBE_SHA = "b8416a560dc787a0f77604997f3fbc2f254f36dc8c548168b47911988757f6bc"
OLD = '''        try:
            hp, hc = gen_td(dt)
            break
        except RuntimeError as e:
            if factor == 4 or "domain" not in str(e).lower():
                raise
'''
NEW = '''        print(f"D1_NYQUIST_FACTOR={factor}", file=sys.stderr, flush=True)
        try:
            hp, hc = gen_td(dt)
            break
        except ValueError as e:
            # Only the observed v5PHM ringdown/Nyquist exception is added.
            msg = str(e).lower()
            if (approx != "SEOBNRv5PHM" or factor == 4
                or "ringdown frequency" not in msg or "nyquist" not in msg):
                raise
        except RuntimeError as e:
            if factor == 4 or "domain" not in str(e).lower():
                raise
'''
BUDGET = 1800.0
TIMEOUT = 180.0


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def patched_text(root):
    path = root / "residual_check.py"
    src = path.read_text(encoding="utf-8")
    require(src.count(OLD) == 1, "expected historical retry block did not match exactly once")
    new = src.replace(OLD, NEW, 1)
    compile(new, str(path), "exec")
    return new


def load_base():
    expected = Path(__file__).with_name("d1_capacity_probe_v1.py")
    require(expected.is_file() and sha(expected) == PROBE_SHA, "original probe script/hash mismatch")
    import d1_capacity_probe_v1 as q
    require(Path(q.__file__).resolve() == expected.resolve(), "unexpected probe module")
    return q


def worker(argv):
    # Native isolation process; never edits historical code on disk.
    require(len(argv) == 3, "invalid worker arguments")
    root, job, out = Path(argv[0]).resolve(strict=True), argv[1], argv[2]
    q = load_base()
    pm = q.load_plan_module()
    pm.source_chain(root)
    sys.path.insert(0, str(root))
    src = patched_text(root)
    module = types.ModuleType("residual_check")
    module.__file__ = str(root / "residual_check.py")
    module.__package__ = ""
    sys.modules["residual_check"] = module
    exec(compile(src, module.__file__, "exec"), module.__dict__)
    # Exact original lightweight generation worker, using the in-memory repair.
    sys.argv = [str(root / "module2_run.py"), "_lworker", job, out]
    runpy.run_path(sys.argv[0], run_name="__main__")


def replay_one(q, pm, root, rec, ctx, pool, row, timeout):
    import numpy as np
    import residual_check as rc
    st, label = ctx["st"], rec["label"]
    if pool.endswith("_EOB"):
        st, label = q.eob_settings(st), q.EOB_LABEL
        # The frozen generator updates gp from wf_args AFTER setting deltaT.
        # If the config already overrides it, stop instead of falsely claiming
        # that internal oversampling changed the actual time step.
        require("deltaT" not in st["wf_args"], "frozen wf_args override deltaT: separate review required")
    s = {k: float(ctx["tab"][row["row"], j]) for j, k in enumerate(pm.FIELDS)}
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for k in q.THREAD_ENV:
        env[k] = "1"
    with tempfile.TemporaryDirectory(prefix="d1_nyquist_") as tmp:
        job, out = Path(tmp) / "job.json", Path(tmp) / "out.npz"
        job.write_text(json.dumps({"label": label, "st": st, "samples": [s]}, allow_nan=False),
                       encoding="utf-8")
        try:
            proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--_worker",
                                   str(root), str(job), str(out)], cwd=tmp, env=env,
                                  capture_output=True, timeout=timeout, check=False)
            stderr = proc.stderr.decode("utf-8", errors="replace")
        except subprocess.TimeoutExpired as e:
            stderr = e.stderr or b""
            if isinstance(stderr, bytes):
                stderr = stderr.decode("utf-8", errors="replace")
            return False, None, "TIMEOUT", factors(stderr)
        fac = factors(stderr)
        require(fac in ([], [1], [1, 2], [1, 2, 4]), "unexpected retry factor sequence")
        if proc.returncode != 0 or not out.is_file() or out.stat().st_size == 0:
            return False, None, f"NATIVE_WORKER_EXIT_{proc.returncode}", fac
        try:
            with np.load(out, allow_pickle=False) as z:
                if not bool(z["ok"][0]):
                    return False, None, "MODEL_ERROR: " + str(z["err"][0])[:200], fac
                fp = q.project_fingerprint(z["f"], z["hp"][0], z["hc"][0], ctx, s, rc)
            if pool.endswith("_EOB"):
                require(bool(fac), "missing EOB factor record")
            return True, fp, None, fac
        except Exception as e:
            return False, None, f"OUTPUT_ERROR: {type(e).__name__}: {e}"[:250], fac


def factors(stderr):
    return [int(line.strip().split("=", 1)[1]) for line in stderr.splitlines()
            if line.strip() in ("D1_NYQUIST_FACTOR=1", "D1_NYQUIST_FACTOR=2", "D1_NYQUIST_FACTOR=4")]


def prior_attempts(q, recs, prior, plan_path):
    require(prior["status"] == "D1_CAPACITY_PROBE_COMPLETE_DESCRIPTIVE_ONLY",
            "previous probe incomplete or wrong status")
    require(prior["script_sha256"] == PROBE_SHA and prior["plan_sha256"] == sha(plan_path),
            "old probe or plan hash mismatch")
    require(prior["planned_attempts"] == prior["attempted"] == 60 and not prior["blockers"],
            "expected complete 60-attempt old probe")
    expected = q.expected_jobs(q.PROBE_EVENTS)
    attempts = prior["attempts"]
    require(len(attempts) == 60, "previous attempt count mismatch")
    for a, job in zip(attempts, expected):
        ev, pool, k = job
        require((a["event"], a["pool"], a["candidate"]) == job, "attempt order differs")
        rec = recs[ev][1]
        row = rec["pools"][pool][k]
        require(all(a[key] == row[key] for key in ("row", "permutation_position", "parameter_sha256")),
                "previous attempt candidate identity mismatch")
        if a["valid"]:
            require(a["waveform_sha256"] and not a["duplicate_waveform"],
                    "invalid old success record")
        else:
            reason = str(a["reason"]).lower()
            require(pool.endswith("_EOB") and "ringdown frequency" in reason and "nyquist" in reason,
                    "unexpected prior failure mechanism; review before replay")
    require(sum(bool(a["valid"]) for a in attempts) == 32, "unexpected old valid count")
    return attempts


def summarize_cells(q, attempts):
    cells = []
    for ev in q.PROBE_EVENTS:
        for pool, n in q.PER_POOL.items():
            rows = [a for a in attempts if a["event"] == ev and a["pool"] == pool]
            distinct = len({a["waveform_sha256"] for a in rows if a["valid"]})
            duplicates = sum(bool(a["duplicate_waveform"]) for a in rows)
            valid = sum(bool(a["valid"]) for a in rows)
            threshold = 4 if pool.endswith("_EOB") else 2
            cells.append({"event": ev, "pool": pool, "planned": n, "attempted": len(rows),
                          "valid": valid, "distinct_valid": distinct,
                          "duplicate_waveform": duplicates, "threshold": threshold,
                          "engineering_threshold_met": len(rows) == n and distinct >= threshold and duplicates == 0})
    return cells


def self_test():
    # Test the exact textual replacement and the narrow exception behavior
    # without historical data or waveform libraries.
    source = "def test(gen_td, approx, srate, sys):\n    for factor in (1, 2, 4):\n        dt = 1.0 / (srate * factor)\n" + NEW + "    return factor, hp, hc\n"
    ns = {}
    exec(source, ns)
    calls = []
    def test_gen(dt):
        calls.append(dt)
        if len(calls) < 3:
            raise ValueError("Input domain error. Ringdown frequency of (4,4) mode greater than maximum frequency from Nyquist theorem.")
        return 1, 2
    from io import StringIO
    test_sys = types.SimpleNamespace(stderr=StringIO())
    assert ns["test"](test_gen, "SEOBNRv5PHM", 8, test_sys) == (4, 1, 2)
    assert calls == [0.125, 0.0625, 0.03125]
    assert factors(test_sys.stderr.getvalue()) == [1, 2, 4]
    def unrelated(dt):
        raise ValueError("unrelated error")
    try:
        ns["test"](unrelated, "SEOBNRv5PHM", 8, test_sys)
    except ValueError as e:
        assert str(e) == "unrelated error"
    else:
        raise AssertionError("unrelated error swallowed")
    try:
        ns["test"](lambda dt: (_ for _ in ()).throw(ValueError("ringdown frequency Nyquist")),
                   "SEOBNRv5PHM", 8, test_sys)
    except ValueError:
        pass
    else:
        raise AssertionError("failure at 4x swallowed")
    print("SYNTHETIC NYQUIST RETRY SELF-TEST: PASS")
    return 0


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--_worker":
        worker(sys.argv[2:])
        return 0
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--authorize-nyquist-replay", action="store_true")
    ap.add_argument("--plan", type=Path)
    ap.add_argument("--prior", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.home() / "gw")
    ap.add_argument("--pe-dir", type=Path, default=Path.home() / "gwdata/pe")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    require(args.authorize_nyquist_replay and args.plan and args.prior and args.out,
            "explicit replay authorization and paths required")
    require(not args.out.exists(), "preserve existing output; choose new filename")
    root, pe_root = args.root.resolve(strict=True), args.pe_dir.resolve(strict=True)
    require(root.name == "gw" and pe_root.name == "pe" and pe_root.parent.name == "gwdata",
            "expected historical roots")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(p) for p in (root, pe_root)),
            "output must be outside historical source and PE roots")
    q = load_base()
    pm = q.load_plan_module()
    chain = pm.source_chain(root)
    plan = q.read_json(args.plan)
    recs = q.get_records(plan, pm)
    prior = q.read_json(args.prior)
    old = prior_attempts(q, recs, prior, args.plan)
    sys.path.insert(0, str(root))
    src = patched_text(root)
    versions, errors = q.dependency_check()
    require(not errors and versions == prior["versions"], "dependency environment differs from earlier probe")
    require(not q.version_differences(recs, root, pm, versions), "historical recorded version mismatch")
    result = {"stage": "D1-0 Nyquist engineering replay", "version": "1.0",
              "status": "D1_NYQUIST_REPLAY_IN_PROGRESS", "script_sha256": sha(Path(__file__)),
              "prior_probe_sha256": sha(args.prior), "plan_sha256": sha(args.plan),
              "original_probe_sha256": PROBE_SHA, "historical_source_chain": chain,
              "patched_residual_check_normalized_sha256": hashlib.sha256(src.encode()).hexdigest(),
              "versions": versions, "planned_attempts": 60, "attempted": 0, "attempts": [],
              "blockers": [], "cells": [], "elapsed_seconds": 0,
              "scope": "same 60 candidates; in-memory narrow ValueError repair; existing retry factors only",
              "scientific_execution_authorized": False, "historical_CEFG_provenance_verified": False,
              "full_population_capacity_verified": False, "strain_access": False,
              "fits": False, "simulations_of_noise": False}
    q.save_initial(args.out, result)
    start = time.monotonic()
    ctx, current, seen = None, None, set()
    try:
        for a in old:
            ev, pool, k = a["event"], a["pool"], a["candidate"]
            rec = recs[ev][1]
            if ev != current:
                ctx = None
                ctx = q.load_context(root, pe_root, rec, pm)
                current, seen = ev, set()
            remaining = BUDGET - (time.monotonic() - start)
            if remaining <= 1:
                result["status"] = "D1_NYQUIST_REPLAY_TIME_BUDGET_STOP"
                break
            row = rec["pools"][pool][k]
            tick = time.monotonic()
            ok, fp, reason, fac = replay_one(q, pm, root, rec, ctx, pool, row, min(TIMEOUT, remaining))
            dup = ok and fp in seen
            if ok:
                seen.add(fp)
            same = (ok and fp == a["waveform_sha256"]) if a["valid"] else None
            if a["valid"] and not same:
                result["blockers"].append(f"previous valid waveform changed: {ev}/{pool}/{k}")
            result["attempts"].append({"event": ev, "pool": pool, "candidate": k, **row,
                                       "valid": ok, "waveform_sha256": fp, "reason": reason,
                                       "duplicate_waveform": dup, "previous_valid": a["valid"],
                                       "unchanged_previous_success": same, "retry_factors": fac,
                                       "seconds": round(time.monotonic() - tick, 3)})
            result["attempted"] += 1
            result["elapsed_seconds"] = round(time.monotonic() - start, 3)
            q.update_record(args.out, result)
            print(f"{ev} {pool} {k+1}/{q.PER_POOL[pool]} {'OK' if ok else reason} factors={fac}",
                  file=sys.stderr, flush=True)
        else:
            result["status"] = "D1_NYQUIST_REPLAY_COMPLETE_IMPL_REVIEW_REQUIRED"
    except Exception as e:
        result["status"] = "D1_NYQUIST_REPLAY_BLOCKED"
        result["blockers"].append(f"{type(e).__name__}: {e}")
    finally:
        rows = result["attempts"]
        result["cells"] = summarize_cells(q, rows)
        result["previous_successes_unchanged"] = sum(a["unchanged_previous_success"] is True for a in rows)
        result["recovered_previous_failures"] = sum(not a["previous_valid"] and a["valid"] for a in rows)
        result["new_valid"] = sum(a["valid"] for a in rows)
        result["engineering_criteria_met"] = (result["attempted"] == 60 and not result["blockers"]
            and result["previous_successes_unchanged"] == 32
            and all(c["engineering_threshold_met"] for c in result["cells"]))
        result["elapsed_seconds"] = round(time.monotonic() - start, 3)
        q.update_record(args.out, result)
    print(json.dumps({k: result[k] for k in ("status", "blockers", "attempted", "previous_successes_unchanged",
        "recovered_previous_failures", "new_valid", "engineering_criteria_met", "cells", "elapsed_seconds")},
        indent=2))
    return 0 if result["engineering_criteria_met"] else 2


if __name__ == "__main__":
    sys.exit(main())
