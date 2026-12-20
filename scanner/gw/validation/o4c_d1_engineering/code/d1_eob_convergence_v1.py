#!/usr/bin/env python3
"""D1-0 bounded numerical convergence screen, not Lambda analysis.

Precisely 12 fixed EOB candidates (indices 0 and 1 in each of the six EOB
cells from the 60-case approved retry replay), at the successful factor and
twice that factor. Same original source, grid, detector projection and weights.
24 generation attempts maximum. No phase/time alignment, strain, fits or noise.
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
import numpy as np

REPLAY_SHA = "1b0f1ec2e66f226069b7a4fb0dfca100ab992cf79d760b4a007737cec1adfd84"
REL_LIMIT = 1e-3
ABS_LIMIT = 0.1
TIMEOUT = 180.0
BUDGET = 1800.0
LOOP_HEAD = "    for factor in (1, 2, 4):\n        dt = 1.0 / (srate * factor)\n"


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def modules():
    path = Path(__file__).with_name("d1_capacity_nyquist_replay_v1.py")
    require(path.is_file() and sha(path) == REPLAY_SHA, "retry replay script/hash mismatch")
    import d1_capacity_nyquist_replay_v1 as r
    require(Path(r.__file__).resolve() == path.resolve(), "unexpected replay module")
    q = r.load_base()
    return r, q, q.load_plan_module()


def forced_source(root, factor, r):
    require(factor in (1, 2, 4), "unsupported factor")
    src = (root / "residual_check.py").read_text(encoding="utf-8")
    old = LOOP_HEAD + r.OLD
    require(src.count(old) == 1, "original TD generation block differs")
    new = (f"    factor = {factor}\n"
           "    dt = 1.0 / (srate * factor)\n"
           "    hp, hc = gen_td(dt)\n")
    src = src.replace(old, new, 1)
    compile(src, str(root / "residual_check.py"), "exec")
    return src


def worker(argv):
    require(len(argv) == 4, "invalid worker arguments")
    root, factor, job, out = Path(argv[0]).resolve(strict=True), int(argv[1]), argv[2], argv[3]
    r, q, pm = modules()
    pm.source_chain(root)
    sys.path.insert(0, str(root))
    module = types.ModuleType("residual_check")
    module.__file__ = str(root / "residual_check.py")
    module.__package__ = ""
    sys.modules["residual_check"] = module
    exec(compile(forced_source(root, factor, r), module.__file__, "exec"), module.__dict__)
    sys.argv = [str(root / "module2_run.py"), "_lworker", job, out]
    runpy.run_path(sys.argv[0], run_name="__main__")


def selected(q, recs, replay, plan_path):
    require(replay["status"] == "D1_NYQUIST_REPLAY_COMPLETE_IMPL_REVIEW_REQUIRED"
            and replay["engineering_criteria_met"] and not replay["blockers"],
            "previous replay did not meet engineering criteria")
    require(replay["script_sha256"] == REPLAY_SHA and replay["plan_sha256"] == sha(plan_path),
            "replay script/plan hash mismatch")
    require(replay["attempted"] == replay["new_valid"] == 60 and
            replay["previous_successes_unchanged"] == 32 and
            replay["recovered_previous_failures"] == 28, "unexpected replay results")
    attempts = replay["attempts"]
    require(len(attempts) == 60, "previous replay attempt count mismatch")
    for a, job in zip(attempts, q.expected_jobs(q.PROBE_EVENTS)):
        ev, pool, k = job
        require((a["event"], a["pool"], a["candidate"]) == job, "attempt identity mismatch")
        row = recs[ev][1]["pools"][pool][k]
        require(all(a[key] == row[key] for key in ("row", "permutation_position", "parameter_sha256")),
                "parameter identity mismatch")
        require(a["valid"] and not a["duplicate_waveform"] and a["waveform_sha256"],
                "invalid prior waveform")
    subset = [a for a in attempts if a["pool"].endswith("_EOB") and a["candidate"] in (0, 1)]
    require(len(subset) == 12, "invalid fixed convergence subset")
    for a in subset:
        require(a["retry_factors"] in ([1], [1, 2]), "baseline factor not 1x or 2x")
    return subset


def projected(f, hp, hc, ctx, sample, rc):
    require(f.shape == hp.shape == hc.shape == ctx["f"].shape, "waveform shape mismatch")
    require(np.isfinite(f).all() and np.isfinite(hp).all() and np.isfinite(hc).all()
            and np.allclose(f, ctx["f"]), "nonfinite or different grid")
    band = ctx["band"]
    a = np.array([rc.project(f, hp, hc, i, sample, ctx["seg_on"])[band] *
                  ctx["calf"][i] * ctx["sw"][i] for i in ctx["ifos"]], dtype="<c8")
    require(np.isfinite(a).all() and np.any(a != 0), "projected waveform nonfinite or zero")
    a.real[a.real == 0] = 0.0
    a.imag[a.imag == 0] = 0.0
    return a


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def measure(a, b):
    require(a.shape == b.shape, "incompatible projections")
    # Use the actual downstream complex64 vector, accumulate in complex128.
    x, y = a.astype(np.complex128).ravel(), b.astype(np.complex128).ravel()
    nx, ny = float(np.linalg.norm(x)), float(np.linalg.norm(y))
    d = float(np.linalg.norm(y - x))
    require(nx > 0 and ny > 0 and np.isfinite([nx, ny, d]).all(), "invalid vector norm")
    rel = d / ny                    # higher-factor reference
    real_overlap = float(np.vdot(x, y).real / (nx * ny))
    return {"baseline_norm": nx, "higher_norm": ny, "absolute_whitened_l2_error": d,
            "relative_whitened_l2_error": rel,
            "raw_real_overlap": real_overlap,
            "threshold_met": bool(d <= ABS_LIMIT and rel <= REL_LIMIT)}


def generate(root, rec, ctx, row, factor, pm, q, timeout):
    import residual_check as rc
    st, label = q.eob_settings(ctx["st"]), q.EOB_LABEL
    require("deltaT" not in st["wf_args"], "frozen wf_args override deltaT")
    require(int(round(st["duration"] * st["srate"])) * factor <= 16_777_216,
            "TD memory engineering bound exceeded")
    sample = {k: float(ctx["tab"][row["row"], j]) for j, k in enumerate(pm.FIELDS)}
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for k in q.THREAD_ENV:
        env[k] = "1"
    with tempfile.TemporaryDirectory(prefix="d1_convergence_") as tmp:
        job, out = Path(tmp) / "job.json", Path(tmp) / "out.npz"
        job.write_text(json.dumps({"label": label, "st": st, "samples": [sample]}, allow_nan=False),
                       encoding="utf-8")
        try:
            proc = subprocess.run([sys.executable, str(Path(__file__).resolve()), "--_worker",
                                   str(root), str(factor), str(job), str(out)], cwd=tmp, env=env,
                                  capture_output=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired:
            return None, "TIMEOUT"
        if proc.returncode != 0 or not out.is_file() or out.stat().st_size == 0:
            return None, f"NATIVE_WORKER_EXIT_{proc.returncode}"
        try:
            with np.load(out, allow_pickle=False) as z:
                if not bool(z["ok"][0]):
                    return None, "MODEL_ERROR: " + str(z["err"][0])[:200]
                arr = projected(z["f"], z["hp"][0], z["hc"][0], ctx, sample, rc)
            return arr, None
        except Exception as e:
            return None, f"OUTPUT_ERROR: {type(e).__name__}: {e}"[:250]


def self_test():
    a = np.array([3+4j, 0j], dtype="<c8")
    assert measure(a, a)["threshold_met"]
    b = a * np.complex64(1.02)
    assert not measure(a, b)["threshold_met"]
    assert measure(a, a)["absolute_whitened_l2_error"] == 0
    assert digest(a) == digest(a.copy())
    assert measure(a, -a)["raw_real_overlap"] == -1
    print("SYNTHETIC CONVERGENCE METRIC SELF-TEST: PASS")
    return 0


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--_worker":
        worker(sys.argv[2:])
        return 0
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--authorize-convergence-only", action="store_true")
    ap.add_argument("--plan", type=Path)
    ap.add_argument("--replay", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.home() / "gw")
    ap.add_argument("--pe-dir", type=Path, default=Path.home() / "gwdata/pe")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    require(args.authorize_convergence_only and args.plan and args.replay and args.out,
            "explicit engineering-only authorization and paths required")
    require(not args.out.exists(), "preserve existing output; choose new filename")
    root, pe_root = args.root.resolve(strict=True), args.pe_dir.resolve(strict=True)
    require(root.name == "gw" and pe_root.name == "pe" and pe_root.parent.name == "gwdata",
            "expected historical roots")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(p) for p in (root, pe_root)),
            "output must be outside historical source and PE roots")
    r, q, pm = modules()
    chain = pm.source_chain(root)
    recs = q.get_records(q.read_json(args.plan), pm)
    replay = q.read_json(args.replay)
    subset = selected(q, recs, replay, args.plan)
    require(chain == replay["historical_source_chain"], "historical source chain mismatch")
    forced_hashes = {str(f): hashlib.sha256(forced_source(root, f, r).encode()).hexdigest()
                     for f in (1, 2, 4)}
    require(hashlib.sha256(r.patched_text(root).encode()).hexdigest()
            == replay["patched_residual_check_normalized_sha256"], "replay patched source hash mismatch")
    sys.path.insert(0, str(root))
    versions, errors = q.dependency_check()
    require(not errors and versions == replay["versions"], "environment differs from previous replay")
    require(not q.version_differences(recs, root, pm, versions), "historical recorded version mismatch")
    result = {"stage": "D1-0 EOB sampling convergence screen", "version": "1.0",
              "status": "D1_CONVERGENCE_IN_PROGRESS", "script_sha256": sha(Path(__file__)),
              "replay_sha256": sha(args.replay), "plan_sha256": sha(args.plan),
              "historical_source_chain": chain, "forced_source_hashes": forced_hashes,
              "versions": versions, "planned_pairs": 12, "planned_generations": 24,
              "attempted_generations": 0, "relative_l2_limit": REL_LIMIT,
              "absolute_whitened_l2_limit": ABS_LIMIT,
              "per_generation_timeout_seconds": TIMEOUT, "total_budget_seconds": BUDGET,
              "selected": [{"event": a["event"], "pool": a["pool"], "candidate": a["candidate"],
                            "row": a["row"], "parameter_sha256": a["parameter_sha256"],
                            "baseline_factor": a["retry_factors"][-1],
                            "baseline_expected_sha256": a["waveform_sha256"]} for a in subset],
              "pairs": [], "blockers": [],
              "scientific_execution_authorized": False, "full_population_capacity_verified": False,
              "historical_CEFG_provenance_verified": False,
              "strain_access": False, "fits": False, "simulations_of_noise": False}
    q.save_initial(args.out, result)
    start = time.monotonic()
    current, ctx = None, None
    try:
        for a in subset:
            ev, pool, k = a["event"], a["pool"], a["candidate"]
            rec = recs[ev][1]
            if ev != current:
                ctx = None
                ctx = q.load_context(root, pe_root, rec, pm)
                current = ev
            row = rec["pools"][pool][k]
            f0 = a["retry_factors"][-1]
            p = {"event": ev, "pool": pool, "candidate": k, "row": row["row"],
                 "baseline_factor": f0, "higher_factor": 2*f0,
                 "baseline_reproduced": False, "generations": [], "metrics": None,
                 "threshold_met": False}
            result["pairs"].append(p)
            arrs = []
            for fac in (f0, 2*f0):
                remaining = BUDGET - (time.monotonic() - start)
                if remaining <= 1:
                    result["status"] = "D1_CONVERGENCE_TIME_BUDGET_STOP"
                    break
                tick = time.monotonic()
                x, reason = generate(root, rec, ctx, row, fac, pm, q, min(TIMEOUT, remaining))
                result["attempted_generations"] += 1
                fp = digest(x) if x is not None else None
                p["generations"].append({"factor": fac, "valid": x is not None, "sha256": fp,
                                         "reason": reason, "seconds": round(time.monotonic()-tick, 3)})
                arrs.append(x)
                q.update_record(args.out, result)
                print(f"{ev} {pool} candidate={k} factor={fac} {'OK' if x is not None else reason}",
                      file=sys.stderr, flush=True)
            if result["status"].endswith("_STOP"):
                break
            if len(arrs) == 2 and arrs[0] is not None and arrs[1] is not None:
                p["baseline_reproduced"] = digest(arrs[0]) == a["waveform_sha256"]
                p["metrics"] = measure(arrs[0], arrs[1])
                p["threshold_met"] = bool(p["baseline_reproduced"] and p["metrics"]["threshold_met"])
            q.update_record(args.out, result)
            print(f"{ev} {pool} candidate={k} metrics={p['metrics']} baseline_reproduced={p['baseline_reproduced']}",
                  file=sys.stderr, flush=True)
            del arrs
        else:
            result["status"] = "D1_CONVERGENCE_COMPLETE_REVIEW_REQUIRED"
    except Exception as e:
        result["status"] = "D1_CONVERGENCE_BLOCKED"
        result["blockers"].append(f"{type(e).__name__}: {e}")
    finally:
        rows = result["pairs"]
        result["baseline_reproduced_count"] = sum(p["baseline_reproduced"] for p in rows)
        result["pairs_with_metrics"] = sum(p["metrics"] is not None for p in rows)
        result["pairs_passing"] = sum(p["threshold_met"] for p in rows)
        result["engineering_criteria_met"] = (not result["blockers"] and
            result["attempted_generations"] == 24 and result["pairs_passing"] == 12)
        result["elapsed_seconds"] = round(time.monotonic() - start, 3)
        q.update_record(args.out, result)
    print(json.dumps({k: result[k] for k in ("status", "blockers", "planned_pairs",
        "planned_generations", "attempted_generations", "baseline_reproduced_count",
        "pairs_with_metrics", "pairs_passing", "engineering_criteria_met", "pairs", "elapsed_seconds")},
        indent=2))
    return 0 if result["engineering_criteria_met"] else 2


if __name__ == "__main__":
    sys.exit(main())
