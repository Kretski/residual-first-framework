#!/usr/bin/env python3
"""D1-0 engineering-only diagnosis of three previously failed EOB pairs.

Exactly calibration_EOB candidate 0 of each of the three fixed probe events.
Reuse the frozen convergence generator, baseline and higher sampling factors,
and verify BOTH waveform hashes against the completed convergence report.
No noise, strain, Lambda fit, new PE candidates, or scientific gate.
Common time/phase alignment is descriptive ONLY; original thresholds and
failed verdict remain unchanged. No writes to historical source/data.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import sys
import time

sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar

CONV_SHA = "441ff1b0c3b78f3344d22be761dcaa592bf77eeeeeebb579c43d2b6dc7fd0205"
EVENTS = ("GW230627_015337", "GW230924_124453", "GW150914")
FIXED_POOL = "calibration_EOB"
FIXED_CANDIDATE = 0
TIMEOUT = 180.0
BUDGET = 1200.0
DELAY_BOUND_SAMPLES = 2.0
N_DELAY_GRID = 401


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(4 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def modules():
    path = Path(__file__).with_name("d1_eob_convergence_v1.py").resolve()
    require(path.is_file() and sha(path) == CONV_SHA, "frozen convergence script/hash mismatch")
    import d1_eob_convergence_v1 as c
    require(Path(c.__file__).resolve() == path, "unexpected convergence module")
    r, q, pm = c.modules()
    return c, r, q, pm


def phase_metrics(a, b, fb, dt):
    """Diagnose b ≈ a*exp(i*phi - 2*pi*i*f*t), same phase/delay for all detectors.
    No amplitude rescaling, no per-detector shifts, no modification of caller arrays.
    Optimize the scalar delay within a fixed ±2 baseline-sample bound, with exact
    phase optimum at every delay. The objective uses directly computed mismatch
    for the final error (no cancellation in 1-match).
    """
    x, y = np.asarray(a, dtype=np.complex128), np.asarray(b, dtype=np.complex128)
    f = np.asarray(fb, dtype=np.float64)
    require(x.ndim == 2 and x.shape == y.shape and x.shape[1] == f.size, "shape mismatch")
    require(f.ndim == 1 and f.size >= 2 and np.isfinite(f).all() and (np.diff(f)>0).all()
            and np.isfinite(dt) and dt > 0 and np.isfinite(x).all() and np.isfinite(y).all(),
            "invalid diagnostic inputs")
    nx, ny = float(np.linalg.norm(x)), float(np.linalg.norm(y))
    require(nx > 0 and ny > 0, "zero norm")
    cross = np.sum(np.conj(x) * y, axis=0)
    # Center frequency solely for numerical stability of the correlation.
    pivot = float(np.dot(f, np.abs(cross)) / np.sum(np.abs(cross))) if np.any(cross) else float(f.mean())
    omega = 2*np.pi*(f - pivot)*dt
    def corr(s):
        return np.sum(cross * np.exp(1j*omega*s))
    def score(s):
        return float(abs(corr(s))/(nx*ny))
    def phase(s):
        # phase at the pivot, not at f=0
        return float(np.angle(corr(s)))
    def err(z):
        d = float(np.linalg.norm(y-z))
        return {"absolute_whitened_l2_error": d, "relative_whitened_l2_error": d/ny}
    grid = np.linspace(-DELAY_BOUND_SAMPLES, DELAY_BOUND_SAMPLES, N_DELAY_GRID)
    values = np.array([score(s) for s in grid])
    k = int(np.argmax(values))
    candidates = [(float(grid[k]), float(values[k])), (0., score(0.))]
    if 0 < k < len(grid)-1:
        opt = minimize_scalar(lambda s: -score(s), bounds=(grid[k-1], grid[k+1]),
                              method="bounded", options={"xatol": 1e-10, "maxiter": 100})
        require(opt.success and np.isfinite(opt.x), "delay optimization failed")
        candidates.append((float(opt.x), score(opt.x)))
    s, best = max(candidates, key=lambda a: a[1])
    phi0, phi = phase(0.), phase(s)
    raw = err(x)
    ph = err(x*np.exp(1j*phi0))
    aligned = err(x*np.exp(1j*(phi-omega*s)))
    amplitude = float(np.linalg.norm(np.abs(y)-np.abs(x)))
    r0 = raw["absolute_whitened_l2_error"]
    ra = aligned["absolute_whitened_l2_error"]
    return {
        "raw": raw,
        "phase_only": {**ph, "phase_rad": phi0},
        "common_delay_and_phase": {
            **aligned, "delay_seconds": s*dt, "delay_microseconds": s*dt*1e6,
            "delay_in_baseline_samples": s, "phase_at_pivot_rad": phi,
            "pivot_hz": pivot, "sample_interval_seconds": dt,
            "phase_at_zero_hz_rad_wrapped": float(np.angle(np.exp(1j*(phi+2*np.pi*pivot*s*dt)))),
            "normalized_overlap_after_alignment": best,
            "search_boundary_reached": bool(abs(s) >= DELAY_BOUND_SAMPLES-1e-8),
            "fraction_squared_raw_error_removed": None if r0 == 0 else 1-(ra/r0)**2,
        },
        "amplitude_only_difference_lower_bound": {
            "absolute_whitened_l2_error": amplitude,
            "relative_whitened_l2_error": amplitude/ny,
        },
        "alignment_model": "higher ~= baseline*exp(i*phi_pivot - 2*pi*i*(f-f_pivot)*delay)",
    }


def self_test():
    f = np.linspace(20, 512, 2048)
    x = np.array([(1+0.2j)*np.exp(-f/400), (0.4-0.7j)*np.exp(-f/300)])
    original = x.copy()
    dt = 1/2048
    delay = 0.37*dt
    phi0 = 0.12
    y = x*np.exp(1j*(phi0-2*np.pi*f*delay))
    m = phase_metrics(x, y, f, dt)
    r = m["common_delay_and_phase"]
    assert abs(r["delay_seconds"]-delay) < 1e-8
    assert abs(r["phase_at_zero_hz_rad_wrapped"]-phi0) < 1e-5
    assert r["relative_whitened_l2_error"] < 1e-6
    assert m["raw"]["relative_whitened_l2_error"] > 0.01
    assert np.array_equal(x, original)
    p = phase_metrics(x, x*np.exp(0.2j), f, dt)
    assert p["phase_only"]["relative_whitened_l2_error"] < 1e-12
    assert abs(p["common_delay_and_phase"]["delay_seconds"]) < 1e-8
    z = phase_metrics(x, y*1.03, f, dt)
    assert abs(z["common_delay_and_phase"]["relative_whitened_l2_error"]-0.03/1.03) < 1e-7
    assert abs(z["amplitude_only_difference_lower_bound"]["relative_whitened_l2_error"]-0.03/1.03) < 1e-12
    z = phase_metrics(x, x, f, dt)
    assert z["raw"]["absolute_whitened_l2_error"] == 0
    assert z["common_delay_and_phase"]["fraction_squared_raw_error_removed"] is None
    print("SYNTHETIC COMMON TIME/PHASE DIAGNOSTIC SELF-TEST: PASS")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--authorize-phase-diagnostic-only", action="store_true")
    ap.add_argument("--plan", type=Path)
    ap.add_argument("--replay", type=Path)
    ap.add_argument("--convergence", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.home()/"gw")
    ap.add_argument("--pe-dir", type=Path, default=Path.home()/"gwdata/pe")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    require(args.authorize_phase_diagnostic_only and args.plan and args.replay and args.convergence
            and args.out, "explicit engineering-only authorization and input/output required")
    require(not args.out.exists(), "preserve existing output; choose new filename")
    root, pe_root = args.root.resolve(strict=True), args.pe_dir.resolve(strict=True)
    require(root.name == "gw" and pe_root.name == "pe" and pe_root.parent.name == "gwdata",
            "expected historical roots")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(p) for p in (root, pe_root)),
            "output must be outside historical source and PE roots")
    c, r, q, pm = modules()
    chain = pm.source_chain(root)
    recs = q.get_records(q.read_json(args.plan), pm)
    replay, old = q.read_json(args.replay), q.read_json(args.convergence)
    subset = c.selected(q, recs, replay, args.plan)
    require(old["script_sha256"] == CONV_SHA and old["plan_sha256"] == sha(args.plan)
            and old["replay_sha256"] == sha(args.replay), "convergence input hashes mismatch")
    require(old["status"] == "D1_CONVERGENCE_COMPLETE_REVIEW_REQUIRED" and not old["blockers"]
            and not old["engineering_criteria_met"] and old["pairs_passing"] == 0
            and old["baseline_reproduced_count"] == old["pairs_with_metrics"] == old["planned_pairs"] == 12
            and old["planned_generations"] == old["attempted_generations"] == 24
            and old["relative_l2_limit"] == c.REL_LIMIT and old["absolute_whitened_l2_limit"] == c.ABS_LIMIT,
            "unexpected original convergence result; no diagnostic")
    require(chain == old["historical_source_chain"] == replay["historical_source_chain"],
            "historical source chain mismatch")
    require(hashlib.sha256(r.patched_text(root).encode()).hexdigest()
            == replay["patched_residual_check_normalized_sha256"], "replay source mismatch")
    forced_hashes = {str(f): hashlib.sha256(c.forced_source(root,f,r).encode()).hexdigest() for f in (1,2,4)}
    require(forced_hashes == old["forced_source_hashes"], "forced source differs")
    prior = {(x["event"],x["pool"],x["candidate"]):x for x in old["pairs"]}
    require(len(prior) == len(old["pairs"]) == 12, "invalid previous pair identity")
    fixed = []
    for ev in EVENTS:
        key = (ev,FIXED_POOL,FIXED_CANDIDATE)
        a = next(x for x in subset if (x["event"],x["pool"],x["candidate"])==key)
        p = prior[key]
        f0 = a["retry_factors"][-1]
        require(p["row"] == a["row"] and p["baseline_factor"] == f0 and p["higher_factor"] == 2*f0
                and p["baseline_reproduced"] and not p["threshold_met"], "prior pair mismatch")
        require(len(p["generations"]) == 2 and all(g["valid"] and g["sha256"] for g in p["generations"])
                and [g["factor"] for g in p["generations"]] == [f0,2*f0]
                and p["generations"][0]["sha256"] == a["waveform_sha256"], "prior generation lineage mismatch")
        fixed.append((a,p))
    sys.path.insert(0,str(root))
    versions, errors = q.dependency_check()
    require(not errors and versions == old["versions"] == replay["versions"], "environment mismatch")
    require(not q.version_differences(recs,root,pm,versions), "historical version mismatch")
    result = {
        "stage":"D1-0 post-convergence engineering diagnosis", "version":"1.0",
        "status":"D1_PHASE_DIAGNOSTIC_IN_PROGRESS", "script_sha256":sha(Path(__file__)),
        "input_sha256":{"plan":sha(args.plan),"replay":sha(args.replay),"convergence":sha(args.convergence)},
        "historical_source_chain":chain,"forced_source_hashes":forced_hashes,"versions":versions,
        "planned_pairs":3,"planned_generations":6,"attempted_generations":0,
        "delay_bound_baseline_samples":DELAY_BOUND_SAMPLES,"delay_grid_points":N_DELAY_GRID,
        "per_generation_timeout_seconds":TIMEOUT,"generation_budget_seconds":BUDGET,
        "pair_selection":[{"event":a["event"],"pool":FIXED_POOL,"candidate":0,"row":a["row"],
                           "parameter_sha256":a["parameter_sha256"],"factors":[p["baseline_factor"],p["higher_factor"]],
                           "expected_waveform_sha256":[g["sha256"] for g in p["generations"]]} for a,p in fixed],
        "original_convergence_verdict":"FAIL_PRESERVED", "original_pairs_passing":0,
        "original_relative_l2_limit":c.REL_LIMIT,"original_absolute_whitened_l2_limit":c.ABS_LIMIT,
        "scientific_execution_authorized":False,"strain_access":False,"noise_simulations":False,
        "lambda_fit":False,"aligned_waveforms_used_for_science":False,"pairs":[],"blockers":[],
    }
    q.save_initial(args.out,result)
    start = time.monotonic()
    try:
        for a,p in fixed:
            ev = a["event"]
            row = recs[ev][1]["pools"][FIXED_POOL][0]
            ctx = q.load_context(root,pe_root,recs[ev][1],pm)
            entry = {"event":ev,"pool":FIXED_POOL,"candidate":0,"row":row["row"],
                     "baseline_factor":p["baseline_factor"],"higher_factor":p["higher_factor"],
                     "generations":[],"both_hashes_reproduced":False,"metrics":None}
            result["pairs"].append(entry)
            arrs = []
            for oldgen in p["generations"]:
                remaining = BUDGET-(time.monotonic()-start)
                require(remaining>1,"engineering time budget exhausted")
                fac = oldgen["factor"]
                tick=time.monotonic()
                result["attempted_generations"]+=1
                q.update_record(args.out,result)
                x, reason = c.generate(root,recs[ev][1],ctx,row,fac,pm,q,min(TIMEOUT,remaining))
                fp = c.digest(x) if x is not None else None
                entry["generations"].append({"factor":fac,"sha256":fp,"expected_sha256":oldgen["sha256"],
                                             "hash_reproduced":fp==oldgen["sha256"],"reason":reason,
                                             "seconds":round(time.monotonic()-tick,3)})
                q.update_record(args.out,result)
                print(f"{ev} factor={fac} hash_reproduced={fp==oldgen['sha256']}",flush=True,file=sys.stderr)
                require(x is not None and fp==oldgen["sha256"], "generation failed or prior hash mismatch: "+str(reason))
                arrs.append(x)
            entry["both_hashes_reproduced"]=True
            raw = c.measure(*arrs)
            # Same raw metric, no reclassification; both stored hashes prove input equality.
            require(not raw["threshold_met"] and all(np.isclose(raw[k],p["metrics"][k],rtol=1e-8,atol=1e-10)
                    for k in ("absolute_whitened_l2_error","relative_whitened_l2_error","raw_real_overlap")),
                    "stored raw metric not reproduced")
            entry["original_raw_metrics"]=raw
            dt=1/(ctx["st"]["srate"]*p["baseline_factor"])
            entry["metrics"]=phase_metrics(*arrs,ctx["fb"],dt)
            q.update_record(args.out,result)
            print(f"{ev} diagnostics: {json.dumps(entry['metrics'],allow_nan=False)}",flush=True,file=sys.stderr)
            del arrs,ctx
        result["status"]="D1_PHASE_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED"
    except Exception as e:
        result["status"]="D1_PHASE_DIAGNOSTIC_BLOCKED"
        result["blockers"].append(f"{type(e).__name__}: {e}")
    finally:
        result["pairs_with_metrics"]=sum(p["metrics"] is not None for p in result["pairs"])
        result["both_hashes_reproduced_count"]=sum(p["both_hashes_reproduced"] for p in result["pairs"])
        result["elapsed_seconds"]=round(time.monotonic()-start,3)
        q.update_record(args.out,result)
    print(json.dumps({k:result[k] for k in ("status","blockers","attempted_generations","pairs_with_metrics",
          "both_hashes_reproduced_count","original_convergence_verdict","pairs","elapsed_seconds")},indent=2,allow_nan=False))
    return 0 if result["status"]=="D1_PHASE_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED" else 2


if __name__=="__main__":
    sys.exit(main())
