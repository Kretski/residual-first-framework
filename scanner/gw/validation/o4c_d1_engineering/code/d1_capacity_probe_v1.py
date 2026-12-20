#!/usr/bin/env python3
"""D1-0, bounded historical waveform engineering probe. NOT a statistical gate.

Precheck imports the actual dependencies and verifies historical provenance
records; explicitly authorized probe generates only fixed candidate waveforms
for two known difficult events plus one reference/control event. No strain,
noise draws, likelihood calculation, residual analysis, fits or source edits.
"""
from __future__ import annotations

import argparse
import hashlib
import importlib
import importlib.metadata
import json
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode = True
import numpy as np

VERSION = "1.0"
PLAN_SCRIPT_SHA = "28f6153517dec90ba10cb82737cbab77198d8d8df127c498f5e67e7810cf735c"
EXPECTED_PLAN_STATUS = "D1_POOL_CANDIDATES_READY_PENDING_PROVENANCE_AND_CAPACITY"
PROBE_EVENTS = ("GW230627_015337", "GW230924_124453", "GW150914")
PER_POOL = {"calibration_XPHM": 2, "calibration_EOB": 8, "check_XPHM": 2, "check_EOB": 8}
EOB_LABEL = "C00:SEOBNRv5PHM"
ATTEMPT_TIMEOUT = 180.0
TOTAL_BUDGET = 1800.0
THREAD_ENV = ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS")


def sha(p):
    h = hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda: f.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read_json(p):
    return json.loads(Path(p).read_text(encoding="utf-8-sig"))


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def load_plan_module():
    path = Path(__file__).with_name("d1_pool_plan_v1.py")
    require(path.is_file() and sha(path) == PLAN_SCRIPT_SHA, "pool planner file/hash mismatch")
    import d1_pool_plan_v1 as pm
    require(Path(pm.__file__).resolve() == path.resolve(), "unexpected planner module")
    return pm


def expected_jobs(events):
    return [(ev, pool, k) for ev in events for pool, n in PER_POOL.items() for k in range(n)]


def eob_settings(st):
    # Verbatim transformation of the frozen v3 eob_settings algorithm.
    st2 = json.loads(json.dumps(st))
    for k, v in list(st2.items()):
        if isinstance(v, str) and "IMRPhenomXPHM" in v:
            st2[k] = "SEOBNRv5PHM"
    if isinstance(st2.get("wf_args"), dict):
        st2["wf_args"] = {k: v for k, v in st2["wf_args"].items()
                          if not any(t in k for t in ("PhenomX", "SpinTaylor", "Prec", "MB"))}
    return st2


def get_records(plan, pm):
    require(plan["status"] == EXPECTED_PLAN_STATUS and not plan["blockers"],
            "pool plan not passed")
    require(plan["script_sha256"] == PLAN_SCRIPT_SHA, "unexpected pool planner hash in report")
    require(plan["numpy"] == np.__version__, "NumPy differs from candidate planning")
    require(plan["python"] == sys.executable, "Python interpreter differs from candidate planning")
    require(plan["source_chain"] == {"v1": pm.V1, "v2": pm.V2, "v3": pm.V3},
            "source-chain mismatch in report")
    recs = {}
    for coh, n in pm.COUNTS.items():
        rows = plan["cohorts"][coh]["events"]
        require(len(rows) == n, "cohort count mismatch")
        for r in rows:
            ev = r["event"]
            require(pm.EVENT.fullmatch(ev) is not None and ev not in recs, "invalid or repeated event")
            require(r["all_candidate_caps_met"] and r["candidate_row_and_exact_parameter_disjointness"],
                    "candidate ledger failed")
            require(set(r["pools"]) == set(PER_POOL), "unexpected candidate pools")
            all_rows = [v for pool in r["pools"].values() for v in pool]
            require(all(len(pool) == pm.CAP for pool in r["pools"].values()), "candidate cap mismatch")
            require(len({v["row"] for v in all_rows}) == len(all_rows) and
                    len({v["parameter_sha256"] for v in all_rows}) == len(all_rows), "candidate overlap")
            recs[ev] = (coh, r)
    require(set(PROBE_EVENTS) <= set(recs), "required probe event missing")
    return recs


def dependency_check():
    versions, errors = {}, []
    names = ("numpy", "scipy", "h5py", "lal", "lalsimulation", "bilby", "pyseobnr")
    for name in names:
        try:
            mod = importlib.import_module(name)
            v = getattr(mod, "__version__", None)
            if v is None:
                try:
                    v = importlib.metadata.version(name)
                except importlib.metadata.PackageNotFoundError:
                    v = "unknown"
            versions[name] = str(v)
        except Exception as e:
            errors.append(f"{name}: {type(e).__name__}: {e}")
    try:
        from pyseobnr.generate_waveform import GenerateWaveform
        require(callable(GenerateWaveform), "GenerateWaveform not callable")
        versions["pyseobnr.GenerateWaveform"] = "imported"
    except Exception as e:
        errors.append(f"pyseobnr.generate_waveform.GenerateWaveform: {type(e).__name__}: {e}")
    versions["python"] = sys.version.split()[0]
    return versions, errors


def verified_metadata(root, rec, pm):
    stem = pm.local_name(rec["event"] + "__" + rec["label"].replace(":", "_"))
    p = pm.safe_path(root, "cache_module1/" + stem + ".json")
    require(sha(p) == rec["basis_meta_sha256"], "basis metadata changed")
    m = read_json(p)
    require(m["event"] == rec["event"] and m["label"] == rec["label"] and
            m["pe_sha256"] == rec["pe_sha256"] and m["npz_sha256"] == rec["basis_npz_sha256"],
            "basis metadata identity mismatch")
    return stem, m


def version_differences(recs, root, pm, versions):
    variants = []
    for ev, (coh, rec) in recs.items():
        _, m = verified_metadata(root, rec, pm)
        old = m.get("versions", {})
        delta = {k: {"historical": str(v), "current": versions.get(k, "not checked")}
                 for k, v in old.items()
                 if k in versions and str(v) != versions[k]}
        if delta:
            variants.append({"event": ev, "differences": delta})
    return variants


def read_config(path, label):
    import h5py
    # Match f3.read_label's config extraction, without reading PE psds or
    # other groups. Reject external/soft link and external dataset storage.
    cfg = {}
    with h5py.File(path, "r") as f:
        def child(g, k):
            require(isinstance(g.get(k, getlink=True), h5py.HardLink), "nonlocal HDF5 link")
            x = g[k]
            if isinstance(x, h5py.Dataset):
                require(not x.is_virtual and not x.external, "external HDF5 storage")
            return x
        group = child(f, label)
        if "config_file" in group:
            import f3_derivatives as f3
            g = child(group, "config_file")
            def capture(name, obj):
                if isinstance(obj, h5py.Dataset):
                    require(not obj.is_virtual and not obj.external, "external HDF5 config")
                    cfg[name.split("/")[-1].replace("_", "-")] = f3.text(obj[()])
            # visititems follows hard links, not soft/external links.
            g.visititems(capture)
    return cfg


def load_context(root, pe_root, rec, pm):
    import f3_derivatives as f3
    import module1_calibration as cal
    import residual_check as rc
    stem, meta = verified_metadata(root, rec, pm)
    pe_path = pm.safe_path(pe_root, pm.local_name(rec["pe_file"]))
    require(sha(pe_path) == rec["pe_sha256"], "PE bytes changed")
    base = pm.safe_path(root, "cache_module1/" + stem + ".npz")
    require(sha(base) == rec["basis_npz_sha256"], "basis archive bytes changed")
    tab, ll = pm.read_posterior(pe_path, rec["label"])
    require(len(tab) == meta["nsamp"], "posterior row count changed")
    expected = pm.candidates(tab, ll, rec["basis_prefix_end_upper"], rec["excluded_prefix_end_exclusive"])
    require(expected["pools"] == rec["pools"] and expected["reference_row"] == rec["reference_row"],
            "reconstructed pool ledger mismatch")
    st = f3.settings(read_config(pe_path, rec["label"]))
    seg_on = float(tab[rec["reference_row"], pm.FIELDS.index("geocent_time")]) + rc.POST_TRIGGER - st["duration"]
    ifos = meta["ifos"]
    require(isinstance(ifos, list) and 1 <= len(ifos) <= 4 and len(set(ifos)) == len(ifos)
            and all(i in ("H1", "L1", "V1", "K1") for i in ifos), "invalid detector identity")
    # Only load small reference-grid/calibration arrays, not basis matrices.
    with np.load(base, allow_pickle=False) as z:
        fb = z["fb"].astype(float)
        require(fb.ndim == 1 and len(fb) >= 2 and np.isfinite(fb).all() and (np.diff(fb) > 0).all(),
                "invalid reference frequency grid")
        df = fb[1] - fb[0]
        sw, calf = {}, {}
        for i in ifos:
            w = z[f"sw_{i}"].astype(np.float64)
            require(w.shape == fb.shape and np.isfinite(w).all() and (w >= 0).all(), "invalid whitening")
            # exactly the weight reconstruction in historical module1_run.load
            with np.errstate(divide="ignore", invalid="ignore"):
                sw[i] = np.sqrt(4 * df / (4 * df / w**2))
            pri = {k: z[f"pri_{i}_{k}"] for k in ("freqs", "mu_a", "sg_a", "mu_p", "sg_p")}
            calf[i] = cal.SplineBasis(pri).mean_factor(fb)
            require(np.isfinite(calf[i]).all() and np.isfinite(sw[i]).all(), "invalid calibration/weights")
    n = int(round(st["duration"] * st["srate"]))
    require(2 <= n <= 16_777_216, "engineering cap on time-domain sample count exceeded")
    f = np.fft.rfftfreq(n, 1 / st["srate"])
    band = (f >= st["f_an"]) & (f <= st["f_high"])
    require(f[band].shape == fb.shape and np.allclose(f[band], fb), "grid differs from basis cache")
    return {"tab": tab, "st": st, "seg_on": seg_on, "ifos": ifos, "sw": sw,
            "calf": calf, "fb": fb, "band": band, "f": f}


def project_fingerprint(f, hp, hc, ctx, sample, rc):
    require(f.shape == hp.shape == hc.shape == ctx["f"].shape, "waveform shape mismatch")
    require(np.isfinite(f).all() and np.isfinite(hp).all() and np.isfinite(hc).all()
            and np.allclose(f, ctx["f"]), "nonfinite or different grid")
    band = ctx["band"]
    # same projection and cast as v3.project_w / gen_set
    a = np.array([rc.project(f, hp, hc, i, sample, ctx["seg_on"])[band] *
                  ctx["calf"][i] * ctx["sw"][i] for i in ctx["ifos"]], dtype="<c8")
    require(np.isfinite(a).all() and np.any(a != 0), "projected waveform nonfinite or zero")
    a.real[a.real == 0] = 0.0
    a.imag[a.imag == 0] = 0.0
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def generate_one(root, rec, ctx, pool, row, pm, timeout):
    import residual_check as rc
    st = ctx["st"]
    label = rec["label"]
    if pool.endswith("_EOB"):
        st, label = eob_settings(st), EOB_LABEL
    sample = {k: float(ctx["tab"][row["row"], j]) for j, k in enumerate(pm.FIELDS)}
    env = dict(os.environ)
    env["PYTHONDONTWRITEBYTECODE"] = "1"
    for k in THREAD_ENV:
        env[k] = "1"
    # Call the exact frozen, isolated v2 worker with a single candidate.
    # No automatic retry or fallback; record all native failures/timeouts.
    with tempfile.TemporaryDirectory(prefix="d1_capacity_") as tmp:
        job, out = Path(tmp) / "job.json", Path(tmp) / "out.npz"
        job.write_text(json.dumps({"label": label, "st": st, "samples": [sample]}, allow_nan=False),
                       encoding="utf-8")
        try:
            p = subprocess.run([sys.executable, str(root / "module2_run.py"), "_lworker",
                                str(job), str(out)], cwd=tmp, env=env,
                               capture_output=True, timeout=timeout, check=False)
        except subprocess.TimeoutExpired:
            return False, None, "TIMEOUT"
        if p.returncode != 0 or not out.is_file() or out.stat().st_size == 0:
            return False, None, f"NATIVE_WORKER_EXIT_{p.returncode}"
        try:
            with np.load(out, allow_pickle=False) as z:
                if not bool(z["ok"][0]):
                    return False, None, "MODEL_ERROR: " + str(z["err"][0])[:200]
                fp = project_fingerprint(z["f"], z["hp"][0], z["hc"][0], ctx, sample, rc)
            return True, fp, None
        except Exception as e:
            return False, None, f"OUTPUT_ERROR: {type(e).__name__}: {e}"[:250]


def summarize(result):
    print(json.dumps({k: result[k] for k in ("status", "blockers", "versions", "historical_version_difference_events",
                                           "planned_attempts", "attempted", "cells", "elapsed_seconds") if k in result},
                     indent=2, allow_nan=False))


def save_initial(path, data):
    with path.open("x", encoding="utf-8") as f:
        json.dump(data, f, indent=2, allow_nan=False)
        f.write("\n")


def update_record(path, data):
    # Atomic replacement of this run's own output only.
    fd, temp = tempfile.mkstemp(prefix=".d1_probe_", dir=path.parent)
    try:
        with os.fdopen(fd, "w", encoding="utf-8") as f:
            json.dump(data, f, indent=2, allow_nan=False)
            f.write("\n")
        os.replace(temp, path)
    finally:
        if os.path.exists(temp):
            os.unlink(temp)


def run_probe(result, root, pe_root, recs, pm, out, start):
    result["status"] = "D1_CAPACITY_PROBE_IN_PROGRESS"
    seen = {}
    save_initial(out, result)
    try:
        for ev in PROBE_EVENTS:
            coh, rec = recs[ev]
            ctx = load_context(root, pe_root, rec, pm)
            seen[ev] = set()
            for pool, cap in PER_POOL.items():
                cell = {"event": ev, "cohort": coh, "pool": pool, "planned": cap,
                        "attempted": 0, "valid": 0, "distinct_valid": 0, "duplicate_waveform": 0}
                result["cells"].append(cell)
                for k, row in enumerate(rec["pools"][pool][:cap]):
                    left = TOTAL_BUDGET - (time.monotonic() - start)
                    if left <= 1:
                        result["status"] = "D1_CAPACITY_PROBE_TIME_BUDGET_STOP"
                        return
                    tick = time.monotonic()
                    ok, fp, reason = generate_one(root, rec, ctx, pool, row, pm, min(ATTEMPT_TIMEOUT, left))
                    dup = ok and fp in seen[ev]
                    if ok:
                        seen[ev].add(fp)
                    cell["attempted"] += 1
                    cell["valid"] += int(ok)
                    cell["distinct_valid"] += int(ok and not dup)
                    cell["duplicate_waveform"] += int(dup)
                    result["attempted"] += 1
                    result["attempts"].append({"event": ev, "pool": pool, "candidate": k,
                                               **row, "valid": ok, "waveform_sha256": fp,
                                               "duplicate_waveform": dup, "reason": reason,
                                               "seconds": round(time.monotonic() - tick, 3)})
                    result["elapsed_seconds"] = round(time.monotonic() - start, 3)
                    update_record(out, result)
                    print(f"{ev} {pool} {k+1}/{cap} {'OK' if ok else reason}", file=sys.stderr, flush=True)
            del ctx
        result["status"] = "D1_CAPACITY_PROBE_COMPLETE_DESCRIPTIVE_ONLY"
    except Exception as exc:
        result["status"] = "D1_CAPACITY_PROBE_BLOCKED"
        result["blockers"].append(f"{type(exc).__name__}: {exc}")
    finally:
        result["elapsed_seconds"] = round(time.monotonic() - start, 3)
        update_record(out, result)


def self_test():
    require(len(expected_jobs(PROBE_EVENTS)) == 60, "fixed budget")
    require(len(set(expected_jobs(PROBE_EVENTS))) == 60, "duplicate job")
    s = {"name": "IMRPhenomXPHM", "wf_args": {"PhenomXPrecVersion": 300, "other": 1}}
    t = eob_settings(s)
    require(t["name"] == "SEOBNRv5PHM" and t["wf_args"] == {"other": 1} and
            s["wf_args"]["PhenomXPrecVersion"] == 300, "EOB transformation")
    with tempfile.TemporaryDirectory() as td:
        p = Path(td) / "test.json"
        save_initial(p, {"count": 0})
        update_record(p, {"count": 1})
        require(read_json(p) == {"count": 1}, "record update")
    print("SYNTHETIC PROBE-BOOKKEEPING SELF-TEST: PASS")
    return 0


def main():
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test", action="store_true")
    ap.add_argument("--plan", type=Path)
    ap.add_argument("--out", type=Path)
    ap.add_argument("--root", type=Path, default=Path.home() / "gw")
    ap.add_argument("--pe-dir", type=Path, default=Path.home() / "gwdata/pe")
    mode = ap.add_mutually_exclusive_group()
    mode.add_argument("--precheck", action="store_true")
    mode.add_argument("--authorize-generation-only", action="store_true")
    args = ap.parse_args()
    if args.self_test:
        return self_test()
    if not args.plan or not args.out or not (args.precheck or args.authorize_generation_only):
        ap.error("requires --plan, --out and explicit mode")
    require(not args.out.exists(), "preserve existing output; choose new filename")
    root, pe_root = args.root.resolve(strict=True), args.pe_dir.resolve(strict=True)
    require(root.name == "gw" and pe_root.name == "pe" and pe_root.parent.name == "gwdata",
            "expected historical roots")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(p) for p in (root, pe_root)),
            "output must be outside historical source and PE roots")
    pm = load_plan_module()
    plan = read_json(args.plan)
    recs = get_records(plan, pm)
    chain = pm.source_chain(root)
    sys.path.insert(0, str(root))
    start = time.monotonic()
    ver, blockers = dependency_check()
    result = {"stage": "D1-0 waveform capacity", "version": VERSION,
              "script_sha256": sha(Path(__file__)), "plan_sha256": sha(args.plan),
              "source_chain": chain, "versions": ver, "blockers": blockers,
              "probe_events": list(PROBE_EVENTS), "per_event_pool_budget": PER_POOL,
              "planned_attempts": len(expected_jobs(PROBE_EVENTS)) if args.authorize_generation_only else 0,
              "attempted": 0, "attempts": [], "cells": [], "elapsed_seconds": 0,
              "per_attempt_timeout_seconds": ATTEMPT_TIMEOUT, "total_budget_seconds": TOTAL_BUDGET,
              "waveform_generation_requested": args.authorize_generation_only,
              "strain_access": False, "simulations_of_noise": False, "fits": False,
              "scientific_execution_authorized": False, "full_population_capacity_verified": False,
              "historical_CEFG_provenance_verified": False,
              "scope": "engineering only; no waveform-model fallback; no Lambda claims"}
    diffs = version_differences(recs, root, pm, ver)
    result["historical_version_differences"] = diffs
    result["historical_version_difference_events"] = len(diffs)
    # A version difference is reportable for the engineering probe, not proof
    # of historical replay equivalence. Scientific/provenance gate stays closed.
    if blockers or args.precheck:
        result["status"] = ("D1_CAPACITY_DEPENDENCY_BLOCKED" if blockers
                            else "D1_CAPACITY_DEPENDENCIES_PASS_PROBE_NOT_RUN")
        result["elapsed_seconds"] = round(time.monotonic() - start, 3)
        save_initial(args.out, result)
    else:
        run_probe(result, root, pe_root, recs, pm, args.out, start)
    summarize(result)
    return 2 if result["blockers"] or result["status"].endswith("_STOP") else 0


if __name__ == "__main__":
    sys.exit(main())
