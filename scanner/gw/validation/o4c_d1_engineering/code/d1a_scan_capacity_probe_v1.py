#!/usr/bin/env python3
"""Bounded historical-only scan capacity probe; no scientific inference.

Only calibration_XPHM candidate index 0 from the already excluded engineering
prefix is generated. Raw profiles live in RAM only; no minima, coverage,
edge, detection, or arm-comparison results are calculated.
"""
from __future__ import annotations

import argparse
import ast
import gc
import hashlib
import json
import math
import os
from pathlib import Path
import resource
import subprocess
import sys
import tempfile
import time
from types import SimpleNamespace

# Set before importing numerical libraries; run workers serially.
sys.dont_write_bytecode = True
for key in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np

VERSION = "1.0"
BASE = "f413d5c"
TAG = "v3.0-stopped-0-edge"
COMMIT = "a6486bd4fc2047224cf193773a021ee8cb005ba1"
PLAN_SHA = "4f95a4dc23600a70472b59e0cdb4ee749bbf3ee4c475ad7483fc150d877f7ec0"
READY_SHA = "c3d1c70ce367ef730746e4a0c603ec82476b8b971ab6994564f8a863c5e9690e"
PILOT_SHA = "c6f16565e4778dfcda8204ada377ae53377b75eb85ba6e22d3760000b0e03960"
DEPENDENCIES = {
    "d1a_readiness_v1.py": "702ccac4e548019da80cc39a056b48f19a89834edc3bb2c200e01d6066fd36b4",
    "d1_capacity_probe_v1.py": "b8416a560dc787a0f77604997f3fbc2f254f36dc8c548168b47911988757f6bc",
    "d1_pool_plan_v1.py": "28f6153517dec90ba10cb82737cbab77198d8d8df127c498f5e67e7810cf735c",
}
PREFIX = "scanner/gw/validation/o4c_d1_engineering"
POOL, INDEX = "calibration_XPHM", 0
SHIFT_US = 17.0
REPEATS = 3
PLANNED_SCANS = 528
PILOT_SCANS = 91_520
PER_CELL_PILOT = 520
MAX_VISIT_S = 900.0
MAX_TOTAL_S = 7200.0
RAM_FRAC = .80
MIN_FREE_KIB = 512 * 1024
MARGIN = 1.25
SCAN_PROPOSAL_S = 12 * 3600.
LARGEST = "GW230627_015337"


def require(x, msg):
    if not x:
        raise ValueError(msg)


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(4 << 20), b""):
            h.update(b)
    return h.hexdigest()


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def git(repo, *args):
    return subprocess.check_output(["git", "-C", str(repo), *args], stderr=subprocess.PIPE, timeout=30)


def support():
    here = Path(__file__).resolve().parent
    for name, expected in DEPENDENCIES.items():
        require(sha(here / name) == expected, f"support hash mismatch: {name}")
    import d1a_readiness_v1 as rd
    require(Path(rd.__file__).resolve() == here / "d1a_readiness_v1.py", "unexpected support import")
    q, pm = rd.modules()
    return rd, q, pm


def extract(path, names, env):
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    nodes = [x for x in tree.body if isinstance(x, (ast.FunctionDef, ast.ClassDef)) and x.name in names]
    require(len(nodes) == len(names) and {x.name for x in nodes} == set(names), "historical definitions missing")
    exec(compile(ast.Module(body=nodes, type_ignores=[]), str(path), "exec"), env)
    return env


def meminfo():
    vals = {}
    for line in Path("/proc/meminfo").read_text().splitlines():
        bits = line.split()
        if bits[0] in ("MemTotal:", "MemAvailable:", "SwapTotal:", "SwapFree:"):
            vals[bits[0][:-1] + "_KiB"] = int(bits[1])
    require(all(x in vals for x in ("MemTotal_KiB", "MemAvailable_KiB", "SwapTotal_KiB", "SwapFree_KiB")),
            "WSL memory information unavailable")
    return vals


def peak_kib():
    return int(resource.getrusage(resource.RUSAGE_SELF).ru_maxrss)


def rss_kib(pid):
    try:
        for line in Path(f"/proc/{pid}/status").read_text().splitlines():
            if line.startswith("VmRSS:"):
                return int(line.split()[1])
    except FileNotFoundError:
        pass
    return 0


def nearest_rank(values, p):
    s = sorted(float(x) for x in values)
    require(s and all(math.isfinite(x) and x >= 0 for x in s), "invalid time sample")
    return s[max(0, math.ceil(p * len(s)) - 1)]


def timing_stats(values):
    v = [float(x) for x in values]
    return {"count": len(v), "median_s": float(np.median(v)),
            "p95_s": nearest_rank(v, .95), "max_s": max(v), "sum_s": sum(v)}


def schedule(events):
    require(len(events) == len(set(events)) == 44 and LARGEST in events, "44-event schedule mismatch")
    others = [x for x in events if x != LARGEST]
    jobs = [(LARGEST, [0], "early")]
    jobs += [(x, [0, 1, 2], "normal") for x in others[:21]]
    jobs += [(LARGEST, [1], "middle")]
    jobs += [(x, [0, 1, 2], "normal") for x in others[21:]]
    jobs += [(LARGEST, [2], "late")]
    require(sum(len(r) * 4 for _, r, _ in jobs) == PLANNED_SCANS, "scan schedule count mismatch")
    return jobs


def digest(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def scan_pair(sc, dw, hw, fb, ifos, coarse, continuous, repeats):
    before = {i: digest(dw[i]) for i in ifos}
    rows = []
    for rep in repeats:
        order = ("coarse", "continuous") if rep % 2 == 0 else ("continuous", "coarse")
        for method in order:
            tick = time.perf_counter()
            rw, t, a = coarse(dw, hw, fb) if method == "coarse" else continuous(dw, hw, fb, coarse)
            R = np.concatenate([x for i in ifos for x in (rw[i].real, rw[i].imag)])
            profile = sc.chi(R)
            elapsed = time.perf_counter() - tick
            # Only engineering validity + byte hash. Never inspect min, edge,
            # best Lambda, calibrated set, coverage, or the values themselves.
            valid = (profile.shape == (321,) and np.isfinite(profile).all() and np.any(profile != 0)
                     and np.isfinite([t, a.real, a.imag]).all()
                     and np.isfinite(R).all() and np.any(R != 0))
            require(valid, "invalid or zero engineering output")
            rows.append({"repeat": rep, "method": method, "seconds": elapsed,
                         "profile_sha256": digest(np.asarray(profile, dtype="<f8")),
                         "finite_nonzero": True, "worker_peak_RSS_KiB": peak_kib()})
            del rw, R, profile
    require(before == {i: digest(dw[i]) for i in ifos}, "common observation mutated")
    return rows


def worker(job_path, out):
    j = read(job_path)
    root, pe = Path(j["root"]), Path(j["pe"])
    rd, q, pm = support()
    pm.source_chain(root)
    sys.path.insert(0, str(root))
    import residual_check as rc
    import module1_run as run  # frozen module installs strain/segment guards
    import module1_event as me
    require(run.code_hash()[0] == pm.V1 and rc.read_strain is run._forbidden
            and rc.segment is run._forbidden, "historical strain guard mismatch")
    rec = j["record"]
    require(root==Path.home().joinpath("gw").resolve() and pe==Path.home().joinpath("gwdata/pe").resolve(),
            "worker historical roots mismatch")
    require(sha(j["plan"])==PLAN_SHA and q.get_records(read(j["plan"]),pm)[rec["event"]][1]==rec,
            "worker candidate plan does not match frozen bytes")
    require(pm.EVENT.fullmatch(rec["event"]) is not None, "not a historical event")
    t0 = time.perf_counter()
    ctx = q.load_context(root, pe, rec, pm)
    candidate = rec["pools"][POOL][INDEX]
    row = int(candidate["row"])
    require(INDEX == 0 and POOL == "calibration_XPHM" and "XPHM" in rec["label"],
            "engineering-only candidate policy violated")
    require(pm.exact_fingerprints(ctx["tab"][row:row+1])[0] == candidate["parameter_sha256"],
            "candidate fingerprint mismatch")
    sample = {k: float(ctx["tab"][row, n]) for n, k in enumerate(pm.FIELDS)}
    f, hp, hc = rc.polarizations(rec["label"], sample, ctx["st"])
    fp = q.project_fingerprint(f, hp, hc, ctx, sample, rc)
    v = np.array([rc.project(f, hp, hc, i, sample, ctx["seg_on"])[ctx["band"]] *
                  ctx["calf"][i] * ctx["sw"][i] for i in ctx["ifos"]], dtype="<c8")
    v.real[v.real == 0] = 0.0
    v.imag[v.imag == 0] = 0.0
    require(digest(v) == fp, "engineering projection changed")
    ifos, fb = list(ctx["ifos"]), ctx["fb"].copy()
    require(np.allclose(np.diff(fb), fb[1]-fb[0], rtol=1e-8, atol=1e-10)
            and len(fb) <= round(1/((fb[1]-fb[0])*rd.TIME_STEP)) <= rd.MAX_FFT,
            "frequency/FFT bound failed")
    dw = {i: v[k].astype(np.complex128) * np.exp(-2j*np.pi*fb*SHIFT_US*1e-6)
          for k, i in enumerate(ifos)}
    obs = digest(np.asarray([dw[i] for i in ifos], dtype="<c16"))
    del ctx, sample, f, hp, hc, v
    gc.collect()
    # Actual historical read-only loader: same cached Q, J, templates,
    # QR, calibration covariance and whitening as v3 Pair.
    args = SimpleNamespace(cache=str(root/"cache_module1"), pe_dir=str(pe),
                           f5=str(pm.safe_path(root, "f5/f5_results.csv")), n=800)
    e = run.load(args, rec["event"], rec["label"], {"file": rec["pe_file"]}, pm.V1)
    require(e["meta"]["ifos"] == ifos and np.array_equal(e["fb"], fb), "loader grid mismatch")
    hw = {i: e["href"][i]*e["net"].sw[i] for i in ifos}
    require(all(np.isfinite(hw[i]).all() for i in ifos), "reference nonfinite")
    grid = np.round(np.arange(-8.,8.+1e-9,.05),6)*float(j["smin"])
    require(len(grid) == 321 and np.isfinite(grid).all(), "historical grid mismatch")
    sc_cls = extract(root/"module3_run.py", {"Scan"}, {"np":np, "me":me})["Scan"]
    coarse = rd.original_refine(root)
    init_s = time.perf_counter() - t0
    results, setups = [], []
    for wsp in ("A", "B"):
        t0 = time.perf_counter()
        sc = sc_cls(e, wsp, grid)
        setup_s = time.perf_counter() - t0
        require(sc.B.shape == (321, 2*len(ifos)*len(fb)) and sc.B.dtype == np.float32,
                "unexpected scan matrix dimensions/type")
        setups.append({"subspace": wsp, "seconds": setup_s, "matrix_bytes": int(sc.B.nbytes),
                       "peak_RSS_KiB": peak_kib()})
        for x in scan_pair(sc,dw,hw,fb,ifos,coarse,rd.continuous_refine,j["repeats"]):
            x["subspace"] = wsp
            results.append(x)
        del sc
        gc.collect()
    result = {"event":rec["event"], "phase":j["phase"], "pool":POOL, "candidate_index":INDEX,
              "candidate_row":row, "parameter_sha256":candidate["parameter_sha256"],
              "projected_waveform_sha256":fp, "observation_sha256":obs,
              "init_seconds":init_s,"setup":setups,"scans":results,
              "worker_peak_RSS_KiB":peak_kib(),"memory_end":meminfo()}
    with out.open("x", encoding="utf-8") as f:
        json.dump(result,f,allow_nan=False)
    return 0


def evaluate(visits, ram_limit):
    by_cell, setup, seen, identities, times, thermal = {}, {}, set(), {}, [], {}
    for v in visits:
        ev = v["event"]
        ids = (v["parameter_sha256"],v["projected_waveform_sha256"],v["observation_sha256"])
        require(ev not in identities or identities[ev] == ids, "sentinel input not reproduced")
        identities[ev] = ids
        setup[ev] = max(setup.get(ev,0.),v["init_seconds"] + sum(x["seconds"] for x in v["setup"]))
        require(v["worker_peak_RSS_KiB"] <= ram_limit, "measured worker peak RAM limit exceeded")
        if ev == LARGEST:
            require(v["phase"] not in thermal, "duplicate thermal phase")
            thermal[v["phase"]] = timing_stats([x["seconds"] for x in v["scans"]])
        for r in v["scans"]:
            key = (ev,r["subspace"],r["method"])
            uid = (*key,r["repeat"])
            require(uid not in seen and r["finite_nonzero"], "duplicate or invalid scan")
            seen.add(uid)
            by_cell.setdefault(key,[]).append(r)
            times.append(r["seconds"])
    require(len(identities)==44 and len(seen)==PLANNED_SCANS and len(by_cell)==44*4
            and set(thermal)=={"early","middle","late"}, "incomplete probe")
    cell_max_sum = 0.
    for key, r in by_cell.items():
        require({x["repeat"] for x in r} == {0,1,2} and len(r)==3, "missing repeat")
        require(len({x["profile_sha256"] for x in r})==1, "bitwise repeat mismatch: "+"/".join(key))
        cell_max_sum += max(x["seconds"] for x in r)
    pooled = timing_stats(times)
    global_s = PILOT_SCANS * pooled["p95_s"]
    per_cell_s = PER_CELL_PILOT * cell_max_sum
    overhead = 2*sum(setup.values())  # conservative two complete setups per event
    estimate = MARGIN*(max(global_s,per_cell_s)+overhead)
    return {"scans":len(seen),"cells":len(by_cell),"bitwise_repeat_cells_passed":len(by_cell),
            "all_scan_timing":pooled,
            "by_method":{m:timing_stats([r["seconds"] for v in visits for r in v["scans"] if r["method"]==m])
                           for m in ("coarse","continuous")},
            "per_event_subspace_method":[{"event":ev,"subspace":wsp,"method":m,
                    **timing_stats([x["seconds"] for x in r])} for (ev,wsp,m),r in by_cell.items()],
            "thermal_sentinel":thermal,
            "thermal_late_to_early_p95_ratio":thermal["late"]["p95_s"]/thermal["early"]["p95_s"],
            "max_worker_RSS_KiB":max(v["worker_peak_RSS_KiB"] for v in visits),
            "pooled_p95_extrapolation_hours":global_s/3600,
            "per_cell_max_extrapolation_hours":per_cell_s/3600,
            "double_setup_hours":overhead/3600,
            "planning_estimate_hours":estimate/3600,
            "planning_margin":MARGIN,"proposed_scan_cap_hours":12,
            "proposed_scan_capacity_criterion_met":bool(estimate<=SCAN_PROPOSAL_S),
            "interpretation":"Conditional short engineering estimate; not a runtime guarantee."}


def launch(job, q, ram_limit, timeout):
    with tempfile.TemporaryDirectory(prefix="d1a_scan_probe_") as tmp:
        tmp=Path(tmp)
        spec, out, err=tmp/"job.json",tmp/"out.json",tmp/"stderr.txt"
        q.save_initial(spec,job)
        begin=time.monotonic()
        observed=0
        with err.open("wb") as stream:
            p=subprocess.Popen([sys.executable,str(Path(__file__).resolve()),"--_worker",str(spec),str(out)],
                               cwd=tmp, stdout=stream, stderr=stream, env=dict(os.environ))
            try:
                while p.poll() is None:
                    observed=max(observed,rss_kib(p.pid))
                    require(observed<=ram_limit,"sampled worker RAM cap exceeded")
                    require(meminfo()["MemAvailable_KiB"]>=MIN_FREE_KIB,"WSL available memory guard")
                    require(time.monotonic()-begin<timeout,"visit/total timeout")
                    time.sleep(.2)
            finally:
                if p.poll() is None:
                    p.kill()
                    p.wait(timeout=10)
        require(p.returncode==0 and out.is_file(),
                f"worker failed (exit {p.returncode}); no retry")
        result=read(out)
        result["observed_worker_RSS_KiB"]=observed
        result["visit_wall_seconds"]=time.monotonic()-begin
        require(result["worker_peak_RSS_KiB"]<=ram_limit,"worker measured peak above limit")
        return result


def self_test(root):
    rd,q,pm=support()
    pm.source_chain(root)
    # Tiny synthetic frequency-grid toy: actual historical classes extracted;
    # no PE, cache, LAL, detector strain, random trials or science.
    env=extract(root/"module1_event.py",{"Network","exact_signal","ProfileScan"},{"np":np})
    sc_cls=extract(root/"module3_run.py",{"Scan"},{"np":np,"me":SimpleNamespace(**env)})["Scan"]
    fb=np.arange(20.,32.)
    net=env["Network"](fb,np.ones(len(fb),bool),["H1"],{"H1":np.ones(len(fb))*4})
    href={"H1":np.exp(1j*fb/10.)}
    est=SimpleNamespace(Q=np.ones((2*len(fb),1))/np.sqrt(2*len(fb)),_cinv=lambda a:a)
    e={"A":est,"K":1.,"href":href,"net":net,"fb":fb}
    sc=sc_cls(e,"A",np.linspace(-1.e-6,1.e-6,321))
    hw={"H1":href["H1"]*net.sw["H1"]}
    dw={"H1":hw["H1"]*(1+.1*np.sin(fb))*np.exp(-2j*np.pi*fb*SHIFT_US*1e-6)}
    r=scan_pair(sc,dw,hw,fb,["H1"],rd.original_refine(root),rd.continuous_refine,[0,1,2])
    require(len(r)==6 and all(len({x["profile_sha256"] for x in r if x["method"]==m})==1
                              for m in ("coarse","continuous")), "toy repeat failed")
    events=[LARGEST]+[f"toy{i}" for i in range(43)]
    jobs=schedule(events)
    visits=[]
    for ev,reps,phase in jobs:
        visits.append({"event":ev,"phase":phase,"parameter_sha256":"a","projected_waveform_sha256":"b",
                       "observation_sha256":"c","init_seconds":.01,
                       "setup":[{"seconds":.01},{"seconds":.01}],"worker_peak_RSS_KiB":1,
                       "scans":[{"subspace":w,"method":m,"repeat":r,"seconds":.1,"finite_nonzero":True,
                                 "profile_sha256":w+m} for w in "AB" for m in ("coarse","continuous") for r in reps]})
    require(evaluate(visits,100)["proposed_scan_capacity_criterion_met"],"toy gate should pass")
    for v in visits:
        for x in v["scans"]:
            x["seconds"]=2.
    require(not evaluate(visits,100)["proposed_scan_capacity_criterion_met"],"toy over-budget gate should fail")
    visits[0]["scans"][0]["profile_sha256"]="different"
    try:
        evaluate(visits,100)
    except ValueError:
        pass
    else:
        raise AssertionError("bit mismatch accepted")
    print("SYNTHETIC SCAN, REPEAT, SCHEDULE AND GATE SELF-TEST: PASS")
    return 0


def main():
    if len(sys.argv)>1 and sys.argv[1]=="--_worker":
        require(len(sys.argv)==4,"worker argument mismatch")
        return worker(Path(sys.argv[2]),Path(sys.argv[3]))
    ap=argparse.ArgumentParser(description=__doc__)
    modes=ap.add_mutually_exclusive_group(required=True)
    modes.add_argument("--self-test",action="store_true")
    modes.add_argument("--precheck",action="store_true")
    modes.add_argument("--authorize-scan-capacity-only",action="store_true")
    ap.add_argument("--source-test-root",type=Path)
    ap.add_argument("--root",type=Path,default=Path.home()/"gw")
    ap.add_argument("--pe-dir",type=Path,default=Path.home()/"gwdata/pe")
    ap.add_argument("--repo",type=Path)
    ap.add_argument("--plan",type=Path)
    ap.add_argument("--readiness",type=Path)
    ap.add_argument("--out",type=Path)
    args=ap.parse_args()
    if args.self_test:
        return self_test((args.source_test_root or args.root).resolve(strict=True))
    require(args.repo and args.plan and args.readiness,"repo, plan, readiness required")
    root,pe,repo=(p.resolve(strict=True) for p in (args.root,args.pe_dir,args.repo))
    require(root==Path.home().joinpath("gw").resolve() and pe==Path.home().joinpath("gwdata/pe").resolve(),
            "unexpected historical roots")
    require(sha(args.plan)==PLAN_SHA and sha(args.readiness)==READY_SHA,"frozen input hashes differ")
    rd,q,pm=support()
    recs=q.get_records(read(args.plan),pm)
    ready=read(args.readiness)
    require(ready["status"]=="D1A_TIMING_AND_PREFIX_REPLAY_COMPLETE_REVIEW_REQUIRED" and not ready["blockers"]
            and ready["summary"]["events_completed"]==44 and not ready["scientific_execution_authorized"],
            "readiness lineage mismatch")
    verify=rd.verify_repo(repo,root,recs,pm)
    require(git(repo,"branch","--show-current").decode().strip()=="o4c-d1-engineering"
            and not git(repo,"status","--porcelain").strip(),"engineering repository not clean/on branch")
    git(repo,"merge-base","--is-ancestor",BASE,"HEAD")
    paths=[f"{PREFIX}/code/{Path(__file__).name}",f"{PREFIX}/D1A_SCAN_CAPACITY_PROBE_v1.md",
           f"{PREFIX}/D1A_SCAN_CAPACITY_PROBE_v1.sha256"]
    paths += [f"{PREFIX}/code/{x}" for x in DEPENDENCIES]
    for name in paths:
        require((repo/name).read_bytes()==git(repo,"show","HEAD:"+name),f"unfrozen bytes: {name}")
    require(Path(__file__).resolve()==(repo/paths[0]).resolve(),"run committed probe script only")
    manifest = (repo/paths[2]).read_text(encoding="utf-8-sig").splitlines()
    expected_manifest = [f"{sha(repo/paths[0])}  code/{Path(__file__).name}",
                         f"{sha(repo/paths[1])}  D1A_SCAN_CAPACITY_PROBE_v1.md"]
    require(manifest==expected_manifest,"probe manifest mismatch")
    require(sha(repo/PREFIX/"D1A_ENGINEERING_REVIEW_AND_PILOT_DRAFT_v0.3.md")==PILOT_SHA,
            "pilot draft hash differs")
    versions,errors=q.dependency_check()
    require(not errors and versions==ready["versions"] and not q.version_differences(recs,root,pm,versions),
            "environment differs from historical record")
    sigmas={c:[] for c in ("search","confirm")}
    sizes={}
    for ev,(coh,rec) in recs.items():
        stem,meta=q.verified_metadata(root,rec,pm)
        sigmas[coh].append(float(meta["sigma_lin"]))
        base=pm.safe_path(root,"cache_module1/"+stem+".npz")
        with np.load(base,allow_pickle=False) as z:
            sizes[ev]=321*2*len(meta["ifos"])*len(z["fb"])*4
    require(max(sizes,key=sizes.get)==LARGEST,"largest matrix identity differs")
    smin={c:min(v) for c,v in sigmas.items()}
    require(all(math.isfinite(x) and x>0 for x in smin.values()),"invalid cohort scale")
    jobs=schedule(list(recs))
    memory=meminfo()
    limit=int(RAM_FRAC*min(memory["MemAvailable_KiB"],memory["MemTotal_KiB"]))
    require(limit>MIN_FREE_KIB,"insufficient available WSL memory")
    stat={"stage":"D1A_SCAN_CAPACITY_PROBE_v1","status":"SCAN_PROBE_PREFLIGHT_PASS_NOT_RUN",
          "script_sha256":sha(Path(__file__)),"protocol_sha256":sha(repo/paths[1]),
          "freeze_commit":git(repo,"rev-parse","HEAD").decode().strip(),"historical":verify,
          "input_sha256":{"plan":PLAN_SHA,"readiness":READY_SHA,"pilot":PILOT_SHA},"versions":versions,
          "memory_start":memory,"worker_RSS_limit_KiB":limit,"largest_matrix_event":LARGEST,
          "largest_matrix_bytes":sizes[LARGEST],"planned_visits":len(jobs),"planned_scans":PLANNED_SCANS,
          "planned_thermal_visits":["early","middle","late"],"candidate_pool":POOL,"candidate_index":INDEX,
          "planned_engineering_XPHM_generations":len(jobs),"unique_engineering_waveforms":44,
          "EOB_generation":False,
          "max_visit_seconds":MAX_VISIT_S,"max_total_seconds":MAX_TOTAL_S,
          "scientific_execution_authorized":False,"pilot_capacity_status":"D1A_CAPACITY_BLOCKED_24H",
          "pilot_48h_budget_approved":False,"strain_access":False,"o4c_access":False,
          "pilot_candidate_generation":False,"noise_simulations":False,"visits":[],"blockers":[]}
    if args.precheck:
        print(json.dumps(stat,indent=2,allow_nan=False))
        return 0
    require(args.out and not args.out.exists(),"output required and must not exist")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(x) for x in (root,pe,repo)),
            "output must be outside source, PE and repo")
    stat["status"]="SCAN_PROBE_IN_PROGRESS"
    q.save_initial(args.out,stat)
    begin=time.monotonic()
    try:
        for k,(ev,reps,phase) in enumerate(jobs,1):
            remaining=MAX_TOTAL_S-(time.monotonic()-begin)
            require(remaining>1,"total probe budget exhausted")
            coh,rec=recs[ev]
            stat["active_visit"]={"event":ev,"phase":phase,"ordinal":k,"planned_scans":len(reps)*4}
            q.update_record(args.out,stat)
            job={"root":str(root),"pe":str(pe),"record":rec,"repeats":reps,"phase":phase,
                 "smin":smin[coh],"plan":str(args.plan.resolve(strict=True))}
            print(f"[{k}/{len(jobs)}] {ev} {phase}",file=sys.stderr,flush=True)
            v=launch(job,q,limit,min(MAX_VISIT_S,remaining))
            require(v["event"]==ev and v["phase"]==phase and len(v["scans"])==len(reps)*4
                    and v["pool"]==POOL and v["candidate_index"]==INDEX,"worker identity/count mismatch")
            require(all(x["matrix_bytes"]==sizes[ev] for x in v["setup"]),"matrix geometry changed")
            stat["visits"].append(v)
            stat["active_visit"]=None
            q.update_record(args.out,stat)
            print(f"  {len(v['scans'])} scans; peak RSS {v['worker_peak_RSS_KiB']/1048576:.3f} GiB",file=sys.stderr,flush=True)
        stat["summary"]=evaluate(stat["visits"],limit)
        stat["status"]=("SCAN_PROBE_COMPLETE_CAPACITY_CRITERION_MET_REVIEW_REQUIRED"
                        if stat["summary"]["proposed_scan_capacity_criterion_met"] else "SCAN_PROBE_CAPACITY_BLOCKED_12H")
    except KeyboardInterrupt:
        stat["status"]="SCAN_PROBE_BLOCKED_INTERRUPTED"
        stat["blockers"].append("user interruption; no retry")
    except Exception as e:
        stat["status"]="SCAN_PROBE_BLOCKED"
        stat["blockers"].append(f"{type(e).__name__}: {e}")
    finally:
        stat["completed_scans"]=sum(len(v["scans"]) for v in stat["visits"])
        stat["elapsed_seconds"]=time.monotonic()-begin
        stat["memory_end"]=meminfo()
        q.update_record(args.out,stat)
    print(json.dumps({k:stat[k] for k in ("status","blockers","completed_scans","elapsed_seconds","pilot_capacity_status")},indent=2))
    if "summary" in stat:
        print(json.dumps({k:v for k,v in stat["summary"].items() if k!="per_event_subspace_method"},indent=2))
    return 0 if stat["status"].startswith("SCAN_PROBE_COMPLETE") else 2


if __name__=="__main__":
    sys.exit(main())
