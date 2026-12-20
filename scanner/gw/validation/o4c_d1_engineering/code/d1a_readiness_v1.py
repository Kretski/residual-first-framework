#!/usr/bin/env python3
"""D1-A preparation: historical-only timing unit checks and pool provenance.
No strain, stochastic simulations, Lambda fit, new EOB or repository mutations.
The original v3 stop and EOB raw convergence FAIL remain unchanged.

Readiness result is evidence for protocol review, not scientific qualification.
The bounded C/E/F/G replay reconstructs the consumed prefix under the verified
source/current recorded environment; it cannot prove all past exploratory use
or statistical IID of rows drawn from the same historical posterior.
"""
from __future__ import annotations

import argparse
import ast
import hashlib
import json
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import time

sys.dont_write_bytecode = True
import numpy as np
from scipy.optimize import minimize_scalar

Q_SHA = "b8416a560dc787a0f77604997f3fbc2f254f36dc8c548168b47911988757f6bc"
PHASE_SHA = "3a167a3215b7a24a42c5d8885b8c6d629430582f72abf579c89e46eb12871433"
TAG = "v3.0-stopped-0-edge"
COMMIT = "a6486bd4fc2047224cf193773a021ee8cb005ba1"
SHIFTS_US = (0., -10., 10., -25., 25., -50., 50.)
TIME_STEP = 5e-5
TIME_MAX = 0.1
REL_LIMIT = 1e-3
ABS_LIMIT = .1
DELAY_ERROR_US_LIMIT = .1
MAX_PREFIX_CALLS = 64
N_CEFG = 32
EVENT_TIMEOUT = 240.
TOTAL_BUDGET = 3600.
MAX_FFT = 16_777_216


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
    path = Path(__file__).with_name("d1_capacity_probe_v1.py").resolve()
    require(path.is_file() and sha(path) == Q_SHA, "frozen capacity module hash mismatch")
    import d1_capacity_probe_v1 as q
    require(Path(q.__file__).resolve() == path, "unexpected capacity module")
    return q, q.load_plan_module()


def original_refine(root):
    # Extract the exact frozen function, without importing a driver with
    # on-source entrypoints or monkeypatching the original module.
    path = root / "module3_run.py"
    tree = ast.parse(path.read_text(encoding="utf-8"), filename=str(path))
    funcs = [x for x in tree.body if isinstance(x, ast.FunctionDef) and x.name == "fast_refine"]
    require(len(funcs) == 1, "historical fast_refine definition not found")
    env = {"np":np}
    exec(compile(ast.Module(body=funcs, type_ignores=[]), str(path), "exec"), env)
    return env["fast_refine"]


def normw(w):
    return float(np.sqrt(sum(np.vdot(x,x).real for x in w.values())))


def continuous_refine(dw, hw, fb, coarse):
    """Fixed candidate for D1-A review (not historical source).
    Same objective, original global grid choice, then a single bounded local
    optimization within one coarse grid step on either side. Common complex
    amplitude, no per-detector shifts, no change to the original search range.
    """
    rw0, t0, a0 = coarse(dw,hw,fb)
    require(np.isfinite(t0) and abs(t0) <= TIME_MAX+1e-12, "invalid coarse time")
    hh = sum(float(np.vdot(hw[i],hw[i]).real) for i in hw)
    nn = sum(float(np.vdot(dw[i],dw[i]).real) for i in hw)
    require(hh > 0 and nn > 0 and np.isfinite([hh,nn]).all(), "zero/nonfinite norm")
    cross = sum(np.conj(hw[i])*dw[i] for i in hw)
    f = np.asarray(fb,dtype=float)
    pivot = float((f[0]+f[-1])/2)
    omega = 2*np.pi*(f-pivot)
    lo = max(-1., (-TIME_MAX-t0)/TIME_STEP)
    hi = min(1., (TIME_MAX-t0)/TIME_STEP)
    require(hi>lo,"invalid refinement interval")
    def score(s):
        t = t0+s*TIME_STEP
        return float(abs(np.sum(cross*np.exp(1j*omega*t)))/np.sqrt(hh*nn))
    opt = minimize_scalar(lambda s:-score(s), bounds=(lo,hi), method="bounded",
                          options={"xatol":1e-9,"maxiter":100})
    require(opt.success and np.isfinite(opt.x),"continuous local optimization failed")
    # Include endpoints and original solution; deterministic first tie.
    s = max((0.,lo,hi,float(opt.x)), key=score)
    t = float(t0+s*TIME_STEP)
    ph = np.exp(-2j*np.pi*f*t)
    a = sum(np.vdot(hw[i]*ph,dw[i]) for i in hw)/hh
    rw = {i:dw[i]-a*hw[i]*ph for i in hw}
    # Avoid numerical degradation even if the historical FFT grid or direct
    # correlation rounds differently; coarse endpoint remains admissible.
    if normw(rw) > normw(rw0):
        return rw0,t0,a0
    return rw,t,a


def timing_tests(hw, fb, original):
    require(fb.ndim==1 and len(fb)>1 and np.isfinite(fb).all() and (np.diff(fb)>0).all(),
            "invalid band")
    df = float(fb[1]-fb[0])
    require(np.allclose(np.diff(fb),df,rtol=1e-8,atol=1e-10),"nonuniform band")
    nf = int(round(1/(df*TIME_STEP)))
    require(0<len(fb)<=nf<=MAX_FFT,"FFT memory/range bound exceeded")
    refnorm = normw(hw)
    require(refnorm>0 and np.isfinite(refnorm),"reference norm invalid")
    rows=[]
    for us in SHIFTS_US:
        t = us*1e-6
        dw={i:x*np.exp(-2j*np.pi*fb*t) for i,x in hw.items()}
        def measure(r, fitted, a):
            d=normw(r)
            require(np.isfinite([d,fitted,a.real,a.imag]).all(),"nonfinite timing fit")
            te=abs(fitted-t)*1e6
            return {"fitted_delay_us":float(fitted*1e6),"delay_error_us":float(te),
                    "abs_whitened_residual":d,"rel_whitened_residual":d/refnorm,
                    "abs_complex_amplitude":float(abs(a)),
                    "residual_limits_met":bool(d<=ABS_LIMIT and d/refnorm<=REL_LIMIT),
                    "delay_limit_met":bool(te<=DELAY_ERROR_US_LIMIT)}
        legacy=measure(*original(dw,hw,fb))
        proposed=measure(*continuous_refine(dw,hw,fb,original))
        rows.append({"injected_delay_us":us,"historical":legacy,"proposed":proposed})
    return {"reference_norm":refnorm,"fft_points":nf,"rows":rows,
            "historical_residual_passes":sum(x["historical"]["residual_limits_met"] for x in rows),
            "proposed_residual_passes":sum(x["proposed"]["residual_limits_met"] for x in rows),
            "proposed_delay_passes":sum(x["proposed"]["delay_limit_met"] for x in rows),
            "proposed_engineering_limits_met":all(x["proposed"]["residual_limits_met"] and
                                                   x["proposed"]["delay_limit_met"] for x in rows)}


def verify_repo(repo, root, recs, pm):
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],stderr=subprocess.PIPE,timeout=30)
    actual=git("rev-parse",TAG+"^{commit}").decode().strip()
    require(actual==COMMIT,"historical tag/commit mismatch")
    hashes={}
    for name in (*pm.SOURCE,"module2_run.py","module3_run.py","supplement_onsource.py","supplement_validation.py"):
        remote=git("show",f"{COMMIT}:scanner/gw/{name}").replace(b"\r\n",b"\n")
        local=pm.safe_path(root,name).read_bytes().replace(b"\r\n",b"\n")
        require(local==remote,f"local historical source differs from tag: {name}")
        hashes[name]=hashlib.sha256(local).hexdigest()
    cohorts={}
    for coh,n in pm.COUNTS.items():
        name=f"primary_{coh}_xphm.txt"
        def ids(raw):
            return [x.strip() for x in raw.decode("utf-8-sig").strip().split(",")]
        g=git("show",f"{COMMIT}:scanner/gw/{name}")
        local=pm.safe_path(root,name).read_bytes()
        ordered=ids(g)
        expected=[ev for ev,(c,r) in recs.items() if c==coh]
        require(ordered==ids(local)==expected and len(ordered)==n and len(set(ordered))==n,
                f"ordered cohort differs: {coh}")
        cohorts[coh]={"events":ordered,"git_bytes_sha256":hashlib.sha256(g).hexdigest(),
                       "local_bytes_sha256":hashlib.sha256(local).hexdigest(),
                       "ordered_membership_equal":True}
    return {"tag":TAG,"commit":COMMIT,"source_normalized_sha256":hashes,"cohorts":cohorts}


def prefix_replay(ctx, rec, meta, pm, rc):
    # Same operation and exception predicate as frozen module3_run's
    # pair.network_h, including counting a nonfinite return as a success.
    # A nonfinite return is separately flagged and blocks this audit.
    tab=ctx["tab"]
    idx=np.random.default_rng(pm.SEED).permutation(len(tab))
    def sample(j):
        return {k:float(tab[j,c]) for c,k in enumerate(pm.FIELDS)}
    f,_,_=rc.polarizations(rec["label"],sample(rec["reference_row"]),ctx["st"])
    require(f.shape==ctx["f"].shape and np.array_equal(f,ctx["f"]),"reference grid differs")
    start=2*meta["n"]+meta["fails"]
    end=rec["historical_CEFG_reserve_end_exclusive"]
    require(start==rec["basis_prefix_end_upper"] and end==start+pm.RESERVE and
            end<=rec["excluded_prefix_end_exclusive"],"invalid historic prefix bounds")
    attempts=[]; successes=[]
    for pos in range(start,min(start+MAX_PREFIX_CALLS,end,len(idx))):
        j=int(idx[pos]); s=sample(j)
        row={"permutation_position":pos,"row":j,"returned":False}
        try:
            _,hp,hc=rc.polarizations(rec["label"],s,ctx["st"])
            # No finite/grid validation in historical network_h beyond calls.
            net={i:rc.project(f,hp,hc,i,s,ctx["seg_on"])[ctx["band"]]*ctx["calf"][i]
                 for i in ctx["ifos"]}
            row["returned"]=True
            row["finite"]=bool(all(np.isfinite(x).all() for x in net.values()))
        except Exception as e:
            row["reason_type"]=type(e).__name__
        attempts.append(row)
        if row["returned"]:
            row["ordinal"]=len(successes)
            row["set"]="CEFG"[len(successes)//8]
            row["parameter_sha256"]=pm.exact_fingerprints(tab[j:j+1])[0]
            successes.append(row)
        if len(successes)==N_CEFG:
            break
    last=attempts[-1]["permutation_position"]+1 if attempts else start
    proposed={p["parameter_sha256"] for pool in rec["pools"].values() for p in pool}
    proposed_rows={p["row"] for pool in rec["pools"].values() for p in pool}
    overlap=proposed & {p["parameter_sha256"] for p in successes}
    overlap_rows=proposed_rows & {p["row"] for p in attempts}
    valid=(len(successes)==N_CEFG and last<=end and
           not overlap and not overlap_rows and all(x["finite"] and x["parameter_sha256"] for x in successes))
    return {"start_position":start,"end_exclusive_reconstructed":last,"reserve_end_exclusive":end,
            "reference_generation_count":1,"prefix_generation_attempts":len(attempts),
            "returned_count":len(successes),"attempts":attempts,
            "candidate_overlap_exact_parameters":len(overlap),
            "candidate_overlap_rows":len(overlap_rows),
            "bounded_reconstruction_pass":bool(valid),
            "scope":"conditional replay, not archived historical membership or statistical IID proof"}


def worker(argv):
    require(len(argv)==3,"invalid worker args")
    root, pe_root, out=map(Path,argv)
    job=json.load(sys.stdin)
    rec=job["record"]
    q,pm=modules()
    pm.source_chain(root)
    sys.path.insert(0,str(root))
    import residual_check as rc
    import module1_event as me
    require(me.SEED==pm.SEED and tuple(me.NEED)==pm.FIELDS,"historical posterior ordering mismatch")
    stem,meta=q.verified_metadata(root,rec,pm)
    dpath=pm.safe_path(root,"cache_module2/"+stem+"_D.json")
    require(sha(dpath)==rec["v2_D_meta_sha256"],"historical D metadata changed")
    d=q.read_json(dpath)
    require(d["event"]==rec["event"] and d["label"]==rec["label"] and d["build_fails"]==meta["fails"]
            and d["n_D"]==400 and d["membership_by_position"]==(meta["fails"]==0)
            and d["code_sha256_v1"]==pm.V1 and d["code_sha256_v2"]==pm.V2
            and d["rule"]=="cross-sets-refined-isolated-v2","invalid D membership metadata")
    require(type(d["fails"]) is int and d["fails"]>=0,"invalid D failure count")
    d_end=2*meta["n"] if not meta["fails"] else meta["n"]+d["n_D"]+d["fails"]+24
    require(d_end==rec["v2_D_prefix_end_upper"] and d_end<=rec["excluded_prefix_end_exclusive"],
            "D prefix not excluded")
    ctx=q.load_context(root,pe_root,rec,pm)
    base=pm.safe_path(root,"cache_module1/"+stem+".npz")
    with np.load(base,allow_pickle=False) as z:
        hw={i:z[f"href_{i}"].astype(np.complex128)*ctx["sw"][i] for i in ctx["ifos"]}
    require(all(x.shape==ctx["fb"].shape and np.isfinite(x).all() for x in hw.values()),"invalid cached reference")
    # Record timing and provenance in the same pass through the historical metadata.
    t=timing_tests(hw,ctx["fb"],original_refine(root))
    p=prefix_replay(ctx,rec,meta,pm,rc)
    ans={"event":rec["event"],"timing":t,"historical_prefix":p,
         "candidate_ledger_reconstructed":True,"D_prefix_verified":True,
         "exact_candidate_ids_disjoint":True,
         "statistical_independence_or_global_nonuse_established":False}
    with out.open("x",encoding="utf-8") as f:
        json.dump(ans,f,allow_nan=False)
    return 0


def self_test(root):
    q,pm=modules()
    pm.source_chain(root)
    orig=original_refine(root)
    f=np.arange(20.,513.,1.)
    h={"H1":30*np.exp(-f/400)/np.sqrt(len(f)),
       "L1":15j*np.exp(-f/300)/np.sqrt(len(f))}
    copy={k:v.copy() for k,v in h.items()}
    z=timing_tests(h,f,orig)
    assert z["proposed_engineering_limits_met"]
    assert z["historical_residual_passes"]<len(SHIFTS_US)
    assert all(np.array_equal(copy[k],h[k]) for k in h)
    # Verify the bounded exclusion bookkeeping with a toy posterior and
    # a deterministic exception, without invoking waveform libraries.
    class Toy:
        def polarizations(self,label,sample,st):
            if sample["chirp_mass"]==fail_val:
                raise RuntimeError("synthetic failure")
            return f,np.ones_like(f,dtype=complex),np.ones_like(f,dtype=complex)
        def project(self,f,hp,hc,i,s,seg):
            return hp+hc
    n=1600
    tab=np.arange(n*len(pm.FIELDS),dtype=float).reshape(n,len(pm.FIELDS))
    idx=np.random.default_rng(pm.SEED).permutation(n)
    fail_val=tab[idx[10],0]
    rec={"event":"toy","label":"XPHM","reference_row":int(idx[0]),"basis_prefix_end_upper":10,
         "historical_CEFG_reserve_end_exclusive":1034,"excluded_prefix_end_exclusive":1034,
         "pools":{"calibration":[{"row":int(idx[1200]),
                                  "parameter_sha256":pm.exact_fingerprints(tab[idx[1200]:idx[1200]+1])[0]}]}}
    ctx={"tab":tab,"st":{},"f":f,"band":np.ones(len(f),bool),"ifos":["H1"],
         "seg_on":0.,"calf":{"H1":np.ones(len(f),complex)}}
    p=prefix_replay(ctx,rec,{"n":5,"fails":0},pm,Toy())
    assert p["bounded_reconstruction_pass"] and p["returned_count"]==32
    assert p["prefix_generation_attempts"]==33 and p["end_exclusive_reconstructed"]==43
    rec["pools"]["calibration"]=[{"row":int(idx[11]),"parameter_sha256":pm.exact_fingerprints(tab[idx[11]:idx[11]+1])[0]}]
    assert not prefix_replay(ctx,rec,{"n":5,"fails":0},pm,Toy())["bounded_reconstruction_pass"]
    print("SYNTHETIC TIMING + PREFIX PROVENANCE SELF-TEST: PASS")
    return 0


def main():
    if len(sys.argv)>1 and sys.argv[1]=="--_event-worker":
        return worker(sys.argv[2:])
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--self-test",action="store_true")
    ap.add_argument("--authorize-readiness-only",action="store_true")
    ap.add_argument("--source-test-root",type=Path)
    ap.add_argument("--root",type=Path,default=Path.home()/"gw")
    ap.add_argument("--pe-dir",type=Path,default=Path.home()/"gwdata/pe")
    ap.add_argument("--repo",type=Path)
    ap.add_argument("--plan",type=Path)
    ap.add_argument("--phase",type=Path)
    ap.add_argument("--out",type=Path)
    args=ap.parse_args()
    if args.self_test:
        return self_test((args.source_test_root or args.root).resolve(strict=True))
    require(args.authorize_readiness_only and args.repo and args.plan and args.phase and args.out,
            "explicit readiness-only authorization and input/output required")
    require(not args.out.exists(),"output already exists; preserve prior record")
    root,pe_root,repo=(p.resolve(strict=True) for p in (args.root,args.pe_dir,args.repo))
    require(root.name=="gw" and pe_root.name=="pe" and pe_root.parent.name=="gwdata","unexpected historical roots")
    require(not any(args.out.parent.resolve(strict=True).is_relative_to(p) for p in (root,pe_root,repo)),
            "output must be outside historical source, PE and repo")
    q,pm=modules()
    result={"version":"1.0","stage":"D1-A preparation only","script_sha256":sha(Path(__file__)),
            "input_sha256":{"plan":sha(args.plan),"phase":sha(args.phase)},
            "status":"D1A_READINESS_IN_PROGRESS","blockers":[],"events":[],
            "timing_shifts_us":list(SHIFTS_US),"relative_residual_limit":REL_LIMIT,
            "absolute_residual_limit":ABS_LIMIT,"delay_error_us_limit":DELAY_ERROR_US_LIMIT,
            "max_prefix_attempts_per_event":MAX_PREFIX_CALLS,"required_returned_per_event":N_CEFG,
            "per_event_timeout_seconds":EVENT_TIMEOUT,"total_worker_budget_seconds":TOTAL_BUDGET,
            "original_v3_stop_preserved":True,"original_eob_raw_convergence_verdict":"FAIL_PRESERVED",
            "strain_access":False,"o4c_access":False,"lambda_fits":False,"noise_simulations":False,
            "scientific_execution_authorized":False,"EOB_generation":False,
            "pool_generation_manifest_frozen":False,"statistical_independence_established":False}
    q.save_initial(args.out,result)
    begin=time.monotonic()
    try:
        chain=pm.source_chain(root)
        recs=q.get_records(q.read_json(args.plan),pm)
        phase=q.read_json(args.phase)
        require(phase["script_sha256"]==PHASE_SHA and phase["input_sha256"]["plan"]==sha(args.plan)
                and phase["status"]=="D1_PHASE_DIAGNOSTIC_COMPLETE_REVIEW_REQUIRED"
                and not phase["blockers"] and phase["attempted_generations"]==6
                and phase["pairs_with_metrics"]==phase["both_hashes_reproduced_count"]==3
                and phase["original_convergence_verdict"]=="FAIL_PRESERVED"
                and phase["historical_source_chain"]==chain,"phase diagnosis lineage mismatch")
        result["historical_source_chain"]=chain
        result["historical_repo_provenance"]=verify_repo(repo,root,recs,pm)
        sys.path.insert(0,str(root))
        versions,errors=q.dependency_check()
        require(not errors and versions==phase["versions"],"environment differs from phase diagnostic")
        require(not q.version_differences(recs,root,pm,versions),"historical recorded version mismatch")
        result["versions"]=versions
        q.update_record(args.out,result)
        env=dict(os.environ)
        env["PYTHONDONTWRITEBYTECODE"]="1"
        for k in q.THREAD_ENV:
            env[k]="1"
        for k,(ev,(coh,rec)) in enumerate(recs.items(),1):
            remaining=TOTAL_BUDGET-(time.monotonic()-begin)
            require(remaining>1,"total readiness budget exhausted")
            tick=time.monotonic()
            print(f"[{k}/44] {coh}/{ev}",file=sys.stderr,flush=True)
            with tempfile.TemporaryDirectory(prefix="d1a_readiness_") as tmp:
                out=Path(tmp)/"worker.json"
                try:
                    proc=subprocess.run([sys.executable,str(Path(__file__).resolve()),"--_event-worker",
                                         str(root),str(pe_root),str(out)],cwd=tmp,env=env,
                                         input=json.dumps({"record":rec},allow_nan=False),
                                         text=True,capture_output=True,timeout=min(EVENT_TIMEOUT,remaining),check=False)
                except subprocess.TimeoutExpired:
                    result["events"].append({"event":ev,"cohort":coh,"status":"TIMEOUT"})
                    raise ValueError(f"{ev}: isolated event timeout")
                if proc.returncode!=0 or not out.is_file():
                    result["events"].append({"event":ev,"cohort":coh,"status":"WORKER_FAILURE",
                                             "returncode":proc.returncode})
                    tail=(proc.stderr or "").strip().splitlines()
                    raise ValueError(f"{ev}: worker failure: "+(tail[-1][:300] if tail else str(proc.returncode)))
                ans=q.read_json(out)
            require(ans["event"]==ev,"worker event mismatch")
            ans["cohort"]=coh
            ans["elapsed_seconds"]=round(time.monotonic()-tick,3)
            result["events"].append(ans)
            q.update_record(args.out,result)
            print(f"  timing legacy {ans['timing']['historical_residual_passes']}/{len(SHIFTS_US)}"
                  f" proposed {ans['timing']['proposed_residual_passes']}/{len(SHIFTS_US)}"
                  f"; prefix {ans['historical_prefix']['returned_count']}/{N_CEFG}"
                  f"; {ans['elapsed_seconds']} s",file=sys.stderr,flush=True)
            if not ans["historical_prefix"]["bounded_reconstruction_pass"]:
                result["blockers"].append(f"{ev}: bounded CEFG reconstruction incomplete")
            if not ans["timing"]["proposed_engineering_limits_met"]:
                result["blockers"].append(f"{ev}: proposed timing engineering limits failed")
            # No adaptive changes or retries. Continue collecting the other
            # fixed event results unless the wall-clock/structural guard fires.
            q.update_record(args.out,result)
        result["status"]=("D1A_READINESS_BLOCKED" if result["blockers"]
                          else "D1A_TIMING_AND_PREFIX_REPLAY_COMPLETE_REVIEW_REQUIRED")
    except Exception as e:
        result["status"]="D1A_READINESS_BLOCKED"
        result["blockers"].append(f"{type(e).__name__}: {e}")
    finally:
        rows=[x for x in result["events"] if "timing" in x and "historical_prefix" in x]
        tt=[t for x in rows for t in x["timing"]["rows"]]
        result["summary"]={"events_completed":len(rows),"planned_events":44,
            "timing_tests_completed":len(tt),"timing_tests_planned":44*len(SHIFTS_US),
            "original_residual_limits_met":sum(x["historical"]["residual_limits_met"] for x in tt),
            "proposed_residual_limits_met":sum(x["proposed"]["residual_limits_met"] for x in tt),
            "proposed_delay_limits_met":sum(x["proposed"]["delay_limit_met"] for x in tt),
            "prefix_reconstruction_events_passed":sum(x["historical_prefix"]["bounded_reconstruction_pass"] for x in rows),
            "prefix_generation_attempts":sum(x["historical_prefix"]["prefix_generation_attempts"] for x in rows),
            "reference_generations":len(rows),
            "max_original_abs_residual":max((x["historical"]["abs_whitened_residual"] for x in tt),default=None),
            "max_proposed_abs_residual":max((x["proposed"]["abs_whitened_residual"] for x in tt),default=None),
            "max_proposed_delay_error_us":max((x["proposed"]["delay_error_us"] for x in tt),default=None)}
        result["pending"]=["Review conditional historical prefix replay; not proof of global historical non-use or IID.",
            "Freeze usable fresh waveform manifests, check cross-pool realized waveform identity and generation capacity.",
            "Review time-refinement change and quantify effect on Lambda inference in a separately frozen synthetic diagnostic.",
            "D1-A calibration/checking simulation and D1-B qualification require separate approval.",
            "No O4c access authorized."]
        result["elapsed_seconds"]=round(time.monotonic()-begin,3)
        q.update_record(args.out,result)
    print(json.dumps({k:result[k] for k in ("status","blockers","summary","pending","elapsed_seconds")},indent=2))
    return 0 if result["status"].endswith("COMPLETE_REVIEW_REQUIRED") else 2


if __name__=="__main__":
    sys.exit(main())
