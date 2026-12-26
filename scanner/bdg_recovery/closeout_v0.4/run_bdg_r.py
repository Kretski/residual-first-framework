"""Single authorized run. Requires explicit frozen manifest hash and clean output directory."""
import argparse,hashlib,json,sys,platform
from datetime import datetime,timezone
from pathlib import Path
import numpy as np
import scipy,sympy

FILES=('BDG_RECOVERY_BENCHMARK_SPEC_v0.4.md','generator.py','analyzer.py','oracle.py','scorer.py','selftests.py','run_bdg_r.py','requirements.txt')
def sha(p):
    return hashlib.sha256(Path(p).read_bytes()).hexdigest()
def json_default(a):
    if isinstance(a,np.ndarray):return a.tolist()
    if isinstance(a,np.generic):return a.item()
    raise TypeError(type(a))
def put(p,obj):
    p.write_text(json.dumps(obj,default=json_default,allow_nan=False,indent=2),encoding='utf-8')
def main():
    parser=argparse.ArgumentParser()
    parser.add_argument('--manifest',type=Path,required=True)
    parser.add_argument('--manifest-sha256',required=True)
    parser.add_argument('--out',type=Path,required=True)
    parser.add_argument('--execute-registered',action='store_true',required=True)
    a=parser.parse_args()
    if sys.flags.optimize:raise RuntimeError('optimized Python disables assertions')
    if (np.__version__,scipy.__version__,sympy.__version__)!=('2.3.5','1.17.0','1.14.0'):
        raise RuntimeError('package version mismatch')
    if sha(a.manifest)!=a.manifest_sha256.lower():raise RuntimeError('manifest hash mismatch')
    manifest=json.loads(a.manifest.read_text(encoding='utf-8-sig'))
    if set(manifest)!=set(FILES):raise RuntimeError('manifest must cover every required input')
    root=Path(__file__).resolve().parent
    if any(sha(root/f)!=manifest[f].lower() for f in FILES):raise RuntimeError('input hash mismatch')
    # One-run directory guard. Preserve failed attempts.
    a.out.mkdir(parents=False,exist_ok=False)
    put(a.out/'STARTED.json',dict(started_utc=datetime.now(timezone.utc).isoformat(),manifest=manifest,manifest_sha256=a.manifest_sha256,python=sys.version,platform=platform.platform(),numpy=np.__version__,scipy=scipy.__version__,sympy=sympy.__version__))
    import contextlib,traceback
    with (a.out/'run.log').open('w',encoding='utf-8') as log,contextlib.redirect_stdout(log),contextlib.redirect_stderr(log):
        try:
            from selftests import run_tests
            o=run_tests()
            put(a.out/'oracle.json',{str(k):v for k,v in o.items()})
            from generator import generate
            from analyzer import analyze
            from scorer import score
            obs,truth=generate()
            np.savez_compressed(a.out/'observed.npz',**obs)
            np.savez_compressed(a.out/'truth.npz',**truth)
            results={}
            for order in (3,5):
                results[order]=analyze(obs,order)
                np.savez_compressed(a.out/f'R{order}.npz',**results[order])
            r=score(truth,results,o)
            # JSON has no nonfinite floats: mark uncomputable summaries explicitly.
            def clean(x):
                if isinstance(x,dict):return {k:clean(v) for k,v in x.items()}
                if isinstance(x,list):return [clean(v) for v in x]
                if isinstance(x,(float,np.floating)) and not np.isfinite(x):return None
                return x
            put(a.out/'results.json',clean(r))
            print(r['qualification'],r['science_verdicts'],flush=True)
        except BaseException:
            traceback.print_exc()
            raise
        finally:
            log.flush()
            put(a.out/'output_hashes.json',{p.name:sha(p) for p in a.out.iterdir() if p.is_file() and p.name!='output_hashes.json'})
if __name__=='__main__':main()
