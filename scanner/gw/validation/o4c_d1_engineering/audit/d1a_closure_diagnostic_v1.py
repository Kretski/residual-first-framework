import hashlib
import io
import json
import sys
from pathlib import Path

import numpy as np

root = Path(sys.argv[1])
expected = sys.argv[2]
freeze = sys.argv[3]

def require(ok, message):
    if not ok:
        raise RuntimeError(message)

def sha(raw):
    return hashlib.sha256(raw).hexdigest()

raw = (root / "report.json").read_bytes()
require(sha(raw) == expected, "Report SHA256 mismatch")
r = json.loads(raw)

state_raw = (root / "state.json").read_bytes()
state = json.loads(state_raw)

require(
    r["status"] == state["status"]
    == "D1A_HISTORICAL_PILOT_COMPLETE_REVIEW_REQUIRED",
    "Unexpected status"
)

require(state["report_sha256"] == expected, "State report hash")
require(r["run_id"] == state["run_id"], "Run ID mismatch")
require(r["lineage"] == state["lineage"], "Lineage mismatch")
require(r["lineage"]["freeze_commit"] == freeze, "Freeze mismatch")
require(r["events"] == state["completed"], "Event receipt mismatch")
require(len(r["events"]) == 44, "Event count")
require(r["scans"] == 91520, "Scan count")
require(sum(e["scans"] for e in r["events"]) == 91520, "Receipt count")
require(state["active_event"] is None, "Active event remains")
require(state["blockers"] == [], "Unresolved blockers")

d = r["disposition"]

require(d == state["disposition"], "Disposition mismatch")
require(d["decision"] == "FURTHER_WORK_NO_D1B", "Unexpected decision")
require(d["method_qualified"] is False, "Qualification mismatch")
require(d["historical_verdict_changed"] is False, "Historical verdict changed")
require(d["o4c_access_authorized"] is False, "O4c authorization mismatch")
require(r["qualification_authorized"] is False, "Qualification authorized")
require(r["o4c_access"] is False, "O4c access detected")
require(r["strain_access"] is False, "Strain access detected")

verified = {}

def load_array(cohort, name):
    rel = f"catalog/{cohort}/{name}.npy"
    data = (root / rel).read_bytes()
    h = sha(data)

    require(h == r["artifact_sha256"][rel], f"Hash mismatch: {rel}")

    verified[rel] = h
    return np.load(io.BytesIO(data), allow_pickle=False)

results = {}

for c in ("search", "confirm"):

    tot = load_array(c, "catalog_profiles")
    require(tot.shape == (2, 2, 13, 40, 321), "Profile shape")
    require(np.isfinite(tot).all(), "Nonfinite profiles")

    ti = r["lineage"]["grid"][c]["truth_indices"]
    require(len(ti) == 11, "Truth count")
    require(len(set(ti)) == 11, "Duplicate truth index")

    continuous = tot[1]
    q = continuous - continuous.min(axis=-1, keepdims=True)
    j = np.minimum(q[0], q[1])

    band = np.asarray(r["results"][c]["thresholds"]["J"]["J"])
    require(band.shape == (321,), "Threshold shape")
    require(np.isfinite(band).all(), "Invalid threshold")

    saved = load_array(c, "J_primary")
    require(np.array_equal(saved, j <= band), "J mask mismatch")

    mask = saved[11]
    profile = j[11]

    def summarize(m, p):
        edge = m[:, 0] | m[:, -1]
        minima = p.min(axis=1)
        boundary_minimum = (
            (p[:, 0] == minima) | (p[:, -1] == minima)
        )

        return {
            "trials": len(m),
            "edge": int(edge.sum()),
            "coverage": int(m[:, ti[0]].sum()),
            "boundary_minima": int(boundary_minimum.sum()),
            "full_grid": int(m.all(axis=1).sum()),
            "full_grid_fraction": float(m.all(axis=1).mean()),
            "mean_grid_occupancy": float(m.mean()),
            "median_grid_occupancy": float(
                np.median(m.mean(axis=1))
            ),
            "median_profile_span": float(
                np.median(np.ptp(p, axis=1))
            )
        }

    all_j = summarize(mask, profile)

    require(
        all_j["edge"] == d["counts"][c]["J"]["edge"],
        "J edge mismatch"
    )
    require(
        all_j["coverage"] == d["counts"][c]["J"]["coverage"],
        "J coverage mismatch"
    )

    h0 = load_array(c, "H0_primary")[11]

    h0_edge = int((h0[:, 0] | h0[:, -1]).sum())
    h0_coverage = int(h0[:, ti[0]].sum())

    require(h0_edge == d["counts"][c]["H0"]["edge"], "H0 edge")
    require(h0_coverage == d["counts"][c]["H0"]["coverage"], "H0 coverage")

    calibration = []

    for level, t in enumerate(ti):
        v = j[level, :, t]

        require(
            band[t] == np.quantile(v, .9, method="higher"),
            "Frozen quantile mismatch"
        )

        calibration.append({
            "level_index": level,
            "grid_index": t,
            "threshold": float(band[t]),
            "XPHM_median": float(np.median(v[::2])),
            "EOB_median": float(np.median(v[1::2])),
            "XPHM_p90": float(np.quantile(v[::2], .9)),
            "EOB_p90": float(np.quantile(v[1::2], .9))
        })

    results[c] = {
        "H0": {
            "edge": h0_edge,
            "coverage": h0_coverage,
            "trials": len(h0)
        },
        "J": all_j,
        "J_XPHM": summarize(mask[::2], profile[::2]),
        "J_EOB": summarize(mask[1::2], profile[1::2]),
        "calibration": calibration,
        "paired_contrasts": r["results"][c]["contrasts"]
    }

record = {
    "status": "D1A_CLOSED_NOT_QUALIFIED",
    "decision": d["decision"],
    "freeze_commit": freeze,
    "run_id": r["run_id"],
    "report_sha256": expected,
    "state_sha256": sha(state_raw),
    "verified_catalog_artifacts": verified,
    "generation_manifest_sha256":
        r["lineage"]["generation_manifest_sha256"],
    "events_completed": len(r["events"]),
    "scans_completed": r["scans"],
    "active_runner_seconds": state["active_runner_seconds"],
    "prior_operator_verification": "D1A_PILOT_REPORT_REVERIFIED",
    "diagnostics": results,
    "interpretation": [
        "Boundary-reaching sets are not boundary minima.",
        "Broad confidence sets limit useful inference.",
        "Waveform-dependent calibration tails are a plausible contributing mechanism.",
        "The large difference in full-grid acceptance between Search and Confirmation remains incompletely explained."
    ],
    "causality_established": False,
    "statistical_independence_established": False,
    "historical_verdict_changed": False,
    "method_qualified": False,
    "qualification_authorized": False,
    "o4c_access_authorized": False,
    "new_simulations": 0
}

require(
    sha((root / "report.json").read_bytes()) == expected,
    "Report changed during diagnostic"
)
require(
    (root / "state.json").read_bytes() == state_raw,
    "State changed during diagnostic"
)

print(json.dumps(record, indent=2, allow_nan=False))
