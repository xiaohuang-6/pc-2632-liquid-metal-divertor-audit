#!/usr/bin/env python3
"""Self-contained forensic audit of archive/results_0..3.json.gz for PC-2632."""
import gzip
import json
import math
import pathlib
import sys

import numpy as np
from scipy.optimize import brentq


def Phi_B(h, B):
    b2 = B * B
    return math.log(h + b2) - b2 / (h + b2)


def h_sat_cont(x, B, d, alpha=0.1):
    target = Phi_B(1.0, B) - (alpha / d) * x
    if target <= Phi_B(0.0, B):
        return 0.0
    return brentq(lambda h: Phi_B(h, B) - target, 0.0, 1.0, xtol=1e-15)


def audit_archive(repo_root):
    root = pathlib.Path(repo_root)
    rows = []
    shard_info = []
    for t in range(4):
        p = root / "archive" / f"results_{t}.json.gz"
        with gzip.open(p, "rt", encoding="utf-8") as fh:
            d = json.load(fh)
        assert d["problem"] == "PC-2632"
        assert d["task"] == t
        assert d["requested"] == 2048
        assert d["failed"] == 0
        assert len(d["cases"]) == 2048
        shard_info.append({"task": t, "requested": d["requested"], "failed": d["failed"], "realized": len(d["cases"])})
        rows.extend(d["cases"])

    assert len(rows) == 8192
    by_c = {c: {} for c in range(8)}
    for r in rows:
        by_c[r["case"]][r["rep"]] = r
    for c in range(8):
        assert sorted(by_c[c].keys()) == list(range(1024))

    # Exact CRN pairing across all 8 controls
    max_dB = 0.0
    max_dd = 0.0
    for rep in range(1024):
        B0 = by_c[0][rep]["field"]
        d0 = by_c[0][rep]["drive"]
        for c in range(1, 8):
            max_dB = max(max_dB, abs(by_c[c][rep]["field"] - B0))
            max_dd = max(max_dd, abs(by_c[c][rep]["drive"] - d0))

    # Theorem 1b exact lower bound check + profile/clamp stats
    t_clamp_h1 = 1.0 + math.log(20.0) / 5.0
    total_nonmono = 0
    total_min_not_outlet = 0
    total_gt_tclamp1 = 0
    total_gt_2p6 = 0
    max_hout_minus_min = 0.0
    min_margin_hsat = 1e9
    min_margin_row = None
    per_case = []
    for c in range(8):
        mfs = np.array([by_c[c][i]["minFilm"] for i in range(1024)])
        pts = np.array([by_c[c][i]["peakT"] for i in range(1024)])
        evs = np.array([by_c[c][i]["evaporated"] for i in range(1024)])
        houts = np.array([by_c[c][i]["depth"][-1] for i in range(1024)])
        nonm = 0
        not_out = 0
        for i in range(1024):
            r = by_c[c][i]
            h = np.array(r["depth"])
            assert len(h) == 96
            if np.any(np.diff(h) > 0):
                nonm += 1
            if int(np.argmin(h)) != 95:
                not_out += 1
            gap = float(h[-1] - r["minFilm"])
            if gap > max_hout_minus_min:
                max_hout_minus_min = gap
            hs = h_sat_cont(1.0, r["field"], r["drive"])
            margin = float(r["minFilm"] - hs)
            if margin < min_margin_hsat:
                min_margin_hsat = margin
                min_margin_row = {"case": c, "rep": i, "field": r["field"], "drive": r["drive"], "minFilm": r["minFilm"], "h_sat_1": hs}
        gt_tc = int(np.sum(pts > t_clamp_h1))
        gt_26 = int(np.sum(pts > 2.6))
        total_nonmono += nonm
        total_min_not_outlet += not_out
        total_gt_tclamp1 += gt_tc
        total_gt_2p6 += gt_26
        Bs = np.array([by_c[c][i]["field"] for i in range(1024)])
        ds = np.array([by_c[c][i]["drive"] for i in range(1024)])
        f0s = ds / (1.0 + Bs * Bs)
        per_case.append({
            "case": c, "a": c % 4, "b": c // 4, "load": round(0.5 + 0.35 * (c % 4), 4), "n": 1024,
            "minFilm_mean": float(mfs.mean()), "minFilm_se": float(mfs.std(ddof=1) / 32.0), "minFilm_min": float(mfs.min()),
            "h95_mean": float(houts.mean()),
            "peakT_mean": float(pts.mean()), "peakT_se": float(pts.std(ddof=1) / 32.0), "peakT_max": float(pts.max()),
            "evap_mean": float(evs.mean()), "evap_se": float(evs.std(ddof=1) / 32.0), "evap_max": float(evs.max()),
            "nonmono_depth": nonm, "min_not_outlet": not_out,
            "peakT_gt_tclamp_h1": gt_tc, "peakT_gt_2p6": gt_26,
            "corr_B_minFilm": float(np.corrcoef(Bs, mfs)[0, 1]),
            "corr_B_peakT": float(np.corrcoef(Bs, pts)[0, 1]),
            "corr_f0_peakT": float(np.corrcoef(f0s, pts)[0, 1]),
            "corr_drive_peakT": float(np.corrcoef(ds, pts)[0, 1]),
        })

    # CRN paired pulse contrasts (b=1 minus b=0)
    crn_pulse = []
    for a in range(4):
        entry = {"a": a, "load": round(0.5 + 0.35 * a, 4)}
        for key in ["minFilm", "peakT", "evaporated"]:
            x0 = np.array([by_c[a][i][key] for i in range(1024)])
            x1 = np.array([by_c[a + 4][i][key] for i in range(1024)])
            diff = x1 - x0
            se_p = float(diff.std(ddof=1) / 32.0)
            se_u = float(math.sqrt((x0.var(ddof=1) + x1.var(ddof=1)) / 1024.0))
            entry[key] = {
                "delta": float(diff.mean()),
                "se_paired": se_p,
                "se_unpaired": se_u,
                "se_reduction": se_u / se_p,
                "var_reduction": (se_u / se_p) ** 2,
            }
        crn_pulse.append(entry)

    return {
        "problem": "PC-002632",
        "shards": shard_info,
        "total_rows": len(rows),
        "crn_max_dB": max_dB,
        "crn_max_ddrive": max_dd,
        "total_nonmono_depth": total_nonmono,
        "total_min_not_outlet": total_min_not_outlet,
        "max_hout_minus_minFilm": max_hout_minus_min,
        "t_clamp_h1": t_clamp_h1,
        "total_peakT_gt_tclamp_h1": total_gt_tclamp1,
        "total_peakT_gt_2p6": total_gt_2p6,
        "min_margin_over_hsat1": min_margin_hsat,
        "min_margin_row": min_margin_row,
        "per_case": per_case,
        "crn_pulse_contrasts": crn_pulse,
    }


if __name__ == "__main__":
    root = sys.argv[1] if len(sys.argv) > 1 else "."
    res = audit_archive(root)
    if len(sys.argv) > 2:
        pathlib.Path(sys.argv[2]).write_text(json.dumps(res, indent=2) + "\n")
    else:
        print(json.dumps(res, indent=2))
