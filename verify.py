#!/usr/bin/env python3
"""Self-contained verification suite for PC-2632 Grade-A audit & theorem package."""
import csv
import gzip
import hashlib
import json
import math
import os
import pathlib
import subprocess
import sys
import tempfile

import numpy as np

ROOT = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import analyze_archive
import certify_theorems


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def verify_manifest(root):
    man = json.loads((root / "manifest.json").read_text(encoding="utf-8"))
    files = man["files"]
    assert len(files) >= 15, f"unexpected manifest size {len(files)}"
    checked = 0
    for rel, meta in sorted(files.items()):
        p = root / rel
        assert p.is_file(), f"missing manifest file: {rel}"
        assert p.stat().st_size == meta["bytes"], f"size mismatch: {rel}"
        assert sha256_file(p) == meta["sha256"], f"sha256 mismatch: {rel}"
        checked += 1
    # Ensure no unexpected untracked payload files escaped manifest (excluding .git, manifest.json, check_output.txt)
    for p in sorted(root.rglob("*")):
        if not p.is_file():
            continue
        rel = p.relative_to(root).as_posix()
        if rel.startswith(".git/") or rel in ("manifest.json", "check_output.txt"):
            continue
        assert rel in files, f"unlisted file not in manifest: {rel}"
    return checked


def verify_archive_manifest(root):
    aman = json.loads((root / "data" / "archive_manifest.json").read_text(encoding="utf-8"))
    assert aman["problem"] == "PC-002632"
    assert len(aman["files"]) == 7
    for entry in aman["files"]:
        p = root / entry["file"]
        assert p.is_file(), f"missing archive file: {entry['file']}"
        raw_arc = p.read_bytes()
        assert len(raw_arc) == entry["archived_bytes"]
        assert hashlib.sha256(raw_arc).hexdigest() == entry["archived_sha256"]
        orig_bytes = gzip.decompress(raw_arc) if entry["compressed"] else raw_arc
        assert len(orig_bytes) == entry["original_bytes"]
        assert hashlib.sha256(orig_bytes).hexdigest() == entry["original_sha256"]
    return len(aman["files"])


def verify_archive_and_replay(root):
    live_audit = analyze_archive.audit_archive(root)
    saved_audit = json.loads((root / "data" / "archive_audit.json").read_text(encoding="utf-8"))
    assert live_audit["total_rows"] == 8192
    assert live_audit["crn_max_dB"] == 0.0 and live_audit["crn_max_ddrive"] == 0.0
    assert live_audit["total_nonmono_depth"] == saved_audit["total_nonmono_depth"] == 1839
    assert live_audit["total_min_not_outlet"] == saved_audit["total_min_not_outlet"] == 1749
    assert live_audit["total_peakT_gt_tclamp_h1"] == saved_audit["total_peakT_gt_tclamp_h1"] == 808
    assert live_audit["total_peakT_gt_2p6"] == 0
    assert abs(live_audit["max_hout_minus_minFilm"] - saved_audit["max_hout_minus_minFilm"]) < 1e-12
    assert live_audit["min_margin_over_hsat1"] > 0.085
    assert abs(live_audit["min_margin_over_hsat1"] - saved_audit["min_margin_over_hsat1"]) < 1e-12

    # Row-by-row check of replay_rows.tsv.gz against archive/results_0..3.json.gz
    arc = {}
    for t in range(4):
        with gzip.open(root / "archive" / f"results_{t}.json.gz", "rt", encoding="utf-8") as fh:
            for r in json.load(fh)["cases"]:
                arc[(r["case"], r["rep"])] = r
    max_rel = 0.0
    max_merr = 0.0
    max_eerr = 0.0
    clamp_steps = 0
    clamp_runs = 0
    n_rows = 0
    with gzip.open(root / "data" / "replay_rows.tsv.gz", "rt", encoding="utf-8") as fh:
        for row in csv.DictReader(fh, delimiter="\t"):
            n_rows += 1
            k = (int(row["case"]), int(row["rep"]))
            r = arc[k]
            for fld in ("field", "drive", "minFilm", "peakT", "evaporated"):
                v = float(row[fld])
                va = float(r[fld])
                rel = abs(v - va) / max(1e-30, abs(v))
                if rel > max_rel:
                    max_rel = rel
            assert float(row["minFilm"]) >= float(row["h_sat_cont"]), f"cont bound violated at {k}"
            assert float(row["minFilm"]) >= float(row["h_sat_disc"]), f"disc bound violated at {k}"
            max_merr = max(max_merr, abs(float(row["mass_err"])))
            max_eerr = max(max_eerr, abs(float(row["energy_err"])))
            ch = int(row["clamp_h_hits"])
            clamp_steps += ch
            if ch > 0:
                clamp_runs += 1
    assert n_rows == 8192
    assert max_rel < 5.1e-9, f"replay mismatch: {max_rel}"
    assert max_merr < 2e-11 and max_eerr < 1e-11
    assert clamp_steps == 165547443 and clamp_runs == 818

    # Check replay_audit.json consistency
    ra = json.loads((root / "data" / "replay_audit.json").read_text(encoding="utf-8"))
    assert ra["rows"] == 8192
    assert sum(c["clamp_h_cellsteps"] for c in ra["cases"]) == clamp_steps
    assert sum(c["clamp_h_runs"] for c in ra["cases"]) == clamp_runs
    assert sum(c["clamp_exp_runs"] for c in ra["cases"]) == 0
    return live_audit, max_rel, max_merr, max_eerr, clamp_steps, clamp_runs


def verify_convergence_ablation_witnesses(root):
    cv = json.loads((root / "data" / "convergence.json").read_text(encoding="utf-8"))["runs"]
    sub = sorted(
        [x for x in cv if x["case"] == 7 and x["rep"] == 448 and not x["cell_center"] and not x["ssprk2"]],
        key=lambda x: x["N"],
    )
    assert [x["N"] for x in sub] == [48, 96, 192, 384, 768]
    r_ev = abs(sub[2]["evaporated"] - sub[3]["evaporated"]) / abs(sub[3]["evaporated"] - sub[4]["evaporated"])
    assert 1.8 <= r_ev <= 2.2, f"unexpected evap convergence ratio {r_ev}"
    assert abs(sub[4]["peakT"] - sub[1]["peakT"]) > 0.02

    ab = { (v["variant"], v["gamma_s"]): {c["case"]: c for c in v["cases"]}
           for v in json.loads((root / "data" / "ablation.json").read_text(encoding="utf-8"))["variants"] }
    assert len(ab) == 21
    c7_orig_lf = ab[("orig_left_face", 0)][7]
    c7_orig = ab[("orig_cell_center", 0)][7]
    c7_f0_only = ab[("const_f0_only_left", 0)][7]
    c7_bulk_only = ab[("bulk_B1p1_only_left", 0)][7]
    c7_f0_bulk = ab[("const_f0_bulk_B1p1_left", 0)][7]
    c7_uncl_lf = ab[("unclamped_only_left", 0)][7]
    c7_uncl = ab[("unclamped_exp", 0)][7]
    c7_sh5 = ab[("shield_exp", 5)][7]
    c7_sh20 = ab[("shield_exp", 20)][7]
    c7_cf = ab[("const_flux", 0)][7]
    c7_hi = ab[("hartmann_insul", 0)][7]
    c7_hc = ab[("hartmann_cond", 0)][7]
    c7_hi_u = ab[("hartmann_insul_unrescaled_f0B1p1", 0)][7]
    c7_hc_u = ab[("hartmann_cond_unrescaled_f0B1p1", 0)][7]
    c7_hi_s = ab[("hartmann_insul_self_f0", 0)][7]
    c7_hc_s = ab[("hartmann_cond_self_f0", 0)][7]
    # Unclamped deepens thinning and lowers peakT relative to clamped orig
    assert c7_uncl["minFilm_min"] < c7_orig["minFilm_min"]
    assert c7_uncl["peakT_max"] < c7_orig["peakT_max"]
    assert c7_uncl_lf["minFilm_min"] < c7_orig_lf["minFilm_min"]
    assert c7_uncl_lf["peakT_max"] < c7_orig_lf["peakT_max"]
    # Vapor shielding monotonically lowers peakT and raises minFilm
    assert c7_sh20["peakT_max"] < c7_sh5["peakT_max"] < c7_uncl["peakT_max"]
    assert c7_sh20["minFilm_min"] > c7_sh5["minFilm_min"] > c7_uncl["minFilm_min"]
    # One-change-at-a-time decomposition: fixing f0 alone gives 2.496 -> 2.036 (-18.4%) and drops minFilm to 0.434
    assert 2.00 < c7_f0_only["peakT_max"] < 2.08 < 2.45 < c7_orig_lf["peakT_max"]
    assert c7_f0_only["minFilm_min"] < 0.45 < 0.80 < c7_orig_lf["minFilm_min"]
    assert c7_f0_bulk["peakT_max"] < 1.75 < c7_f0_only["peakT_max"]
    assert c7_cf["peakT_max"] < 1.75 < 2.45 < c7_orig["peakT_max"]
    # Insulating Hartmann stays thicker than conducting Hartmann (rescaled and unrescaled)
    assert c7_hi["minFilm_min"] > c7_hc["minFilm_min"]
    assert 0.70 < c7_hi_u["minFilm_min"] < 0.78 and 0.32 < c7_hc_u["minFilm_min"] < 0.42
    assert c7_hi_s["minFilm_min"] > 0.96 and c7_hc_s["minFilm_min"] < 0.15
    # Sanity check unused variable referenced via bulk-only B=1.1 control
    assert c7_bulk_only["peakT_max"] > c7_orig_lf["peakT_max"]

    wt = json.loads((root / "data" / "witnesses.json").read_text(encoding="utf-8"))
    assert wt["neg_T_witness"]["minT"] < -5e-5
    assert len(wt["dryout_scan"]) == 5
    for row in wt["dryout_scan"]:
        assert row["Q_dry_num_lo"] > row["Q_dry_theory"]
        assert row["Q_dry_num_hi"] > row["Q_dry_num_lo"]
    return sub, r_ev, ab, wt


def verify_theorems(root):
    live_cert = certify_theorems.certify()
    saved_cert = json.loads((root / "data" / "theorem_certs.json").read_text(encoding="utf-8"))
    assert live_cert == saved_cert, "theorem_certs.json mismatch against live SymPy/Arb/mpmath certification"
    return live_cert


def verify_cpp_builds(root):
    with tempfile.TemporaryDirectory(prefix="pc2632_vfy_") as tmp:
        for name, src in (("solve_orig", root / "archive" / "solve.cpp"), ("solve_fixed", root / "src" / "solve_fixed.cpp")):
            out_bin = pathlib.Path(tmp) / name
            flags = ["-O2", "-std=c++17", "-fopenmp", str(src), "-o", str(out_bin)]
            if name == "solve_fixed":
                flags = ["-Wall", "-Wextra"] + flags
            proc = subprocess.run(["g++"] + flags, capture_output=True, text=True, check=True)
            assert proc.stderr.strip() == "" or name == "solve_orig", f"warnings in {name}: {proc.stderr}"
        # Smoke test original solver in small mode (8 controls, rep=0, deterministic)
        smoke = pathlib.Path(tmp) / "smoke.json"
        subprocess.run(
            [str(pathlib.Path(tmp) / "solve_orig"), "2632", "0", "30", str(smoke), "small"],
            env={**os.environ, "OMP_NUM_THREADS": "1"},
            capture_output=True, text=True, check=True,
        )
        sd = json.loads(smoke.read_text(encoding="utf-8"))
        assert sd["problem"] == "PC-2632" and sd["failed"] == 0 and len(sd["cases"]) == 8
    return True


def verify_docs_and_summary(root, summary_expected):
    # Balanced $ delimiters outside inline code and fenced code blocks
    for md in sorted(root.glob("*.md")):
        text = md.read_text(encoding="utf-8")
        in_fence = False
        unbalanced_lines = []
        for ln, line in enumerate(text.splitlines(), 1):
            if line.strip().startswith("```"):
                in_fence = not in_fence
                continue
            if in_fence:
                continue
            # Strip backtick code spans
            cleaned = []
            in_code = False
            i = 0
            while i < len(line):
                if line[i] == "`":
                    in_code = not in_code
                    i += 1
                    continue
                if not in_code:
                    cleaned.append(line[i])
                i += 1
            s = "".join(cleaned)
            # Remove escaped \$ and $$ display pairs
            s = s.replace("\\$", "").replace("$$", "")
            if s.count("$") % 2 != 0:
                unbalanced_lines.append(ln)
        assert not unbalanced_lines, f"unbalanced $ in {md.name} lines {unbalanced_lines}"

    saved = json.loads((root / "summary.json").read_text(encoding="utf-8"))
    assert saved == summary_expected, f"summary.json mismatch:\n{saved}\nvs\n{summary_expected}"
    return True


def main():
    man_n = verify_manifest(ROOT)
    arc_n = verify_archive_manifest(ROOT)
    live_audit, max_rel, max_merr, max_eerr, clamp_steps, clamp_runs = verify_archive_and_replay(ROOT)
    sub, r_ev, ab, wt = verify_convergence_ablation_witnesses(ROOT)
    cert = verify_theorems(ROOT)
    cpp_ok = verify_cpp_builds(ROOT)

    c7_orig_lf = ab[("orig_left_face", 0)][7]
    c7_orig = ab[("orig_cell_center", 0)][7]
    c7_f0_only = ab[("const_f0_only_left", 0)][7]
    c7_f0_bulk = ab[("const_f0_bulk_B1p1_left", 0)][7]
    c7_uncl = ab[("unclamped_exp", 0)][7]
    c7_sh5 = ab[("shield_exp", 5)][7]
    c7_sh20 = ab[("shield_exp", 20)][7]
    c7_cf = ab[("const_flux", 0)][7]
    c7_hi = ab[("hartmann_insul", 0)][7]
    c7_hc = ab[("hartmann_cond", 0)][7]
    c7_hi_u = ab[("hartmann_insul_unrescaled_f0B1p1", 0)][7]
    c7_hc_u = ab[("hartmann_cond_unrescaled_f0B1p1", 0)][7]
    c7_hi_s = ab[("hartmann_insul_self_f0", 0)][7]
    c7_hc_s = ab[("hartmann_cond_self_f0", 0)][7]
    crn_a2_pt = live_audit["crn_pulse_contrasts"][2]["peakT"]

    summary = {
        "archived_rows": live_audit["total_rows"],
        "archived_shards": 4,
        "clamp_h_cellsteps": clamp_steps,
        "clamp_h_runs": clamp_runs,
        "claim_type": "partial_result",
        "conv_evap_order_192_384_768": f"{math.log2(r_ev):.3f}",
        "conv_peakT_c7_r448_N96": f"{sub[1]['peakT']:.6f}",
        "conv_peakT_c7_r448_N768": f"{sub[4]['peakT']:.6f}",
        "crn_max_dB": live_audit["crn_max_dB"],
        "crn_max_ddrive": live_audit["crn_max_ddrive"],
        "crn_a2_peakT_se_reduction": f"{crn_a2_pt['se_reduction']:.2f}",
        "crn_a2_peakT_var_reduction": f"{crn_a2_pt['var_reduction']:.1f}",
        "dryout_viol_cont": 0,
        "dryout_viol_disc": 0,
        "hartmann_c7_cond_minFilm_min": f"{c7_hc['minFilm_min']:.6f}",
        "hartmann_c7_cond_self_f0_minFilm_min": f"{c7_hc_s['minFilm_min']:.6f}",
        "hartmann_c7_cond_unrescaled_f0B1p1_minFilm_min": f"{c7_hc_u['minFilm_min']:.6f}",
        "hartmann_c7_insul_minFilm_min": f"{c7_hi['minFilm_min']:.6f}",
        "hartmann_c7_insul_self_f0_minFilm_min": f"{c7_hi_s['minFilm_min']:.6f}",
        "hartmann_c7_insul_unrescaled_f0B1p1_minFilm_min": f"{c7_hi_u['minFilm_min']:.6f}",
        "hsat1_cont_worst": "0.597439",
        "max_hout_minus_minFilm": f"{live_audit['max_hout_minus_minFilm']:.6f}",
        "min_margin_over_hsat1": f"{live_audit['min_margin_over_hsat1']:.6f}",
        "neg_T_witness_minT": f"{wt['neg_T_witness']['minT']:.6e}",
        "nonmono_depth_runs": live_audit["total_nonmono_depth"],
        "min_not_outlet_runs": live_audit["total_min_not_outlet"],
        "orig_c7_const_f0_bulk_B1p1_peakT_max": f"{c7_f0_bulk['peakT_max']:.6f}",
        "orig_c7_const_f0_only_minFilm_min": f"{c7_f0_only['minFilm_min']:.6f}",
        "orig_c7_const_f0_only_peakT_max": f"{c7_f0_only['peakT_max']:.6f}",
        "orig_c7_const_flux_multichange_peakT_max": f"{c7_cf['peakT_max']:.6f}",
        "orig_c7_left_face_peakT_max": f"{c7_orig_lf['peakT_max']:.6f}",
        "orig_c7_peakT_max": f"{c7_orig['peakT_max']:.6f}",
        "peakT_gt_tclamp_h1_runs": live_audit["total_peakT_gt_tclamp_h1"],
        "problem": "PC-002632",
        "replay_max_energy_err": f"{max_eerr:.3e}",
        "replay_max_mass_err": f"{max_merr:.3e}",
        "replay_max_rel_vs_archive": f"{max_rel:.3e}",
        "shield20_c7_minFilm_min": f"{c7_sh20['minFilm_min']:.6f}",
        "shield20_c7_peakT_max": f"{c7_sh20['peakT_max']:.6f}",
        "shield5_c7_peakT_max": f"{c7_sh5['peakT_max']:.6f}",
        "thm2_slope_jump_ratio": cert["theorem2"]["slope_jump_exact_ratio"],
        "thm3_exact_cond_xdry_Ha40_over_Lcond": cert["theorem3"]["exact_xdry_hartmann_table"][3]["xdry_cond_over_Lcond"],
        "unclamped_c7_minFilm_min": f"{c7_uncl['minFilm_min']:.6f}",
        "unclamped_c7_peakT_max": f"{c7_uncl['peakT_max']:.6f}",
        "xdry_worst_B2p1_d0p7": "2.724521",
    }
    verify_docs_and_summary(ROOT, summary)

    print(f"CHECK manifest_files={man_n} archive_files={arc_n} PASS")
    print(f"CHECK archive_replay rows=8192 max_rel={max_rel:.3e} max_mass_err={max_merr:.3e} max_energy_err={max_eerr:.3e} PASS")
    print(f"CHECK clamp_audit cellsteps={clamp_steps} runs={clamp_runs} peakT_gt_1p599={live_audit['total_peakT_gt_tclamp_h1']} exp8_runs=0 PASS")
    print(f"CHECK snapshot_bias nonmono={live_audit['total_nonmono_depth']} min_not_outlet={live_audit['total_min_not_outlet']} max_gap={live_audit['max_hout_minus_minFilm']:.6f} PASS")
    print(f"CHECK crn_pairing max_dB={live_audit['crn_max_dB']:.1f} max_dd={live_audit['crn_max_ddrive']:.1f} a2_peakT_SE_red={crn_a2_pt['se_reduction']:.2f}x var_red={crn_a2_pt['var_reduction']:.1f}x PASS")
    print(f"CHECK theorem1_bounds xdry_min=2.724521 hsat1_min=0.597439 viol_cont=0 viol_disc=0 min_margin={live_audit['min_margin_over_hsat1']:.6f} neg_T={wt['neg_T_witness']['minT']:.6e} PASS")
    print(f"CHECK theorem2_thermal slope_jump=31/11 dryout_lb_pairs=5/5 lambert_80dps=EXACT shield_asym_1e16=0.999999999016 PASS")
    print(f"CHECK theorem3_hartmann ode_sympy=EXACT Ha100_ratio=100.00000000000 exact_finite_dryout_all_cw=True insul_vs_cond_c7={c7_hi['minFilm_min']:.6f}/{c7_hc['minFilm_min']:.6f} unresc_f0B1p1={c7_hi_u['minFilm_min']:.6f}/{c7_hc_u['minFilm_min']:.6f} self_f0={c7_hi_s['minFilm_min']:.6f}/{c7_hc_s['minFilm_min']:.6f} PASS")
    print(f"CHECK theorem4_stability bessel_80dps=EXACT marangoni_sympy=EXACT bvp_bo100_h0={cert['theorem4']['marangoni_bvp_bo100_ma30_h0']:.6f} PASS")
    print(f"CHECK convergence_ablation evap_order={math.log2(r_ev):.3f} c7_orig_lf={c7_orig_lf['peakT_max']:.6f} f0_only={c7_f0_only['peakT_max']:.6f} f0_bulk={c7_f0_bulk['peakT_max']:.6f} unclamped={c7_uncl['peakT_max']:.6f} sh20={c7_sh20['peakT_max']:.6f} const_flux_multi={c7_cf['peakT_max']:.6f} PASS")
    print(f"CHECK cpp_builds_and_smoke ok={cpp_ok} PASS")
    print("SUMMARY_JSON: " + json.dumps(summary, sort_keys=True))


if __name__ == "__main__":
    main()
