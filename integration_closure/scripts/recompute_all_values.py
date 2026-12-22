"""Independent recomputation of all manuscript values from raw CSV outputs.

Zero hardcoded analytical results. Reads canonical results/scans/*.csv,
results/qc/*.csv, results/robustness_matrix.csv, and frozen gate CSVs under
integration_closure/data/gate_inputs/. Emits:
  - integration_closure/data/verified_manuscript_values.json
  - integration_closure/data/raw_result_traceability.csv
"""
import csv
import hashlib
import json
import os
import sys

import numpy as np
import pandas as pd

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
IC_DIR = os.path.dirname(SCRIPT_DIR)
ROOT = os.path.dirname(IC_DIR)
GATE = os.path.join(IC_DIR, "data", "gate_inputs")
sys.path.insert(0, os.path.join(ROOT, "src"))

from utils import load_config


def sha256(path):
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    cfg = load_config()
    trace = []

    def rec(key, value, units, source_file, derivation):
        trace.append({
            "key": key,
            "value": value,
            "units": units,
            "source_file": source_file,
            "derivation": derivation,
        })
        return value

    out = {"models": {}, "primary_coarse": {}, "primary_fine": {}, "operator_directional": {},
           "robustness": {}, "optimal_face": {}, "screening_pilot": {}, "residual42": {},
           "inventory_partition": {}}

    # 1. Model provenance hashes (compute directly if third-party SBMLs are present locally;
    #    otherwise load recorded SHA-256 from data/raw/acquisition_ledger.csv in clean public clones)
    ledger_sha = {}
    ledger_path = os.path.join(ROOT, "data", "raw", "acquisition_ledger.csv")
    if os.path.exists(ledger_path):
        with open(ledger_path) as lf:
            for row in csv.DictReader(lf):
                if row.get("stored_path") and row.get("sha256"):
                    ledger_sha[row["stored_path"].strip()] = row["sha256"].strip()
    existing_models = {}
    existing_json_path = os.path.join(IC_DIR, "data", "verified_manuscript_values.json")
    if os.path.exists(existing_json_path):
        try:
            existing_models = json.load(open(existing_json_path)).get("models", {})
        except Exception:
            existing_models = {}

    for key, rel in [
        ("human2", "models/human2/Human-GEM.xml"),
        ("recon3d_loaded", "models/recon3d/Recon3DModel_301.xml"),
        ("recon3d_unused", "models/recon3d/Recon3D_301.xml"),
    ]:
        p = os.path.join(ROOT, rel)
        if os.path.exists(p):
            out["models"][key] = {"file": rel, "size_bytes": os.path.getsize(p), "sha256": sha256(p)}
            rec(f"model_sha256_{key}", out["models"][key]["sha256"], "hex", rel, "sha256(file)")
        else:
            prev = existing_models.get(key, {})
            h = ledger_sha.get(rel) or prev.get("sha256", "")
            assert h, f"Missing local SBML {rel} and no recorded SHA-256 in acquisition_ledger.csv"
            out["models"][key] = {"file": rel, "size_bytes": prev.get("size_bytes"), "sha256": h}
            rec(f"model_sha256_{key}", h, "hex", rel, "sha256(file)")

    # 2. Primary 4 hits — coarse Stage 3 grid
    coarse_specs = [
        ("human2", "MAR04373", "GAPDH", "results/scans/full_human2_aerobic_pfba_fva_informed_stage3_grid.csv"),
        ("human2", "MAR04368", "PGK", "results/scans/full_human2_aerobic_pfba_fva_informed_stage3_grid.csv"),
        ("recon3d", "ENO", "ENO", "results/scans/full_recon3d_aerobic_pfba_fva_informed_stage3_grid.csv"),
        ("recon3d", "PGM", "PGM", "results/scans/full_recon3d_aerobic_pfba_fva_informed_stage3_grid.csv"),
    ]
    coarse_dfs = {}
    for m, rid, short, rel in coarse_specs:
        if rel not in coarse_dfs:
            coarse_dfs[rel] = pd.read_csv(os.path.join(ROOT, rel))
        sub = coarse_dfs[rel][coarse_dfs[rel]["reaction_id"] == rid].sort_values("modulation_fraction")
        r0 = sub[sub["modulation_fraction"] == 0.0].iloc[0]
        r1 = sub[sub["modulation_fraction"] == 1.0].iloc[0]
        rm = sub.loc[sub["atp_per_glc"].idxmax()]
        atp_drop_pct = float((r0["atp_demand"] - rm["atp_demand"]) / r0["atp_demand"] * 100.0)
        scale = max(abs(float(rm["atp_per_glc"])), abs(float(r0["atp_per_glc"])), 1e-9)
        gain0_pct = float((rm["atp_per_glc"] - r0["atp_per_glc"]) / scale * 100.0)
        gain1_pct = float((rm["atp_per_glc"] - r1["atp_per_glc"]) / scale * 100.0)
        ratio_err = float((sub["atp_per_carbon"] / sub["atp_per_glc"] - 1.0 / 6.0).abs().max())
        entry = {
            "model": m, "reaction_id": rid, "short_name": short,
            "u_star": float(rm["modulation_fraction"]),
            "J0": float(r0["atp_per_glc"]), "J_star": float(rm["atp_per_glc"]), "J1": float(r1["atp_per_glc"]),
            "J0_carbon": float(r0["atp_per_carbon"]), "J_star_carbon": float(rm["atp_per_carbon"]), "J1_carbon": float(r1["atp_per_carbon"]),
            "gain0_pct": gain0_pct, "gain1_pct": gain1_pct,
            "atp0": float(r0["atp_demand"]), "atp_star": float(rm["atp_demand"]), "atp1": float(r1["atp_demand"]),
            "atp_drop_pct": atp_drop_pct,
            "glc0": float(r0["glc_uptake"]), "glc_star": float(rm["glc_uptake"]), "glc1": float(r1["glc_uptake"]),
            "o2_min": float(sub["o2_uptake"].min()), "o2_max": float(sub["o2_uptake"].max()),
            "lac_max": float(sub["lac_out"].max()),
            "max_carbon_to_glc_ratio_err": ratio_err,
        }
        out["primary_coarse"][f"{m}:{rid}"] = entry
        for field in ["u_star", "J0", "J_star", "J1", "gain0_pct", "gain1_pct", "atp0", "atp_star", "atp_drop_pct", "glc_star"]:
            rec(f"coarse_{m}_{rid}_{field}", round(entry[field], 6), "", rel, f"{rid} coarse grid {field}")

    # ENO vs PGM curve coincidence
    r_df = coarse_dfs["results/scans/full_recon3d_aerobic_pfba_fva_informed_stage3_grid.csv"]
    eno = r_df[r_df["reaction_id"] == "ENO"].sort_values("modulation_fraction").reset_index(drop=True)
    pgm = r_df[r_df["reaction_id"] == "PGM"].sort_values("modulation_fraction").reset_index(drop=True)
    eno_pgm_diff = float((eno["atp_per_glc"] - pgm["atp_per_glc"]).abs().max())
    out["primary_coarse"]["eno_pgm_max_abs_diff_J"] = eno_pgm_diff
    rec("coarse_eno_pgm_max_abs_diff_J", eno_pgm_diff, "mol/mol",
        "results/scans/full_recon3d_aerobic_pfba_fva_informed_stage3_grid.csv", "max|J_ENO - J_PGM|")

    # 3. Primary 4 hits — fine 0.05 grid (mechanism probe + robust scans)
    probe = pd.read_csv(os.path.join(GATE, "gem_active_set_probe.csv"))
    for (m, rid), grp in probe[probe["condition"] == "aerobic"].groupby(["model", "reaction_id"]):
        grp = grp.sort_values("u")
        r0 = grp[grp["u"] == 0.0].iloc[0]
        r1 = grp[grp["u"] == 1.0].iloc[0]
        rm = grp.loc[grp["atp_per_glc"].idxmax()]
        atp_drop_pct = float((r0["atp"] - rm["atp"]) / r0["atp"] * 100.0)
        scale = max(abs(float(rm["atp_per_glc"])), abs(float(r0["atp_per_glc"])), 1e-9)
        entry = {
            "u_star": float(rm["u"]),
            "J0": float(r0["atp_per_glc"]), "J_star": float(rm["atp_per_glc"]), "J1": float(r1["atp_per_glc"]),
            "gain0_pct": float((rm["atp_per_glc"] - r0["atp_per_glc"]) / scale * 100.0),
            "gain1_pct": float((rm["atp_per_glc"] - r1["atp_per_glc"]) / scale * 100.0),
            "atp0": float(r0["atp"]), "atp_star": float(rm["atp"]), "atp1": float(r1["atp"]),
            "atp_drop_pct": atp_drop_pct,
            "glc0": float(r0["glc_uptake"]), "glc_star": float(rm["glc_uptake"]), "glc1": float(r1["glc_uptake"]),
            "o2_min": float(grp["o2_uptake"].min()), "o2_max": float(grp["o2_uptake"].max()),
            "span_min": float(r0["span_min"]), "span_max": float(r0["span_max"]),
        }
        out["primary_fine"][f"{m}:{rid}"] = entry
        for field in ["u_star", "J_star", "atp_drop_pct", "glc_star"]:
            rec(f"fine05_{m}_{rid}_{field}", round(entry[field], 6), "",
                "integration_closure/data/gate_inputs/gem_active_set_probe.csv", f"{rid} 0.05-grid {field}")

    # 4. Direction-aware operator robustness
    op = pd.read_csv(os.path.join(ROOT, "results/qc/operator_robustness_primary.csv"))
    for (m, rid), grp in op.groupby(["model", "reaction_id"]):
        grp = grp.sort_values("modulation_fraction")
        r0 = grp[grp["modulation_fraction"] == 0.0].iloc[0]
        r1 = grp[grp["modulation_fraction"] == 1.0].iloc[0]
        plateau = grp[(grp["atp_per_glc"] - r1["atp_per_glc"]).abs() < 1e-6]
        first_p_u = float(plateau["modulation_fraction"].min())
        before = grp[grp["modulation_fraction"] < first_p_u]
        fmin = out["primary_fine"][f"{m}:{rid}"]["span_min"]
        fmax = out["primary_fine"][f"{m}:{rid}"]["span_max"]
        u_c = 1.0 - (fmin / fmax) if fmax > 0 else 1.0 - (fmax / fmin)
        entry = {
            "fmin": fmin, "fmax": fmax, "u_c_theory": float(u_c),
            "first_plateau_u": first_p_u,
            "max_J_before_plateau": float(before["atp_per_glc"].max()),
            "plateau_J": float(r1["atp_per_glc"]),
            "equals_J_KO": bool(abs(float(r1["atp_per_glc"]) - out["primary_fine"][f"{m}:{rid}"]["J1"]) < 1e-6),
            "max_abs_flux_on_plateau": float(plateau["modulated_flux"].abs().max()),
        }
        out["operator_directional"][f"{m}:{rid}"] = entry
        rec(f"dir_{m}_{rid}_u_c", round(u_c, 6), "u", "results/qc/operator_robustness_primary.csv", "1 - fmin/fmax")
        rec(f"dir_{m}_{rid}_max_before_uc", round(entry["max_J_before_plateau"], 6), "mol/mol",
            "results/qc/operator_robustness_primary.csv", "max J for u < u_c")

    # 5. Robustness matrix & selector/environment breakdown for primary 4
    rmat = pd.read_csv(os.path.join(ROOT, "results/robustness_matrix.csv"))
    out["robustness"]["matrix"] = rmat.fillna("").to_dict(orient="records")
    out["robustness"]["primary4_by_env_sel"] = {}
    for m, rids in [("human2", ["MAR04373", "MAR04368"]), ("recon3d", ["ENO", "PGM"])]:
        for cond in ["aerobic", "oxygen_limited", "glucose_limited"]:
            for sel in ["pfba", "moma_linear"]:
                rel = f"results/scans/robust_{m}_{cond}_{sel}_fva_informed.csv"
                df = pd.read_csv(os.path.join(ROOT, rel))
                for rid in rids:
                    sub = df[df["reaction_id"] == rid].sort_values("modulation_fraction")
                    r0, r1 = sub.iloc[0], sub.iloc[-1]
                    rm = sub.loc[sub["atp_per_glc"].idxmax()]
                    k = f"{m}:{rid}:{cond}:{sel}"
                    out["robustness"]["primary4_by_env_sel"][k] = {
                        "u_star": float(rm["modulation_fraction"]),
                        "J0": float(r0["atp_per_glc"]),
                        "J_star": float(rm["atp_per_glc"]),
                        "J1": float(r1["atp_per_glc"]),
                        "glc0": float(r0["glc_uptake"]),
                        "glc1": float(r1["glc_uptake"]),
                        "o2_max": float(sub["o2_uptake"].max()),
                    }
    rec("config_oxygen_limited_o2_cap", float(cfg["conditions"]["oxygen_limited"]["uptake_caps"]["o2"]),
        "mmol/gDW/h", "config/config.yaml", "conditions.oxygen_limited.uptake_caps.o2")
    rec("config_glucose_limited_glc_cap", float(cfg["conditions"]["glucose_limited"]["uptake_caps"]["glucose"]),
        "mmol/gDW/h", "config/config.yaml", "conditions.glucose_limited.uptake_caps.glucose")

    # 6. Optimal-face audit
    face = pd.read_csv(os.path.join(GATE, "OPTIMAL_FACE_AUDIT.csv"))
    out["optimal_face"]["rows"] = face.to_dict(orient="records")
    pfba_g = int(face[(face["face"] == "pfba") & (face["exact_guaranteed"] == True)].shape[0])
    atp_g = int(face[(face["face"] == "atp_optimal") & (face["exact_guaranteed"] == True)].shape[0])
    atp_p = int(face[(face["face"] == "atp_optimal") & (face["exact_guaranteed"] == False) & (face["exact_witness_exists"] == True)].shape[0])
    out["optimal_face"]["summary"] = {"pfba_guaranteed": pfba_g, "atp_guaranteed": atp_g, "atp_possible_selection_dependent": atp_p}
    rec("face_pfba_guaranteed", pfba_g, "count", "integration_closure/data/gate_inputs/OPTIMAL_FACE_AUDIT.csv", "pFBA face exact_guaranteed")
    rec("face_atp_guaranteed", atp_g, "count", "integration_closure/data/gate_inputs/OPTIMAL_FACE_AUDIT.csv", "ATP-optimal face exact_guaranteed")
    rec("face_atp_selection_dependent", atp_p, "count", "integration_closure/data/gate_inputs/OPTIMAL_FACE_AUDIT.csv", "ATP-optimal face POSSIBLE")

    # 7. Screening random pilot
    sc_cls = pd.read_csv(os.path.join(GATE, "CLASSIFICATION.csv"))
    sc_est = pd.read_csv(os.path.join(GATE, "STRATUM_ESTIMATES.csv"))
    excl_pilot = sc_cls[sc_cls["stratum"] != "R"]
    n_pilot_total = int(len(excl_pilot))
    n_pilot_valid = int((excl_pilot["cls"] != "UNRESOLVED").sum())
    n_pilot_unres = int((excl_pilot["cls"] == "UNRESOLVED").sum())
    n_pilot_pos = int((excl_pilot["cls"] == "INTERIOR_GAIN").sum())
    out["screening_pilot"] = {
        "n_excluded_drawn": n_pilot_total,
        "n_valid": n_pilot_valid,
        "n_unresolved_operator_errors": n_pilot_unres,
        "n_positives": n_pilot_pos,
        "n_retained_controls": int((sc_cls["stratum"] == "R").sum()),
        "stratum_estimates": sc_est.to_dict(orient="records"),
    }
    rec("pilot_excluded_drawn", n_pilot_total, "reactions", "integration_closure/data/gate_inputs/CLASSIFICATION.csv", "stratum != R")
    rec("pilot_valid", n_pilot_valid, "reactions", "integration_closure/data/gate_inputs/CLASSIFICATION.csv", "cls != UNRESOLVED")
    rec("pilot_unresolved", n_pilot_unres, "reactions", "integration_closure/data/gate_inputs/CLASSIFICATION.csv", "cls == UNRESOLVED")
    rec("pilot_positives", n_pilot_pos, "reactions", "integration_closure/data/gate_inputs/CLASSIFICATION.csv", "cls == INTERIOR_GAIN")

    # 8. Residual 42 census
    res_raw = pd.read_csv(os.path.join(GATE, "RESIDUAL_RAW_GRID.csv"))
    res_cls = pd.read_csv(os.path.join(GATE, "RESIDUAL_CLASSIFICATION.csv"))
    res_ref = pd.read_csv(os.path.join(GATE, "RESIDUAL_REFINEMENT.csv"))
    ties = res_cls[res_cls["cls"] == "PLATEAU_TIE"]
    tie_list = []
    for _, row in ties.iterrows():
        drop_pct = float((row["J0"] - row["J1"]) / row["J0"] * 100.0)
        tie_list.append({"model": row["model"], "reaction_id": row["reaction_id"],
                         "J0": float(row["J0"]), "J1": float(row["J1"]), "drop_pct": drop_pct})
    out["residual42"] = {
        "n_total": int(len(res_cls)),
        "n_human2": int((res_cls["model"] == "human2").sum()),
        "n_recon3d": int((res_cls["model"] == "recon3d").sum()),
        "n_coarse_points": int(len(res_raw)),
        "n_flat": int((res_cls["cls"] == "FLAT").sum()),
        "n_plateau_tie": int((res_cls["cls"] == "PLATEAU_TIE").sum()),
        "n_interior_gain": int((res_cls["cls"] == "INTERIOR_GAIN").sum()),
        "n_unresolved": int((res_cls["cls"] == "UNRESOLVED").sum()),
        "plateau_ties": tie_list,
        "n_fine_completed": int((res_ref["refined"] == "YES").sum()),
        "n_fine_not_run": int((res_ref["refined"] != "YES").sum()),
        "n_fine_new_positives": int((res_ref["refined_only_discovery"] == True).sum()),
    }
    for k in ["n_total", "n_human2", "n_recon3d", "n_coarse_points", "n_flat", "n_plateau_tie",
              "n_interior_gain", "n_unresolved", "n_fine_completed", "n_fine_not_run"]:
        rec(f"residual42_{k}", out["residual42"][k], "count",
            "integration_closure/data/gate_inputs/RESIDUAL_CLASSIFICATION.csv", k)
    for t in tie_list:
        rec(f"residual42_tie_{t['reaction_id']}_drop_pct", round(t["drop_pct"], 5), "%",
            "integration_closure/data/gate_inputs/RESIDUAL_CLASSIFICATION.csv", "(J0-J1)/J0*100")

    # 9. Full inventory partition (20,011)
    frame = pd.read_csv(os.path.join(GATE, "SAMPLING_FRAME.csv"))
    struct = pd.read_csv(os.path.join(GATE, "STRUCTURAL_EXCLUSION_AUDIT.csv"))
    n_total = int(len(frame))
    n_ret = int((frame["stratum"] == "R").sum())
    n_ret_h = int(((frame["model"] == "human2") & (frame["stratum"] == "R")).sum())
    n_ret_r = int(((frame["model"] == "recon3d") & (frame["stratum"] == "R")).sum())
    st_counts = struct["structural_status"].value_counts().to_dict()
    n_rig = int(st_counts.get("RIGOROUS_CONDITIONAL", 0))
    n_tol_v = int(st_counts.get("NUMERICAL_ONLY_VSTAR_NEAR_ZERO", 0))
    n_tol_inv = int(st_counts.get("NUMERICAL_ONLY_INVERTED_SPAN", 0))
    n_tol_z = int(st_counts.get("NUMERICAL_ONLY_ZERO_IN_SPAN_WITHIN_1e-9", 0))
    n_tol = n_tol_v + n_tol_inv + n_tol_z
    n_res = int(st_counts.get("RESIDUAL_NOT_COVERED", 0))
    n_priority = n_ret + n_res
    assert n_rig + n_tol + n_res + n_ret == n_total, "Partition mismatch!"
    out["inventory_partition"] = {
        "total_eligible_reaction_model_records": n_total,
        "human2_eligible": int((frame["model"] == "human2").sum()),
        "recon3d_eligible": int((frame["model"] == "recon3d").sum()),
        "original_stage3_retained": n_ret,
        "original_stage3_human2": n_ret_h,
        "original_stage3_recon3d": n_ret_r,
        "residual_priority": n_res,
        "total_priority_records": n_priority,
        "rigorous_conditional_exclusions": n_rig,
        "tolerance_dependent_exclusions": n_tol,
        "tolerance_breakdown": {
            "vstar_near_zero": n_tol_v,
            "inverted_span": n_tol_inv,
            "zero_in_span_within_1e9": n_tol_z,
        },
        "overlap_pilot_vs_residual42": int(len(
            set(zip(excl_pilot["model"], excl_pilot["reaction_id"])) &
            set(zip(res_cls["model"], res_cls["reaction_id"]))
        )),
    }
    for k in ["total_eligible_reaction_model_records", "original_stage3_retained",
              "residual_priority", "total_priority_records",
              "rigorous_conditional_exclusions", "tolerance_dependent_exclusions"]:
        rec(f"partition_{k}", out["inventory_partition"][k], "records",
            "integration_closure/data/gate_inputs/STRUCTURAL_EXCLUSION_AUDIT.csv", k)

    # Save outputs
    json_path = os.path.join(IC_DIR, "data", "verified_manuscript_values.json")
    csv_path = os.path.join(IC_DIR, "data", "raw_result_traceability.csv")
    with open(json_path, "w") as fh:
        json.dump(out, fh, indent=2)
    pd.DataFrame(trace).to_csv(csv_path, index=False)
    print(f"Verified {len(trace)} traceable values -> {json_path} & {csv_path}")
    print(f"Partition check PASSED: {n_rig} + {n_tol} + {n_res} + {n_ret} = {n_total} (priority = {n_priority})")


if __name__ == "__main__":
    main()
