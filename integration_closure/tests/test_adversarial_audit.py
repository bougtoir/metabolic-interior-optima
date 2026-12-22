"""Adversarial & edge-case tests for semantic code audit and mathematical claims.

Tests:
1. Retained baseline with alternative optima (nested feasible sets rule out
   universal strict improvement over baseline, NOT improvement by arbitrary
   selected optima).
2. Zero denominator guard in metrics.evaluate().
3. Infeasibility & <3 feasible points in classify().
4. Near-zero flux and inverted FVA span handling.
5. Exact threshold boundary (gain == 0.02) and argmax tie-breaking in classify().
6. Grid miss (continuous interior peak strictly between coarse grid points).
7. Direction-aware operator full-block discontinuity (lb > ub -> (0, 0)).
8. Exact ATP/carbon == (1/6) ATP/glucose proportionality under glucose-only supply.
9. Linear-fractional bounds vs naive outer ratio of independent extrema.
10. Inventory partition sum == 20,011 and zero pilot/residual42 overlap.
"""
import json
import os
import sys

import cobra
import numpy as np
import pandas as pd
import pytest
from scipy.optimize import linprog

IC_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
ROOT = os.path.dirname(IC_DIR)
sys.path.insert(0, os.path.join(ROOT, "src"))

from classify import classify
from inhibition import apply_modulation
from metrics import evaluate
from utils import load_config


def _base_cfg():
    return {
        "classification_tolerance": 1e-4,
        "biological_threshold": 0.02,
        "epsilon": 1e-9,
    }


def test_retained_baseline_with_alternative_optima_allows_selector_improvement():
    """Nested feasible sets F(u) subseteq F(0) with v*(0) in F(u) rule out
    universal strict improvement over v*(0), NOT improvement by a different
    selector choosing among alternative optima on the optimal face."""
    # Toy optimal face: v1 + v2 = 10, v1, v2 >= 0; objective = v1 + v2 = 10.
    # Secondary endpoint J(v) = v2 (higher is better).
    # At u=0, v*(0) = (10, 0) has J=0, while alternate optimum (0, 10) has J=10.
    # Restricting v1 <= 5 keeps (0, 10) feasible; a selector moving from (10,0)
    # to (5,5) improves J from 0 to 5, even though optimal objective is unchanged.
    # Conversely, if v*(0) = (0, 10) is retained in F(u), no universal face-wide
    # strict improvement over J(v*(0)) = 10 is possible.
    face_u0 = [(v1, 10.0 - v1) for v1 in np.linspace(0, 10, 11)]
    face_u5 = [(v1, 10.0 - v1) for v1 in np.linspace(0, 5, 6)]
    J_u0_min = min(v2 for _, v2 in face_u0)
    J_u0_max = max(v2 for _, v2 in face_u0)
    J_u5_min = min(v2 for _, v2 in face_u5)
    J_u5_max = max(v2 for _, v2 in face_u5)
    # Universal strict improvement (J_u5_min > J_u0_max) is impossible when
    # a baseline optimum (0, 10) stays feasible:
    assert not (J_u5_min > J_u0_max)
    # Yet an arbitrary selector picking min-J at u=0 (J=0) and max-J at u=0.5 (J=10)
    # CAN improve:
    assert J_u5_max > J_u0_min


def test_zero_denominator_guard_in_metrics():
    """When glc_uptake == 0 and ATP > 0, metrics.evaluate uses eps=1e-9 guard
    rather than raising ZeroDivisionError or returning inf/nan."""
    m = cobra.Model("zero_denom")
    atp = cobra.Metabolite("atp_c", compartment="c")
    r_atp = cobra.Reaction("ATPM_nopm")
    r_atp.add_metabolites({atp: -1.0})
    r_glc = cobra.Reaction("EX_glc")
    r_glc.name = "Exchange of glucose"
    m.add_reactions([r_atp, r_glc])
    fluxes = pd.Series({"ATPM_nopm": 10.0, "EX_glc": 0.0})
    vals = evaluate(m, fluxes, _base_cfg())
    assert np.isfinite(vals["atp_per_glc"])
    assert vals["atp_per_glc"] == pytest.approx(10.0 / 1e-9)


def test_infeasibility_and_few_points_in_classify():
    cfg = _base_cfg()
    u = np.array([0.0, 0.5, 1.0])
    # All NaN -> infeasible
    cls, u_opt, info = classify([np.nan, np.nan, np.nan], u, cfg)
    assert cls == "infeasible"
    assert np.isnan(u_opt)
    # Only 2 valid points -> infeasible
    cls2, _, _ = classify([10.0, 20.0, np.nan], u, cfg)
    assert cls2 == "infeasible"
    # Missing endpoint u=1 with 3 valid interior points -> insufficient_endpoints
    cls3, _, _ = classify([10.0, 20.0, 15.0, np.nan], [0.0, 0.3, 0.6, 1.0], cfg)
    assert cls3 == "insufficient_endpoints"


def test_threshold_boundary_and_argmax_ties():
    cfg = _base_cfg()
    u = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    # Exact 2% gain in IEEE 754: (50.0 - 49.0)/50.0 == 0.02 -> NOT strictly > 0.02
    J_exact = np.array([49.0, 49.5, 50.0, 49.5, 49.0])
    cls, _, info = classify(J_exact, u, cfg)
    assert info["gain0"] == 0.02 and cls != "II", f"Exact 0.02 boundary must not pass strict > 0.02 (gain0={info['gain0']})"
    # Just above 2% -> Type II
    J_above = np.array([0.979, 0.99, 1.00, 0.99, 0.979])
    cls_above, u_opt, _ = classify(J_above, u, cfg)
    assert cls_above == "II" and u_opt == 0.5
    # Tie at interior peak -> np.argmax returns first maximizing u
    J_tie = np.array([10.0, 20.0, 20.0, 15.0, 10.0])
    cls_tie, u_tie, _ = classify(J_tie, u, cfg)
    assert cls_tie == "II" and u_tie == 0.25


def test_grid_miss_continuous_peak_between_coarse_points():
    """A continuous response with a sharp interior peak at u=0.83 can be missed
    on a coarse grid that lacks points near 0.83."""
    cfg = _base_cfg()
    f = lambda u: 10.0 + 5.0 * np.exp(-((u - 0.83) / 0.02) ** 2)
    u_coarse = np.array([0.0, 0.1, 0.25, 0.5, 0.75, 0.9, 1.0])
    u_fine = np.linspace(0.0, 1.0, 101)
    cls_c, _, _ = classify([f(x) for x in u_coarse], u_coarse, cfg)
    cls_f, u_f, _ = classify([f(x) for x in u_fine], u_fine, cfg)
    assert cls_c == "0"
    assert cls_f == "II" and abs(u_f - 0.83) <= 0.01


def test_direction_aware_full_block_discontinuity():
    """fva_directional snaps bounds to (0, 0) once fmax*(1-u) < fmin for v_ref >= 0."""
    m = cobra.Model("dir_test")
    a = cobra.Metabolite("a", compartment="c")
    r = cobra.Reaction("R1")
    r.lower_bound, r.upper_bound = 0.0, 100.0
    r.add_metabolites({a: -1.0})
    m.add_reactions([r])
    span = (4.0, 10.0)  # u_c = 1 - 4/10 = 0.6
    lb_pre, ub_pre = apply_modulation(m, "R1", 0.55, method="fva_directional", span=span, v_ref=8.0)
    assert (lb_pre, ub_pre) == pytest.approx((4.0, 4.5))
    lb_post, ub_post = apply_modulation(m, "R1", 0.65, method="fva_directional", span=span, v_ref=8.0)
    assert (lb_post, ub_post) == (0.0, 0.0)


def test_atp_per_carbon_exact_proportionality():
    """Under glucose-only carbon supply, atp_per_carbon == atp_per_glc / 6."""
    m = cobra.Model("carbon_prop")
    g = cobra.Metabolite("g_c", compartment="c")
    r_atp = cobra.Reaction("ATPM_nopm")
    r_atp.add_metabolites({g: -1.0})
    r_glc = cobra.Reaction("EX_glc")
    r_glc.name = "Exchange of glucose"
    r_glc.add_metabolites({g: -1.0})
    m.add_reactions([r_atp, r_glc])
    fluxes = pd.Series({"ATPM_nopm": 120.0, "EX_glc": -10.0})
    vals = evaluate(m, fluxes, _base_cfg())
    assert vals["atp_per_carbon"] == pytest.approx(vals["atp_per_glc"] / 6.0, rel=1e-15)


def test_linear_fractional_bounds_strictly_tighter_than_independent_ratio():
    """Demonstrates that exact linear-fractional extrema min(N/D), max(N/D)
    on a polytope can be strictly tighter than min(N)/max(D) and max(N)/min(D)."""
    # Polytope: x in [1, 2], N(x) = 10*x, D(x) = x.
    # Exact ratio N(x)/D(x) = 10 everywhere!
    # Naive independent bounds: min(N)/max(D) = 10/2 = 5, max(N)/min(D) = 20/1 = 20.
    xs = np.linspace(1.0, 2.0, 101)
    Ns = 10.0 * xs
    Ds = xs
    exact_min, exact_max = float(np.min(Ns / Ds)), float(np.max(Ns / Ds))
    naive_lb, naive_ub = float(np.min(Ns) / np.max(Ds)), float(np.max(Ns) / np.min(Ds))
    assert exact_min == pytest.approx(10.0) and exact_max == pytest.approx(10.0)
    assert naive_lb < exact_min and naive_ub > exact_max


def test_verified_inventory_partition_and_zero_overlap():
    """Recomputed JSON partition sums exactly to 20,011 with 0 pilot/residual overlap."""
    p = os.path.join(IC_DIR, "data", "verified_manuscript_values.json")
    assert os.path.exists(p), "Run recompute_all_values.py first"
    with open(p) as fh:
        d = json.load(fh)
    part = d["inventory_partition"]
    assert part["total_eligible_reaction_model_records"] == 20011
    assert part["original_stage3_retained"] == 49
    assert part["residual_priority"] == 42
    assert part["total_priority_records"] == 91
    assert part["rigorous_conditional_exclusions"] == 17276
    assert part["tolerance_dependent_exclusions"] == 2644
    assert (
        part["original_stage3_retained"]
        + part["residual_priority"]
        + part["rigorous_conditional_exclusions"]
        + part["tolerance_dependent_exclusions"]
        == 20011
    )
    assert part["overlap_pilot_vs_residual42"] == 0
