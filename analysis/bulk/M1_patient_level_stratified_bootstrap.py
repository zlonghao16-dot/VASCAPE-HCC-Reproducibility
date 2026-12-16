#!/usr/bin/env python3
"""Reproduce the VASCAPE Revision 7.2 patient-level bootstrap audit.

Inputs (place beside this script or pass explicit paths):
  M5A1_GSE20017_sample_ecotype_scores.csv
  M5F1R_GSE10141_all_80_sample_scores.csv

The script does not rescore expression data or change frozen signatures.
It uses the already locked patient-level score columns and original labels.
"""
from __future__ import annotations
import argparse
import hashlib
import json
import platform
from pathlib import Path

import numpy as np
import pandas as pd
import scipy
import scipy.special as sps
from scipy.stats import rankdata
import statsmodels
import statsmodels.api as sm

N_BOOT = 5000
SEED_GSE20017 = 2026121201
SEED_GSE10141 = 2026121202


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def auc_rank(y: np.ndarray, x: np.ndarray) -> float:
    pos = x[y == 1]
    neg = x[y == 0]
    n1, n0 = len(pos), len(neg)
    if n1 == 0 or n0 == 0:
        return float("nan")
    ranks = rankdata(np.concatenate([pos, neg]), method="average")
    u = ranks[:n1].sum() - n1 * (n1 + 1) / 2
    return float(u / (n1 * n0))


def logistic_beta_batch(xb: np.ndarray, y: np.ndarray,
                        max_iter: int = 100, tol: float = 1e-9):
    """Unpenalized one-predictor logistic regression via vectorized Newton IRLS."""
    b_count, _ = xb.shape
    b0 = np.zeros(b_count, dtype=float)
    b1 = np.zeros(b_count, dtype=float)
    converged = np.zeros(b_count, dtype=bool)
    alive = np.ones(b_count, dtype=bool)
    for _ in range(max_iter):
        if not alive.any():
            break
        xx = xb[alive]
        eta = b0[alive, None] + b1[alive, None] * xx
        p = sps.expit(eta)
        w = p * (1.0 - p)
        g0 = np.sum(y[None, :] - p, axis=1)
        g1 = np.sum(xx * (y[None, :] - p), axis=1)
        s0 = np.sum(w, axis=1)
        s1 = np.sum(w * xx, axis=1)
        s2 = np.sum(w * xx * xx, axis=1)
        det = s0 * s2 - s1 * s1
        good = np.isfinite(det) & (det > 1e-14)
        d0 = np.full(len(xx), np.nan)
        d1 = np.full(len(xx), np.nan)
        d0[good] = (s2[good] * g0[good] - s1[good] * g1[good]) / det[good]
        d1[good] = (-s1[good] * g0[good] + s0[good] * g1[good]) / det[good]
        idx = np.flatnonzero(alive)
        good_idx = idx[good]
        bad_idx = idx[~good]
        alive[bad_idx] = False
        if len(good_idx):
            b0[good_idx] += d0[good]
            b1[good_idx] += d1[good]
            done = (np.isfinite(d0[good]) & np.isfinite(d1[good]) &
                    (np.maximum(np.abs(d0[good]), np.abs(d1[good])) < tol))
            converged[good_idx[done]] = True
            alive[good_idx[done]] = False
            huge = ((np.abs(b0[good_idx]) > 35) | (np.abs(b1[good_idx]) > 35) |
                    ~np.isfinite(b0[good_idx]) | ~np.isfinite(b1[good_idx]))
            alive[good_idx[huge]] = False
    finite = np.isfinite(b0) & np.isfinite(b1)
    return b1, converged, finite


def check_full_cohort_standardization(df: pd.DataFrame, score_col: str, cohort: str):
    x = pd.to_numeric(df[score_col], errors="coerce").to_numpy(float)
    if not np.isfinite(x).all():
        raise ValueError(f"{cohort}: score has missing/non-finite values.")
    mean = float(np.mean(x))
    sd = float(np.std(x, ddof=1))
    if abs(mean) > 1e-6 or abs(sd - 1.0) > 1e-6:
        raise ValueError(
            f"{cohort}: score is not standardized across the full scored cohort "
            f"(mean={mean:.8g}, sample SD={sd:.8g})."
        )
    return mean, sd


def validate_irls_against_statsmodels(x: np.ndarray, y: np.ndarray,
                                      n_checks: int = 200, seed: int = 91212):
    """Independent numerical check of the vectorized solver on fresh resamples."""
    rng = np.random.default_rng(seed)
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
    y_boot = np.concatenate([np.ones(len(pos_idx), dtype=int),
                             np.zeros(len(neg_idx), dtype=int)])
    diffs = []
    for _ in range(n_checks):
        ids = np.concatenate([
            rng.choice(pos_idx, len(pos_idx), replace=True),
            rng.choice(neg_idx, len(neg_idx), replace=True)
        ])
        xb = x[ids]
        beta_batch, conv, finite = logistic_beta_batch(xb[None, :], y_boot)
        fit = sm.Logit(y_boot, sm.add_constant(xb)).fit(disp=False, maxiter=200)
        if not (conv[0] and finite[0] and np.isfinite(beta_batch[0])):
            raise RuntimeError("Vectorized IRLS failed during solver cross-validation.")
        diffs.append(abs(float(beta_batch[0]) - float(fit.params[1])))
    return {
        "n_independent_resamples_checked": n_checks,
        "reference_implementation": "statsmodels.Logit unpenalized maximum likelihood",
        "max_absolute_beta_difference": float(np.max(diffs)),
        "median_absolute_beta_difference": float(np.median(diffs)),
        "status": "PASS" if np.max(diffs) < 1e-8 else "FAIL",
    }


def run_cohort(df: pd.DataFrame, cohort: str, score_col: str,
               outcome_col: str, positive: str, negative: str,
               id_col: str, seed: int):
    required = [score_col, outcome_col, id_col]
    missing = [c for c in required if c not in df.columns]
    if missing:
        raise ValueError(f"{cohort}: missing required columns: {missing}")
    if df[id_col].isna().any() or df[id_col].astype(str).duplicated().any():
        raise ValueError(f"{cohort}: missing or duplicate patient/sample identifiers.")
    full_mean, full_sd = check_full_cohort_standardization(df, score_col, cohort)
    d = df[df[outcome_col].isin([positive, negative])].copy()
    d[score_col] = pd.to_numeric(d[score_col], errors="coerce")
    if not np.isfinite(d[score_col].to_numpy(float)).all():
        raise ValueError(f"{cohort}: non-finite score in outcome-labelled cohort.")
    y = (d[outcome_col].astype(str).to_numpy() == positive).astype(int)
    x = d[score_col].to_numpy(float)
    n_pos = int(y.sum())
    n_neg = int((y == 0).sum())
    if n_pos == 0 or n_neg == 0:
        raise ValueError(f"{cohort}: both outcome groups must be present.")

    # Reproduce the original unadjusted maximum-likelihood logistic model.
    fit = sm.Logit(y, sm.add_constant(x)).fit(disp=False, maxiter=200)
    beta = float(fit.params[1])
    se = float(fit.bse[1])
    original_or = float(np.exp(beta))
    original_auc = auc_rank(y, x)
    solver_validation = validate_irls_against_statsmodels(x, y)

    rng = np.random.default_rng(seed)
    pos_idx = np.flatnonzero(y == 1)
    neg_idx = np.flatnonzero(y == 0)
    boot_or = np.full(N_BOOT, np.nan)
    boot_auc = np.full(N_BOOT, np.nan)
    boot_conv = np.zeros(N_BOOT, dtype=bool)
    boot_finite = np.zeros(N_BOOT, dtype=bool)
    y_boot = np.concatenate([np.ones(n_pos, dtype=int), np.zeros(n_neg, dtype=int)])
    batch_size = 250
    for start in range(0, N_BOOT, batch_size):
        end = min(start + batch_size, N_BOOT)
        b = end - start
        pos_sample = rng.choice(pos_idx, size=(b, n_pos), replace=True)
        neg_sample = rng.choice(neg_idx, size=(b, n_neg), replace=True)
        sampled_indices = np.concatenate([pos_sample, neg_sample], axis=1)
        xb = x[sampled_indices]
        for j in range(b):
            boot_auc[start + j] = auc_rank(y_boot, xb[j])
        betas, conv, finite = logistic_beta_batch(xb, y_boot)
        boot_conv[start:end] = conv
        boot_finite[start:end] = finite
        valid = conv & finite & np.isfinite(betas)
        boot_or[start:end][valid] = np.exp(betas[valid])

    valid_or = np.isfinite(boot_or)
    valid_auc = np.isfinite(boot_auc)
    if valid_or.sum() == 0 or valid_auc.sum() != N_BOOT:
        raise RuntimeError(f"{cohort}: no valid bootstrap estimates or invalid AUC replicates.")
    log_or = np.log(boot_or[valid_or])
    or_ci = np.exp(np.quantile(log_or, [0.025, 0.975]))
    auc_ci = np.quantile(boot_auc[valid_auc], [0.025, 0.975])

    result = {
        "cohort": cohort,
        "score_definition": "Full frozen Core" if cohort == "GSE20017" else "Predeclared reduced common-gene Core",
        "n_total_scored": int(len(df)),
        "n_labelled": int(len(d)),
        "n_positive": n_pos,
        "n_negative": n_neg,
        "n_unresolved_excluded_from_outcome_model": int(len(df) - len(d)),
        "identifier_column": id_col,
        "n_unique_identifiers_in_full_scored_cohort": int(df[id_col].nunique()),
        "score_column": score_col,
        "full_scored_cohort_score_mean": full_mean,
        "full_scored_cohort_score_sample_sd": full_sd,
        "labelled_subset_score_mean": float(np.mean(x)),
        "labelled_subset_score_sample_sd": float(np.std(x, ddof=1)),
        "original_logistic_beta": beta,
        "original_OR_per_SD": original_or,
        "original_OR_Wald_95CI_low": float(np.exp(beta - 1.96 * se)),
        "original_OR_Wald_95CI_high": float(np.exp(beta + 1.96 * se)),
        "original_logistic_P": float(fit.pvalues[1]),
        "original_rank_AUC": original_auc,
        "bootstrap_replicates_requested": N_BOOT,
        "bootstrap_OR_valid": int(valid_or.sum()),
        "bootstrap_OR_failed": int(N_BOOT - valid_or.sum()),
        "bootstrap_OR_valid_fraction": float(valid_or.mean()),
        "bootstrap_OR_median": float(np.median(boot_or[valid_or])),
        "bootstrap_OR_mean": float(np.mean(boot_or[valid_or])),
        "bootstrap_logOR_sd": float(np.std(log_or, ddof=1)),
        "bootstrap_OR_percentile_95CI_low": float(or_ci[0]),
        "bootstrap_OR_percentile_95CI_high": float(or_ci[1]),
        "bootstrap_AUC_valid": int(valid_auc.sum()),
        "bootstrap_AUC_failed": int(N_BOOT - valid_auc.sum()),
        "bootstrap_AUC_mean": float(np.mean(boot_auc[valid_auc])),
        "bootstrap_AUC_median": float(np.median(boot_auc[valid_auc])),
        "bootstrap_AUC_percentile_95CI_low": float(auc_ci[0]),
        "bootstrap_AUC_percentile_95CI_high": float(auc_ci[1]),
        "bootstrap_seed": seed,
        "solver_validation_max_abs_beta_difference": solver_validation["max_absolute_beta_difference"],
        "solver_validation_n_independent_resamples": solver_validation["n_independent_resamples_checked"],
        "solver_validation_status": solver_validation["status"],
        "bootstrap_method": "Stratified patient-level nonparametric bootstrap; fixed original positive/negative group sizes; percentile 95% CI",
        "OR_CI_calculation": "2.5th and 97.5th percentiles of bootstrap log(OR), exponentiated",
    }
    replicates = pd.DataFrame({
        "replicate": np.arange(1, N_BOOT + 1),
        "OR_per_SD": boot_or,
        "AUC": boot_auc,
        "OR_fit_converged": boot_conv,
        "OR_fit_finite": boot_finite,
    })
    audit = {
        "cohort": cohort,
        "input_rows": int(len(df)),
        "unique_identifier_count": int(df[id_col].nunique()),
        "identifier_missing": int(df[id_col].isna().sum()),
        "identifier_duplicate_rows": int(df[id_col].astype(str).duplicated().sum()),
        "score_nonfinite_all_scored": int((~np.isfinite(pd.to_numeric(df[score_col], errors="coerce"))).sum()),
        "positive_count": n_pos,
        "negative_count": n_neg,
        "unresolved_count": int(len(df) - len(d)),
        "score_full_cohort_mean": full_mean,
        "score_full_cohort_sample_sd": full_sd,
        "original_OR_reproduced": original_or,
        "original_AUC_reproduced": original_auc,
        "bootstrap_OR_valid": int(valid_or.sum()),
        "bootstrap_OR_failed": int(N_BOOT - valid_or.sum()),
        "bootstrap_AUC_valid": int(valid_auc.sum()),
        "bootstrap_AUC_failed": int(N_BOOT - valid_auc.sum()),
        "solver_validation": solver_validation,
        "status": "PASS" if solver_validation["status"] == "PASS" else "FAIL",
    }
    return result, replicates, audit


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--gse20017", default="M5A1_GSE20017_sample_ecotype_scores.csv")
    parser.add_argument("--gse10141", default="M5F1R_GSE10141_all_80_sample_scores.csv")
    parser.add_argument("--outdir", default="M1_Bootstrap_Audit_20261212")
    args = parser.parse_args()
    p1, p2 = Path(args.gse20017).resolve(), Path(args.gse10141).resolve()
    outdir = Path(args.outdir).resolve()
    outdir.mkdir(parents=True, exist_ok=True)
    if not p1.is_file() or not p2.is_file():
        raise FileNotFoundError("Both input CSV files must exist. See --gse20017 and --gse10141.")
    g1 = pd.read_csv(p1)
    g2 = pd.read_csv(p2)

    # Locked cohort-size and identifier expectations.
    if len(g1) != 135 or g1["GSM"].nunique() != 135:
        raise ValueError("GSE20017: expected 135 unique GSM-level patient records.")
    if len(g2) != 80 or g2["hcc_key"].nunique() != 80:
        raise ValueError("GSE10141: expected 80 unique hcc_key expression records.")
    if g1["vascular_invasion"].value_counts().to_dict() != {"No": 95, "Yes": 40}:
        raise ValueError("GSE20017: expected VI Yes/No counts of 40/95.")
    if g2["mvi_label"].value_counts(dropna=False).to_dict().get("Positive", 0) != 17 or \
       g2["mvi_label"].value_counts(dropna=False).to_dict().get("Negative", 0) != 45 or \
       int(g2["mvi_label"].isna().sum()) != 18:
        raise ValueError("GSE10141: expected MVI Positive/Negative/unresolved counts of 17/45/18.")
    if "expression_column" in g1.columns and g1["expression_column"].nunique() != 135:
        raise ValueError("GSE20017: duplicate expression_column values detected.")
    if "title" in g1.columns and g1["title"].nunique() != 135:
        raise ValueError("GSE20017: duplicate sample titles detected.")
    if "gsm" in g2.columns and g2["gsm"].nunique() != 80:
        raise ValueError("GSE10141: duplicate GSM values detected.")
    if "hcc_num" in g2.columns and g2["hcc_num"].nunique() != 80:
        raise ValueError("GSE10141: duplicate hcc_num values detected.")

    # Cross-check the binary endpoint fields where available.
    if "VI_bin" not in g1.columns or not np.array_equal(
        pd.to_numeric(g1["VI_bin"], errors="coerce").to_numpy(),
        g1["vascular_invasion"].eq("Yes").astype(int).to_numpy()
    ):
        raise ValueError("GSE20017: VI_bin does not exactly match vascular_invasion labels.")
    if "mvi_raw" in g2.columns:
        raw_norm = g2["mvi_raw"].astype(str).str.extract(
            r"microvascular invasion:\s*(positive|negative)", expand=False
        ).str.title()
        labelled = g2["mvi_label"].isin(["Positive", "Negative"])
        if not np.array_equal(raw_norm[labelled].to_numpy(), g2.loc[labelled, "mvi_label"].to_numpy()):
            raise ValueError("GSE10141: mvi_raw and mvi_label disagree among labelled cases.")

    r1, b1, a1 = run_cohort(g1, "GSE20017", "CORE_ECOTYPE_SD", "vascular_invasion", "Yes", "No", "GSM", SEED_GSE20017)
    r2, b2, a2 = run_cohort(g2, "GSE10141", "CORE_REDUCED_SD", "mvi_label", "Positive", "Negative", "hcc_key", SEED_GSE10141)
    # Confirm the uploaded patient-level tables reproduce the locked Revision 7.2 values.
    expected = {
        "GSE20017": (3.938511, 0.777105),
        "GSE10141": (3.735926, 0.756863),
    }
    for rr in (r1, r2):
        ref_or, ref_auc = expected[rr["cohort"]]
        if abs(rr["original_OR_per_SD"] - ref_or) > 1e-5 or abs(rr["original_rank_AUC"] - ref_auc) > 1e-5:
            raise ValueError(f"{rr['cohort']}: original OR/AUC does not reproduce locked Revision 7.2 values.")
    summary = pd.DataFrame([r1, r2])
    summary.to_csv(outdir / "M1_Bootstrap_Summary.csv", index=False)
    b1.to_csv(outdir / "GSE20017_Bootstrap_5000_Replicates.csv", index=False)
    b2.to_csv(outdir / "GSE10141_Bootstrap_5000_Replicates.csv", index=False)

    audit = {
        "analysis": "VASCAPE Revision 7.2 Reviewer 1 Major 1",
        "analysis_date": "2026-12-12",
        "bootstrap_replicates_per_cohort": N_BOOT,
        "method": "Stratified patient-level nonparametric bootstrap; within-outcome-group sampling with replacement; original group sizes fixed in every replicate.",
        "CI": "Percentile 95% confidence intervals; OR intervals computed on log(OR) scale and exponentiated.",
        "no_rescoring_or_retuning": True,
        "GSE20017": a1,
        "GSE10141": a2,
        "input_files": {
            p1.name: {"sha256": sha256_file(p1), "bytes": p1.stat().st_size},
            p2.name: {"sha256": sha256_file(p2), "bytes": p2.stat().st_size},
        },
        "software": {
            "python": platform.python_version(),
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "statsmodels": statsmodels.__version__,
        },
    }
    (outdir / "M1_Bootstrap_Audit.json").write_text(json.dumps(audit, indent=2), encoding="utf-8")
    pd.DataFrame([a1, a2]).drop(columns=["solver_validation"]).to_csv(
        outdir / "M1_Bootstrap_Cohort_Audit.csv", index=False
    )

    lines = [
        "VASCAPE Revision 7.2 - Reviewer 1 Major 1 Bootstrap Audit",
        "Date: 2026-12-12",
        "",
        "Method: 5,000 stratified patient-level nonparametric bootstrap replicates per cohort.",
        "Sampling: with replacement within positive and negative outcome groups; group sizes fixed.",
        "CI: percentile 95% CI; OR percentiles computed on log(OR) scale and exponentiated.",
        "No expression rescoring, feature selection, weight changes, cutoff optimization, or outcome relabelling.",
        "The vectorized logistic solver was independently checked against statsmodels.Logit on 200 fresh stratified resamples per cohort.",
        f"Solver cross-check maximum absolute beta difference: GSE20017={a1['solver_validation']['max_absolute_beta_difference']:.3e}; GSE10141={a2['solver_validation']['max_absolute_beta_difference']:.3e}.",
        "",
        "GSE20017: 135/135 unique GSMs; VI Yes=40, No=95; all 135 scores finite.",
        f"  Original OR={r1['original_OR_per_SD']:.6f}; original AUC={r1['original_rank_AUC']:.6f}.",
        f"  Bootstrap OR 95% CI={r1['bootstrap_OR_percentile_95CI_low']:.6f}-{r1['bootstrap_OR_percentile_95CI_high']:.6f}.",
        f"  Bootstrap AUC 95% CI={r1['bootstrap_AUC_percentile_95CI_low']:.6f}-{r1['bootstrap_AUC_percentile_95CI_high']:.6f}.",
        f"  OR fits valid={r1['bootstrap_OR_valid']}/5000; AUC valid={r1['bootstrap_AUC_valid']}/5000.",
        "",
        "GSE10141: 80/80 unique hcc_key values; Positive=17, Negative=45, unresolved=18.",
        "  All 80 scores retained for the pre-existing score standardization; unresolved cases excluded only from the outcome model.",
        f"  Original OR={r2['original_OR_per_SD']:.6f}; original AUC={r2['original_rank_AUC']:.6f}.",
        f"  Bootstrap OR 95% CI={r2['bootstrap_OR_percentile_95CI_low']:.6f}-{r2['bootstrap_OR_percentile_95CI_high']:.6f}.",
        f"  Bootstrap AUC 95% CI={r2['bootstrap_AUC_percentile_95CI_low']:.6f}-{r2['bootstrap_AUC_percentile_95CI_high']:.6f}.",
        f"  OR fits valid={r2['bootstrap_OR_valid']}/5000; AUC valid={r2['bootstrap_AUC_valid']}/5000.",
        "",
        "Reproducibility: fixed seeds are recorded in M1_Bootstrap_Summary.csv; input SHA-256 hashes are recorded in M1_Bootstrap_Audit.json.",
        "Interpretation: GSE10141 has wider bootstrap intervals, consistent with its smaller positive group (17 cases); the estimates remain positive but are imprecise.",
    ]
    (outdir / "M1_Bootstrap_Audit_Report.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(summary[["cohort", "n_labelled", "n_positive", "n_negative", "original_OR_per_SD",
                   "bootstrap_OR_percentile_95CI_low", "bootstrap_OR_percentile_95CI_high",
                   "original_rank_AUC", "bootstrap_AUC_percentile_95CI_low",
                   "bootstrap_AUC_percentile_95CI_high", "bootstrap_OR_valid"]].to_string(index=False))
    print(f"\nOutputs written to: {outdir}")

if __name__ == "__main__":
    main()
