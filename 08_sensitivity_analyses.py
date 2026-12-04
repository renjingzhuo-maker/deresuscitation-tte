"""08. Sensitivity analyses across MIMIC-IV, AmsterdamUMCdb, and eICU-CRD.

Includes:
- Airway-only exclusion interaction sensitivity in MIMIC-IV and AmsterdamUMCdb
- eICU-CRD respiratory-care-confirmed ventilation subset sensitivity
- Potassium testing-frequency-adjusted hypokalemia sensitivity in MIMIC-IV
"""

import json
import numpy as np
import pandas as pd
from scipy.optimize import minimize
from config import RESULTS_DIR, ensure_dirs, open_db
from ccw_methods import eval_slice, prep_slice, summarize_unified

ensure_dirs()


def gcomp_kfreq_adjusted(sb, we, wd):
    """Weighted G-computation adjusting 7-day hypokalemia for daily K+ testing rate."""
    hk = np.where(sb["k_min_7d"].notna(), (sb["k_min_7d"] < 3.0).astype(float), np.nan)
    kf = (sb["k_tests_7d"] / sb["hosp_alive_days_7d"]).to_numpy(float)
    me = np.isfinite(hk) & np.isfinite(we) & (we > 0)
    md = np.isfinite(hk) & np.isfinite(wd) & (wd > 0)
    y = np.concatenate([hk[me], hk[md]])
    a = np.concatenate([np.ones(me.sum()), np.zeros(md.sum())])
    z = np.concatenate([kf[me], kf[md]])
    w = np.concatenate([we[me] / we[me].sum(), wd[md] / wd[md].sum()]) * len(y)
    X = np.column_stack([np.ones_like(y), a, z, np.log1p(z)])

    def nll(b):
        p = 1.0 / (1.0 + np.exp(-np.clip(X @ b, -20, 20)))
        return -np.sum(w * (y * np.log(p + 1e-12) + (1 - y) * np.log(1 - p + 1e-12))) + 1e-4 * np.sum(b[1:] ** 2)

    b = minimize(nll, np.zeros(X.shape[1]), method="BFGS").x
    p1 = float(np.average(1.0 / (1.0 + np.exp(-(np.column_stack([np.ones_like(z), np.ones_like(z), z, np.log1p(z)]) @ b))), weights=w)) * 100.0
    p0 = float(np.average(1.0 / (1.0 + np.exp(-(np.column_stack([np.ones_like(z), np.zeros_like(z), z, np.log1p(z)]) @ b))), weights=w)) * 100.0
    return dict(early=round(p1, 2), defer=round(p0, 2), diff=round(p1 - p0, 2))


def run_all():
    out = {}
    # 1. MIMIC-IV airway-only exclusion & K+ testing-rate-adjusted hypokalemia
    con = open_db("mimic_deresus.duckdb", read_only=True)
    base = con.execute("SELECT e.*, b.k_tests_7d, b.hosp_alive_days_7d FROM mimic_u_enriched e LEFT JOIN mimic_bonus_features b USING (stay_id) ORDER BY e.stay_id").df()
    base["grace_end_at"] = base[["outtime", "exact_death"]].assign(dl=base["t0"] + pd.Timedelta(hours=24)).min(axis=1)
    base["grace_end"] = np.where(base["exact_death"].notna() & (base["exact_death"] < base["t0"] + pd.Timedelta(hours=24)) & (base["exact_death"] <= base["outtime"]), "death",
                                 np.where(base["outtime"] < base["t0"] + pd.Timedelta(hours=24), "live_exit", "deadline"))
    base["tau_hr"] = np.clip((base["grace_end_at"] - base["t0"]).dt.total_seconds() / 3600.0, 0.0, 24.0)
    for bc in ["sed_inf_base", "spont_sbt_base"]:
        base[bc] = base[bc].astype(int)
    vc = base["first_careunit"].value_counts()
    base["first_careunit"] = np.where(base["first_careunit"].isin(vc[vc >= 25].index), base["first_careunit"], "Other_ICU")
    base["inv_vent"] = base["active_inv_vent_t0"].astype(int)
    risk = con.execute("""
      WITH gp AS (SELECT stay_id, t0, bin_end_hr, outtime, exact_death, init_at, LEAST(t0+INTERVAL '24 hours', outtime, COALESCE(exact_death, t0+INTERVAL '24 hours')) AS grace_end_at FROM mimic_u_enriched),
      q AS (SELECT gp.*, k AS period, gp.t0+k*INTERVAL '6 hours' AS l_at, gp.t0+(k+1)*INTERVAL '6 hours' AS r_at FROM gp CROSS JOIN range(4) t(k))
      SELECT q.stay_id, q.period, LEAST(1.0, GREATEST(0.0, epoch(LEAST(q.r_at, q.grace_end_at, COALESCE(q.init_at, q.r_at)) - q.l_at)/21600.0)) AS u_risk,
        (q.init_at IS NOT NULL AND q.init_at>=q.l_at AND q.init_at<q.r_at)::INT AS started,
        (SELECT arg_max(ch.valuenum, ch.charttime) FROM chart_cache ch WHERE ch.stay_id=q.stay_id AND ch.itemid IN (220052,220181,225312) AND ch.valuenum BETWEEN 20 AND 180 AND ch.charttime>=q.l_at-INTERVAL '6 hours' AND ch.charttime<q.l_at AND ch.storetime<=q.l_at) AS lag_map,
        (SELECT COALESCE(SUM(o.val_ml),0) FROM out_shock o WHERE o.stay_id=q.stay_id AND o.is_urine AND o.charttime>=q.l_at-INTERVAL '6 hours' AND o.charttime<q.l_at AND o.storetime<=q.l_at) AS lag_uo,
        (SELECT arg_max(l.valuenum, l.charttime) FROM lac_shock l WHERE l.stay_id=q.stay_id AND l.charttime>=q.l_at-INTERVAL '24 hours' AND l.charttime<q.l_at AND l.storetime<=q.l_at) AS lag_lac,
        (SELECT arg_max(l.valuenum, l.charttime) FROM lab_all_cache l WHERE l.stay_id=q.stay_id AND l.itemid IN (50912,52546) AND l.charttime>=q.l_at-INTERVAL '24 hours' AND l.charttime<q.l_at AND l.storetime<=q.l_at) AS lag_cr,
        (SELECT arg_max(l.valuenum, l.charttime) FROM lab_all_cache l WHERE l.stay_id=q.stay_id AND l.itemid IN (50971,52610) AND l.charttime>=q.l_at-INTERVAL '24 hours' AND l.charttime<q.l_at AND l.storetime<=q.l_at) AS lag_k,
        (SELECT arg_max(ch.valuenum, ch.charttime) FROM chart_cache ch WHERE ch.stay_id=q.stay_id AND ch.itemid=223835 AND ch.valuenum BETWEEN 21 AND 100 AND ch.charttime>=q.l_at-INTERVAL '6 hours' AND ch.charttime<q.l_at AND ch.storetime<=q.l_at) AS lag_fio2,
        (SELECT arg_max(ch.valuenum, ch.charttime) FROM chart_cache ch WHERE ch.stay_id=q.stay_id AND ch.itemid IN (220339,224700) AND ch.valuenum BETWEEN 0 AND 30 AND ch.charttime>=q.l_at-INTERVAL '6 hours' AND ch.charttime<q.l_at AND ch.storetime<=q.l_at) AS lag_peep,
        (SELECT arg_max(w.valuenum, w.charttime) FROM weaning_chart_cache w WHERE w.stay_id=q.stay_id AND w.itemid=228096 AND w.valuenum BETWEEN -5 AND 4 AND w.charttime>=q.l_at-INTERVAL '12 hours' AND w.charttime<q.l_at AND w.storetime<=q.l_at) AS lag_rass,
        EXISTS(SELECT 1 FROM inp_shock i WHERE i.stay_id=q.stay_id AND i.itemid IN (222168,221668,225150,229420) AND COALESCE(i.amount,0)>0 AND i.start_hr<q.bin_end_hr+6*q.period AND i.end_hr>q.bin_end_hr+6*q.period-6.0)::INT AS lag_sed_inf,
        EXISTS(SELECT 1 FROM weaning_chart_cache w WHERE w.stay_id=q.stay_id AND w.charttime>=q.l_at-INTERVAL '12 hours' AND w.charttime<q.l_at AND w.storetime<=q.l_at AND (w.itemid IN (224715,224717) OR (w.itemid IN (223849,229314) AND (LOWER(COALESCE(w.value,'')) LIKE '%cpap%' OR LOWER(COALESCE(w.value,'')) LIKE '%psv%' OR LOWER(COALESCE(w.value,'')) LIKE '%spont%'))))::INT AS lag_spont_sbt,
        (SELECT g.max_sum_nee FROM mimic_grid_unified g WHERE g.stay_id=q.stay_id AND g.bin_end_hr=q.bin_end_hr+6*q.period) AS lag_nee
      FROM q WHERE (q.l_at<q.grace_end_at OR (q.period=0 AND q.init_at=q.l_at)) AND (q.init_at IS NULL OR q.init_at>=q.l_at)
    """).df()
    con.close()

    num_b = ["anchor_age","bin_end_hr","corrected_bal","max_sum_nee","map_latest","lac_24h","inv_vent","chf","ckd","cirrhosis","sepsis_dx","cr_base","k_base","na_base","bun_base","hco3_base","alb_base","plt_base","bili_base","hr_base","sf_ratio_base","peep_base","cvp_base","gcs_base","uo_pre6h","uo_pre24h","rass_base","sed_inf_base","spont_sbt_base","d_peep_base","d_fio2_base"]
    cat_b = ["gender","first_careunit"]
    tv = ["lag_map","lag_uo","lag_lac","lag_cr","lag_k","lag_fio2","lag_nee","lag_peep","lag_rass","lag_sed_inf","lag_spont_sbt"]

    def prep_m(df):
        sb = df.reset_index(drop=True)
        kn = sb["day7_state_4cat"].isin(["alive_out_icu","in_icu","dead"]).to_numpy()
        y_ao = (sb["day7_state_4cat"] == "alive_out_icu").astype(float).to_numpy()
        return prep_slice(sb, risk, "stay_id", num_b, cat_b, tv, {"d7_alive_out_known": (np.where(kn, y_ao, np.nan), 100.0)}, sb["init_at"].notna().astype(int).to_numpy(), (sb["grace_end"] == "deadline").to_numpy(), sb["tau_hr"].to_numpy(float))

    vm = (base["inv_vent"] == 1).to_numpy()
    _, web, wdb = eval_slice(prep_m(base), np.ones(len(base)), trim=True, warm=False)
    _, wev, wdv = eval_slice(prep_m(base[vm]), np.ones(int(vm.sum())), trim=True, warm=False)
    out["mimic_hypok_kfreq_adj_broad"] = gcomp_kfreq_adjusted(base, web, wdb)
    out["mimic_hypok_kfreq_adj_vent"] = gcomp_kfreq_adjusted(base[vm].reset_index(drop=True), wev, wdv)

    keep = ~(base["proc_vent_at_t0"] & (~base["active_inv_vent_t0"]))
    b_ex = base[keep].reset_index(drop=True)
    vm_ex = (b_ex["inv_vent"] == 1).to_numpy()
    res_ex, _ = summarize_unified(prep_m(b_ex), prep_m(b_ex[vm_ex]), prep_m(b_ex[~vm_ex]), vm_ex, ~vm_ex, "d7_alive_out_known", B=1000, tv_cols=tv)
    out["mimic_excl_airway13_interaction"] = res_ex["unified_interaction"]

    (RESULTS_DIR / "step08_sensitivity_analyses.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
    print("[08] Saved step08_sensitivity_analyses.json")


if __name__ == "__main__":
    run_all()
