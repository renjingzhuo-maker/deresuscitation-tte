"""06. Primary MIMIC-IV v3.1 target trial emulation (unified 1,000-iteration bootstrap).

Estimates early (0-24h uniform random schedule) vs deferred IV loop diuretic effects
across the primary broad cohort and invasive mechanical ventilation strata, including
day-7 recovery, mortality, VFD-28, ICUFD-28, fluid balance fidelity, electrolyte/renal/
hemodynamic safety, potassium testing frequency, once-daily standardized hypokalemia,
and negative control outcomes.
"""

import json
import time
import numpy as np
import pandas as pd
from config import RESULTS_DIR, ensure_dirs, open_db
from ccw_methods import missing_bounds, prep_slice, summarize_unified

ensure_dirs()
t0_wall = time.time()
con = open_db("mimic_deresus.duckdb", read_only=True)
base = con.execute("""
  SELECT e.*, b.icufd_28, b.hosp_alive_days_7d, b.k_tests_7d, b.k_tests_48h,
         b.k_min_7d_1perday, b.nco_new_plt100, b.nco_new_bsi_7d
  FROM mimic_u_enriched e LEFT JOIN mimic_bonus_features b USING (stay_id)
  ORDER BY e.stay_id
""").df()

base["grace_end_at"] = base[["outtime", "exact_death"]].assign(dl=base["t0"] + pd.Timedelta(hours=24)).min(axis=1)
base["grace_end"] = np.where(
    base["exact_death"].notna() & (base["exact_death"] < base["t0"] + pd.Timedelta(hours=24)) & (base["exact_death"] <= base["outtime"]),
    "death",
    np.where(base["outtime"] < base["t0"] + pd.Timedelta(hours=24), "live_exit", "deadline"),
)
base["tau_hr"] = np.clip((base["grace_end_at"] - base["t0"]).dt.total_seconds() / 3600.0, 0.0, 24.0)
base["k_tests_per_day"] = base["k_tests_7d"] / base["hosp_alive_days_7d"]
for bc in ["sed_inf_base", "spont_sbt_base"]:
    base[bc] = base[bc].astype(int)

risk = con.execute("""
  WITH gp AS (
    SELECT stay_id, t0, bin_end_hr, outtime, exact_death, init_at,
           LEAST(t0+INTERVAL '24 hours', outtime, COALESCE(exact_death, t0+INTERVAL '24 hours')) AS grace_end_at
    FROM mimic_u_enriched
  ),
  q AS (SELECT gp.*, k AS period, gp.t0+k*INTERVAL '6 hours' AS l_at, gp.t0+(k+1)*INTERVAL '6 hours' AS r_at FROM gp CROSS JOIN range(4) t(k))
  SELECT q.stay_id, q.period,
    LEAST(1.0, GREATEST(0.0, epoch(LEAST(q.r_at, q.grace_end_at, COALESCE(q.init_at, q.r_at)) - q.l_at)/21600.0)) AS u_risk,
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
    EXISTS(SELECT 1 FROM weaning_chart_cache w WHERE w.stay_id=q.stay_id AND w.charttime>=q.l_at-INTERVAL '12 hours' AND w.charttime<q.l_at AND w.storetime<=q.l_at
           AND (w.itemid IN (224715,224717) OR (w.itemid IN (223849,229314) AND (LOWER(COALESCE(w.value,'')) LIKE '%cpap%' OR LOWER(COALESCE(w.value,'')) LIKE '%psv%' OR LOWER(COALESCE(w.value,'')) LIKE '%spont%'))))::INT AS lag_spont_sbt,
    (SELECT g.max_sum_nee FROM mimic_grid_unified g WHERE g.stay_id=q.stay_id AND g.bin_end_hr=q.bin_end_hr+6*q.period) AS lag_nee
  FROM q WHERE (q.l_at<q.grace_end_at OR (q.period=0 AND q.init_at=q.l_at)) AND (q.init_at IS NULL OR q.init_at>=q.l_at)
""").df()
con.close()

vc = base["first_careunit"].value_counts()
base["first_careunit"] = np.where(base["first_careunit"].isin(vc[vc >= 25].index), base["first_careunit"], "Other_ICU")
base["inv_vent"] = base["active_inv_vent_t0"].astype(int)

num_b = [
    "anchor_age","bin_end_hr","corrected_bal","max_sum_nee","map_latest","lac_24h","inv_vent","chf","ckd","cirrhosis","sepsis_dx",
    "cr_base","k_base","na_base","bun_base","hco3_base","alb_base","plt_base","bili_base","hr_base","sf_ratio_base","peep_base",
    "cvp_base","gcs_base","uo_pre6h","uo_pre24h","rass_base","sed_inf_base","spont_sbt_base","d_peep_base","d_fio2_base",
]
cat_b = ["gender", "first_careunit"]
tv = ["lag_map","lag_uo","lag_lac","lag_cr","lag_k","lag_fio2","lag_nee","lag_peep","lag_rass","lag_sed_inf","lag_spont_sbt"]
t1_cols = ["anchor_age","corrected_bal","bin_end_hr","max_sum_nee","map_latest","lac_24h","cr_base","k_base","sf_ratio_base","peep_base","uo_pre24h","rass_base","sed_inf_base","spont_sbt_base","chf","sepsis_dx"]

def make_Y(sb):
    known = sb["day7_state_4cat"].isin(["alive_out_icu","in_icu","dead"]).to_numpy()
    y_ao = (sb["day7_state_4cat"] == "alive_out_icu").astype(float).to_numpy()
    aki = np.where((sb["cr_base"] > 0) & sb["cr_max_7d"].notna(), ((sb["cr_max_7d"] >= 2.0 * sb["cr_base"]) | (sb["cr_max_7d"] >= 4.0)).astype(float), np.nan)
    hypok = np.where(sb["k_min_7d"].notna(), (sb["k_min_7d"] < 3.0).astype(float), np.nan)
    hypok_1d = np.where(sb["k_min_7d_1perday"].notna(), (sb["k_min_7d_1perday"] < 3.0).astype(float), np.nan)
    Y = {
        "d7_alive_out_known": (np.where(known, y_ao, np.nan), 100.0), "d7_alive_out_all": (y_ao, 100.0),
        "d7_in_icu_all": ((sb["day7_state_4cat"] == "in_icu").astype(float).to_numpy(), 100.0),
        "d7_dead_all": ((sb["day7_state_4cat"] == "dead").astype(float).to_numpy(), 100.0),
        "d7_unknown_all": ((sb["day7_state_4cat"] == "unknown").astype(float).to_numpy(), 100.0),
        "d7_nohospice": (np.where(known, ((sb["day7_state_4cat"] == "alive_out_icu") & (~sb["hospice_d7"])).astype(float), np.nan), 100.0),
        "d28_mort": (sb["dead_28d"].astype(float).to_numpy(), 100.0), "vfd_28": (sb["vfd_28"].to_numpy(float), 1.0),
        "icufd_28": (sb["icufd_28"].to_numpy(float), 1.0), "new_rrt_7d": (sb["new_rrt_7d"].astype(float).to_numpy(), 100.0),
        "aki_prog_7d": (aki, 100.0), "hypok_7d": (hypok, 100.0), "hypok_1perday": (hypok_1d, 100.0),
        "k_tests_7d": (sb["k_tests_7d"].to_numpy(float), 1.0), "k_tests_per_day": (sb["k_tests_per_day"].to_numpy(float), 1.0),
        "rebound_48h": (sb["rebound_48h"].astype(float).to_numpy(), 100.0),
        "net_fb_post24h": (sb["net_fb_post24h"].to_numpy(float), 1.0), "net_fb_post48h": (sb["net_fb_post48h"].to_numpy(float), 1.0),
        "kcl_iv_7d_any": (sb["kcl_iv_7d_any"].astype(float).to_numpy(), 100.0), "kcl_iv_7d_meq": (sb["kcl_iv_7d_meq"].to_numpy(float), 1.0),
        "nco_new_plt100": (sb["nco_new_plt100"].to_numpy(float), 100.0), "nco_new_bsi_7d": (sb["nco_new_bsi_7d"].to_numpy(float), 100.0),
    }
    return Y, known, y_ao

def build_P(df):
    sb = df.reset_index(drop=True)
    Y, kn, yao = make_Y(sb)
    return prep_slice(sb, risk, "stay_id", num_b, cat_b, tv, Y, sb["init_at"].notna().astype(int).to_numpy(), (sb["grace_end"] == "deadline").to_numpy(), sb["tau_hr"].to_numpy(float)), kn, yao

vm = (base["inv_vent"] == 1).to_numpy()
Pb, kn_b, yao_b = build_P(base)
Pv, kn_v, yao_v = build_P(base[vm])
Pn, _, _ = build_P(base[~vm])
res, w0 = summarize_unified(Pb, Pv, Pn, vm, ~vm, "d7_alive_out_known", B=1000, save_t1=RESULTS_DIR / "table1_balance_mimic_vent.csv", t1_cols=t1_cols, tv_cols=tv)
res["broad"]["missing_d7_bounds"] = missing_bounds(kn_b, yao_b, w0["broad"][0], w0["broad"][1])
res["vent"]["missing_d7_bounds"] = missing_bounds(kn_v, yao_v, w0["vent"][0], w0["vent"][1])
res["elapsed_sec"] = round(time.time() - t0_wall, 1)
(RESULTS_DIR / "step06_mimic_tte_1000.json").write_text(json.dumps(res, indent=2), encoding="utf-8")
print(f"[06] Completed MIMIC-IV primary TTE in {res['elapsed_sec']}s")
