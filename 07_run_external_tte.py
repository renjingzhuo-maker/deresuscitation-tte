"""07. External transportability analyses in AmsterdamUMCdb v1.0.2 and eICU-CRD v2.0.

Fits unified 1,000-iteration bootstrap models (patient-level in AmsterdamUMCdb;
82-hospital cluster bootstrap in eICU-CRD), including day-7 recovery, mortality,
safety, fluid separation (AmsterdamUMCdb), ICUFD-28 (AmsterdamUMCdb), potassium
testing frequency, once-daily hypokalemia, and negative control outcomes.
"""

import json
import time
import numpy as np
from config import RESULTS_DIR, ensure_dirs, open_db
from ccw_methods import missing_bounds, prep_slice, summarize_unified

ensure_dirs()
t0_wall = time.time()

# 1. AmsterdamUMCdb v1.0.2
con_a = open_db("aumc_deresus.duckdb", read_only=True)
ab = con_a.execute("""
WITH k_raw AS (
  SELECT b.admissionid, n.value, FLOOR((n.hr - b.bin_end_hr)/24.0)::INT AS d_idx,
         ROW_NUMBER() OVER (PARTITION BY b.admissionid, FLOOR((n.hr - b.bin_end_hr)/24.0)::INT ORDER BY n.hr) AS rn_d
  FROM aumc_unified_broad b JOIN aumc_num_cache n USING (admissionid)
  WHERE n.itemid IN (6835,9556,9927,10285) AND n.value BETWEEN 1.5 AND 9.0 AND n.hr > b.bin_end_hr AND n.hr <= b.bin_end_hr + 168.0
),
k_agg AS (SELECT admissionid, COUNT(*) AS k_tests_7d, MIN(CASE WHEN rn_d=1 THEN value END) AS k_min_1perday FROM k_raw GROUP BY 1),
p_agg AS (SELECT b.admissionid, MIN(n.value) AS plt_min_7d FROM aumc_unified_broad b JOIN aumc_num_cache n USING (admissionid) WHERE n.itemid IN (9964,6797,10409,14252) AND n.value BETWEEN 5 AND 1500 AND n.hr > b.bin_end_hr AND n.hr <= b.bin_end_hr + 168.0 GROUP BY 1)
SELECT b.*, (g24.corrected_bal - b.corrected_bal) AS net_fb_post24h, (g48.corrected_bal - b.corrected_bal) AS net_fb_post48h,
       CASE WHEN b.dead_28d THEN 0.0 ELSE GREATEST(0.0, 28.0 - GREATEST(0.0, b.los_hr - b.bin_end_hr)/24.0) END AS icufd_28,
       COALESCE(ka.k_tests_7d, 0) AS k_tests_7d, ka.k_min_1perday,
       LEAST(7.0, GREATEST(0.25, (b.los_hr - b.bin_end_hr)/24.0)) AS icu_days_7d,
       CASE WHEN b.plt_base >= 100 AND pa.plt_min_7d IS NOT NULL THEN (pa.plt_min_7d < 100.0)::DOUBLE ELSE NULL END AS nco_new_plt100
FROM aumc_unified_broad b
LEFT JOIN aumc_grid_unified g24 ON g24.admissionid=b.admissionid AND g24.bin_end_hr=b.bin_end_hr+24
LEFT JOIN aumc_grid_unified g48 ON g48.admissionid=b.admissionid AND g48.bin_end_hr=b.bin_end_hr+48
LEFT JOIN k_agg ka USING (admissionid) LEFT JOIN p_agg pa USING (admissionid)
ORDER BY b.admissionid
""").df()
ab["tau_hr"] = np.clip(np.minimum(ab["bin_end_hr"] + 24.0, ab["los_hr"]) - ab["bin_end_hr"], 0.0, 24.0)
ab["k_tests_per_icu_day"] = ab["k_tests_7d"] / ab["icu_days_7d"]
ar = con_a.execute("""
  WITH gp AS (SELECT admissionid, bin_end_hr, los_hr, LEAST(bin_end_hr+24.0, los_hr) AS grace_end_hr,
              CASE WHEN early_obs THEN first_loop_hr END AS init_hr FROM aumc_unified_broad),
  q AS (SELECT gp.*, k AS period, gp.bin_end_hr+6*k AS l_hr, gp.bin_end_hr+6*(k+1) AS r_hr FROM gp CROSS JOIN range(4) t(k))
  SELECT q.admissionid, q.period,
    LEAST(1.0, GREATEST(0.0, (LEAST(q.r_hr, q.grace_end_hr, COALESCE(q.init_hr, q.r_hr)) - q.l_hr)/6.0)) AS u_risk,
    (q.init_hr IS NOT NULL AND q.init_hr>=q.l_hr AND q.init_hr<q.r_hr)::INT AS started,
    (SELECT arg_max(n.value, n.hr) FROM aumc_num_cache n WHERE n.admissionid=q.admissionid AND n.itemid IN (6642,6679,8843) AND n.value BETWEEN 20 AND 180 AND n.hr>=q.l_hr-6 AND n.hr<q.l_hr) AS lag_map,
    (SELECT COALESCE(SUM(n.value),0) FROM aumc_num_cache n WHERE n.admissionid=q.admissionid AND n.itemid IN (8794,8796,8798,8800,8803,10743,10745,19921,19922) AND n.value BETWEEN 0 AND 5000 AND n.hr>=q.l_hr-6 AND n.hr<q.l_hr) AS lag_uo,
    (SELECT arg_max(n.value, n.hr) FROM aumc_num_cache n WHERE n.admissionid=q.admissionid AND n.itemid IN (10053,6837,9580) AND n.value BETWEEN 0.1 AND 40 AND n.hr>=q.l_hr-24 AND n.hr<q.l_hr) AS lag_lac,
    (SELECT arg_max(n.value/88.4, n.hr) FROM aumc_num_cache n WHERE n.admissionid=q.admissionid AND n.itemid IN (6836,9941,14216) AND n.value BETWEEN 20 AND 2000 AND n.hr>=q.l_hr-24 AND n.hr<q.l_hr) AS lag_cr,
    (SELECT arg_max(n.value, n.hr) FROM aumc_num_cache n WHERE n.admissionid=q.admissionid AND n.itemid IN (6835,9556,9927,10285) AND n.value BETWEEN 1.5 AND 9.0 AND n.hr>=q.l_hr-24 AND n.hr<q.l_hr) AS lag_k,
    (SELECT g.max_sum_nee FROM aumc_grid_unified g WHERE g.admissionid=q.admissionid AND g.bin_end_hr=q.l_hr) AS lag_nee
  FROM q WHERE (q.l_hr<q.grace_end_hr OR (q.period=0 AND q.init_hr=q.l_hr)) AND (q.init_hr IS NULL OR q.init_hr>=q.l_hr)
""").df()
con_a.close()
vc = ab["specialty"].fillna("Unknown").value_counts()
ab["spec_grp"] = np.where(ab["specialty"].fillna("Unknown").isin(vc[vc >= 30].index), ab["specialty"].fillna("Unknown"), "Other")
ab["inv_vent"] = ab["active_inv_vent_t0"].astype(int)
anum = ["bin_end_hr","corrected_bal","max_sum_nee","map_latest","lac_24h","inv_vent","urgency","cr_base","k_base","na_base","plt_base","bili_base","pf_base","fio2_base","uo_pre6h","uo_pre24h"]
acat = ["agegroup","gender","spec_grp"]; atv = ["lag_map","lag_uo","lag_lac","lag_cr","lag_k","lag_nee"]

def build_Pa(df):
    sb = df.reset_index(drop=True)
    dd = sb["dead_7d"].to_numpy(bool); di = (~dd) & sb["in_icu_d7"].to_numpy(bool)
    dr = (~dd) & (~di) & sb["direct_post_d7_alive_proof"].to_numpy(bool); du = (~dd) & (~di) & (~dr)
    aki = np.where((sb["cr_base"]>0)&sb["cr_max_7d"].notna(), ((sb["cr_max_7d"]>=2.0*sb["cr_base"])|(sb["cr_max_7d"]>=4.0)).astype(float), np.nan)
    hk = np.where(sb["k_min_7d"].notna(), (sb["k_min_7d"]<3.0).astype(float), np.nan)
    hk1 = np.where(sb["k_min_1perday"].notna(), (sb["k_min_1perday"]<3.0).astype(float), np.nan)
    Y = {"d7_alive_out_reg": ((dr|du).astype(float),100.0), "d7_alive_out_direct": (dr.astype(float),100.0),
         "d7_in_icu": (di.astype(float),100.0), "d7_dead": (dd.astype(float),100.0), "d7_unverified": (du.astype(float),100.0),
         "d28_mort": (sb["dead_28d"].astype(float).to_numpy(),100.0), "icufd_28": (sb["icufd_28"].to_numpy(float), 1.0),
         "new_rrt_7d": (sb["new_rrt_7d"].astype(float).to_numpy(),100.0), "aki_prog_7d": (aki,100.0), "hypok_7d": (hk,100.0),
         "hypok_1perday": (hk1,100.0), "k_tests_per_icu_day": (sb["k_tests_per_icu_day"].to_numpy(float), 1.0),
         "rebound_48h": (sb["rebound_48h"].astype(float).to_numpy(),100.0), "net_fb_post24h": (sb["net_fb_post24h"].to_numpy(float),1.0),
         "net_fb_post48h": (sb["net_fb_post48h"].to_numpy(float),1.0), "nco_new_plt100": (sb["nco_new_plt100"].to_numpy(float),100.0)}
    return prep_slice(sb, ar, "admissionid", anum, acat, atv, Y, sb["early_obs"].astype(int).to_numpy(), (sb["los_hr"]>=sb["bin_end_hr"]+24.0).to_numpy(), sb["tau_hr"].to_numpy(float)), dr, du

avm = (ab["inv_vent"] == 1).to_numpy()
Pab, _, _ = build_Pa(ab); Pav, dr_v, du_v = build_Pa(ab[avm]); Pan, _, _ = build_Pa(ab[~avm])
a_res, aw0 = summarize_unified(Pab, Pav, Pan, avm, ~avm, "d7_alive_out_reg", B=1000, tv_cols=atv)
a_res["vent"]["missing_d7_bounds"] = missing_bounds(~du_v, dr_v.astype(float), aw0["vent"][0], aw0["vent"][1])

# 2. eICU-CRD v2.0 (82-hospital cluster bootstrap)
con_e = open_db("eicu_deresus.duckdb", read_only=True)
eb = con_e.execute("""
WITH k_raw AS (
  SELECT e.patientunitstayid, l.val, ROW_NUMBER() OVER (PARTITION BY e.patientunitstayid, FLOOR((l.hr - e.bin_end_hr)/24.0)::INT ORDER BY l.hr) AS rn_d
  FROM eicu_analytic e JOIN eicu_labs l USING (patientunitstayid) WHERE l.labname='potassium' AND l.val BETWEEN 1.5 AND 9.0 AND l.hr>e.bin_end_hr AND l.hr<=e.bin_end_hr+168.0
),
k_agg AS (SELECT patientunitstayid, COUNT(*) AS k_tests_7d, MIN(CASE WHEN rn_d=1 THEN val END) AS k_min_1perday FROM k_raw GROUP BY 1),
p_agg AS (SELECT e.patientunitstayid, MIN(l.val) AS plt_min_7d FROM eicu_analytic e JOIN eicu_labs l USING (patientunitstayid) WHERE l.labname='platelets x 1000' AND l.val BETWEEN 1 AND 2000 AND l.hr>e.bin_end_hr AND l.hr<=e.bin_end_hr+168.0 GROUP BY 1)
SELECT e.*, COALESCE(ka.k_tests_7d,0) AS k_tests_7d, ka.k_min_1perday,
       LEAST(7.0, GREATEST(0.25, (e.hosp_los_hr - e.bin_end_hr)/24.0)) AS hosp_days_7d,
       CASE WHEN e.plt_base>=100 AND pa.plt_min_7d IS NOT NULL THEN (pa.plt_min_7d<100.0)::DOUBLE ELSE NULL END AS nco_new_plt100
FROM eicu_analytic e LEFT JOIN k_agg ka USING (patientunitstayid) LEFT JOIN p_agg pa USING (patientunitstayid) ORDER BY e.patientunitstayid
""").df()
eb["tau_hr"] = np.clip(np.minimum(eb["bin_end_hr"]+24.0, np.minimum(eb["icu_los_hr"], eb["death_hr_24"].fillna(eb["bin_end_hr"]+24.0))) - eb["bin_end_hr"], 0.0, 24.0)
eb["k_tests_per_day"] = eb["k_tests_7d"] / eb["hosp_days_7d"]
er = con_e.execute("""
  WITH gp AS (SELECT patientunitstayid, bin_end_hr, icu_los_hr, LEAST(bin_end_hr+24.0, icu_los_hr, COALESCE(death_hr_24, bin_end_hr+24.0)) AS grace_end_hr,
              CASE WHEN early_obs THEN first_diur_hr END AS init_hr FROM eicu_analytic),
  q AS (SELECT gp.*, k AS period, gp.bin_end_hr+6*k AS l_hr, gp.bin_end_hr+6*(k+1) AS r_hr FROM gp CROSS JOIN range(4) t(k))
  SELECT q.patientunitstayid, q.period, LEAST(1.0, GREATEST(0.0, (LEAST(q.r_hr, q.grace_end_hr, COALESCE(q.init_hr, q.r_hr)) - q.l_hr)/6.0)) AS u_risk,
    (q.init_hr IS NOT NULL AND q.init_hr>=q.l_hr AND q.init_hr<q.r_hr)::INT AS started,
    (SELECT g.uo_6h FROM eicu_grid g WHERE g.patientunitstayid=q.patientunitstayid AND g.bin_end_hr=q.l_hr) AS lag_uo,
    (SELECT g.vaso_n FROM eicu_grid g WHERE g.patientunitstayid=q.patientunitstayid AND g.bin_end_hr=q.l_hr) AS lag_vaso,
    (SELECT arg_max(l.val, l.hr) FROM eicu_labs l WHERE l.patientunitstayid=q.patientunitstayid AND l.labname='creatinine' AND l.hr>=q.l_hr-24 AND l.hr<q.l_hr) AS lag_cr,
    (SELECT arg_max(l.val, l.hr) FROM eicu_labs l WHERE l.patientunitstayid=q.patientunitstayid AND l.labname='potassium' AND l.hr>=q.l_hr-24 AND l.hr<q.l_hr) AS lag_k
  FROM q WHERE (q.l_hr<q.grace_end_hr OR (q.period=0 AND q.init_hr=q.l_hr)) AND (q.init_hr IS NULL OR q.init_hr>=q.l_hr)
""").df()
con_e.close()
eb["inv_vent"] = eb["inv_vent_at_t0"].astype(int)
vce = eb["unittype"].value_counts(); eb["unittype"] = np.where(eb["unittype"].isin(vce[vce >= 20].index), eb["unittype"], "Other_ICU")
enum = ["age_num","bin_end_hr","cum_fb_ml","lac_24h","inv_vent","gcs_aps","apache4","chf","ckd","cirrhosis","sepsis_dx","cr_base","k_base","na_base","bun_base","hco3_base","alb_base","plt_base","bili_base","uo_pre6h","uo_pre24h"]
ecat = ["gender","unittype"]; etv = ["lag_uo","lag_vaso","lag_cr","lag_k"]
def build_Pe(df):
    sb = df.reset_index(drop=True)
    kn = sb["day7_state"].isin(["alive_out_icu","in_icu","dead"]).to_numpy(); y_ao = (sb["day7_state"]=="alive_out_icu").astype(float).to_numpy()
    aki = np.where((sb["cr_base"]>0)&sb["cr_max_7d"].notna(), ((sb["cr_max_7d"]>=2.0*sb["cr_base"])|(sb["cr_max_7d"]>=4.0)).astype(float), np.nan)
    hk = np.where(sb["k_min_7d"].notna(), (sb["k_min_7d"]<3.0).astype(float), np.nan)
    hk1 = np.where(sb["k_min_1perday"].notna(), (sb["k_min_1perday"]<3.0).astype(float), np.nan)
    Y = {"d7_alive_out_known": (np.where(kn, y_ao, np.nan), 100.0), "d7_dead": ((sb["day7_state"]=="dead").astype(float).to_numpy(), 100.0),
         "hosp_mort": (sb["hosp_exp"].astype(float).to_numpy(), 100.0), "new_dial_7d": (sb["new_dial_7d"].astype(float).to_numpy(), 100.0),
         "aki_prog_7d": (aki, 100.0), "hypok_7d": (hk, 100.0), "hypok_1perday": (hk1, 100.0),
         "k_tests_per_day": (sb["k_tests_per_day"].to_numpy(float), 1.0), "rebound_48h": (sb["rebound_48h"].astype(float).to_numpy(), 100.0),
         "nco_new_plt100": (sb["nco_new_plt100"].to_numpy(float), 100.0)}
    return prep_slice(sb, er, "patientunitstayid", enum, ecat, etv, Y, sb["early_obs"].astype(int).to_numpy(), ((sb["icu_los_hr"]>=sb["bin_end_hr"]+24)&(~sb["dead_24h"])).to_numpy(), sb["tau_hr"].to_numpy(float)), kn, y_ao

evm = (eb["inv_vent"] == 1).to_numpy()
Peb, _, _ = build_Pe(eb); Pev, knev, yaev = build_Pe(eb[evm]); Pen, _, _ = build_Pe(eb[~evm])
e_res, ew0 = summarize_unified(Peb, Pev, Pen, evm, ~evm, "d7_alive_out_known", B=1000, cluster_ids=eb["hospitalid"].to_numpy(), tv_cols=etv)
e_res["vent"]["missing_d7_bounds"] = missing_bounds(knev, yaev, ew0["vent"][0], ew0["vent"][1])
out = {"aumc": a_res, "eicu": e_res, "elapsed_sec": round(time.time() - t0_wall, 1)}
(RESULTS_DIR / "step07_external_tte_1000.json").write_text(json.dumps(out, indent=2), encoding="utf-8")
print(f"[07] Completed external transportability TTE in {out['elapsed_sec']}s")
