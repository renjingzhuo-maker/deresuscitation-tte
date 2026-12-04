"""02. Extract MIMIC-IV v3.1 baseline features, weaning/sedation covariates, and outcomes.

Creates lab_all_cache, weaning_chart_cache, mimic_u_analytic, mimic_u_enriched,
and mimic_bonus_features (28-day ICU-free days, potassium testing frequency,
once-daily standardized hypokalemia, and negative control outcomes).
"""

import time
from config import open_db, require_dir

t0_wall = time.time()
r = require_dir("MIMIC_DIR")
con = open_db("mimic_deresus.duckdb")

print("[02] 1/4 Caching laboratories and weaning/sedation chart records...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE lab_all_cache AS
SELECT c.stay_id, l.itemid, CAST(l.charttime AS TIMESTAMP) AS charttime,
       CAST(l.storetime AS TIMESTAMP) AS storetime, l.valuenum
FROM read_csv_auto('{r}hosp/labevents.csv.gz') l
JOIN mimic_unified_broad c ON l.hadm_id = c.hadm_id
WHERE l.itemid IN (50912,52546,50971,52610,50983,52623,51006,52647,50882,
                   50862,53085,51265,53189,50885,53089,50821)
  AND l.valuenum IS NOT NULL AND l.valuenum > 0
  AND CAST(l.charttime AS TIMESTAMP) BETWEEN c.t0 - INTERVAL '48 hours' AND c.t0 + INTERVAL '7 days';

CREATE OR REPLACE TABLE weaning_chart_cache AS
SELECT ch.stay_id, ch.itemid, CAST(ch.charttime AS TIMESTAMP) AS charttime,
       CAST(ch.storetime AS TIMESTAMP) AS storetime, ch.valuenum, ch.value
FROM read_csv_auto('{r}icu/chartevents.csv.gz') ch
JOIN mimic_unified_broad m ON m.stay_id = ch.stay_id
WHERE ch.itemid IN (228096, 224715, 224716, 224717, 223849, 229314)
  AND CAST(ch.charttime AS TIMESTAMP) BETWEEN m.t0 - INTERVAL '24 hours' AND m.t0 + INTERVAL '48 hours'
  AND CAST(ch.storetime AS TIMESTAMP) <= m.t0 + INTERVAL '48 hours';
""")

print("[02] 2/4 Building baseline covariates and primary/secondary outcomes...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE mimic_u_analytic AS
WITH adm AS (
  SELECT subject_id, hadm_id, CAST(admittime AS TIMESTAMP) AS admittime, CAST(dischtime AS TIMESTAMP) AS dischtime,
         CAST(deathtime AS TIMESTAMP) AS deathtime, upper(trim(COALESCE(discharge_location,''))) AS dest
  FROM read_csv_auto('{r}hosp/admissions.csv.gz')
),
icu_all AS (SELECT subject_id, hadm_id, stay_id, CAST(intime AS TIMESTAMP) AS intime, CAST(outtime AS TIMESTAMP) AS outtime FROM read_csv_auto('{r}icu/icustays.csv.gz')),
tr_all AS (
  SELECT subject_id, hadm_id, eventtype, careunit, CAST(intime AS TIMESTAMP) AS intime, CAST(outtime AS TIMESTAMP) AS outtime
  FROM read_csv_auto('{r}hosp/transfers.csv.gz') WHERE hadm_id IS NOT NULL AND eventtype <> 'discharge'
),
lb AS (
  SELECT c.stay_id,
    arg_max(CASE WHEN l.itemid IN (50912,52546) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (50912,52546)) AS cr_base,
    arg_max(CASE WHEN l.itemid IN (50971,52610) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (50971,52610)) AS k_base,
    arg_max(CASE WHEN l.itemid IN (50983,52623) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (50983,52623)) AS na_base,
    arg_max(CASE WHEN l.itemid IN (51006,52647) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (51006,52647)) AS bun_base,
    arg_max(CASE WHEN l.itemid=50882 THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid=50882) AS hco3_base,
    arg_max(CASE WHEN l.itemid IN (50862,53085) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (50862,53085)) AS alb_base,
    arg_max(CASE WHEN l.itemid IN (51265,53189) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (51265,53189)) AS plt_base,
    arg_max(CASE WHEN l.itemid IN (50885,53089) THEN l.valuenum END, struct_pack(ct:=l.charttime, st:=l.storetime)) FILTER (WHERE l.itemid IN (50885,53089)) AS bili_base
  FROM mimic_unified_broad c LEFT JOIN lab_all_cache l ON l.stay_id=c.stay_id AND l.charttime>=c.t0-INTERVAL '48 hours' AND l.charttime<c.t0 AND l.storetime<=c.t0 GROUP BY 1
),
vb AS (
  SELECT c.stay_id,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=220045 AND ch.valuenum BETWEEN 20 AND 250) AS hr_base,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=220277 AND ch.valuenum BETWEEN 50 AND 100) AS spo2_base,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=223835 AND ch.valuenum BETWEEN 21 AND 100) AS fio2_base,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid IN (220339,224700) AND ch.valuenum BETWEEN 0 AND 30) AS peep_base,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=220074 AND ch.valuenum BETWEEN -5 AND 40) AS cvp_base,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=220739) AS gcs_e,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=223900) AS gcs_v,
    arg_max(ch.valuenum, ch.charttime) FILTER (WHERE ch.itemid=223901) AS gcs_m
  FROM mimic_unified_broad c LEFT JOIN chart_cache ch ON ch.stay_id=c.stay_id AND ch.charttime>=c.t0-INTERVAL '12 hours' AND ch.charttime<c.t0 AND ch.storetime<=c.t0 GROUP BY 1
),
ub AS (
  SELECT c.stay_id,
    COALESCE(SUM(o.val_ml) FILTER (WHERE o.is_urine AND o.charttime>=c.t0-INTERVAL '6 hours' AND o.charttime<c.t0), 0) AS uo_pre6h,
    COALESCE(SUM(o.val_ml) FILTER (WHERE o.is_urine AND o.charttime>=c.t0-INTERVAL '24 hours' AND o.charttime<c.t0), 0) AS uo_pre24h
  FROM mimic_unified_broad c LEFT JOIN out_shock o USING (stay_id) GROUP BY 1
),
d7 AS (
  SELECT c.*, c.t0 + INTERVAL '7 days' AS h7, c.t0 + INTERVAL '28 days' AS h28,
    (SELECT MIN(a.deathtime) FROM adm a WHERE a.subject_id=c.subject_id AND a.deathtime >= c.t0) AS exact_death,
    EXISTS(SELECT 1 FROM adm h WHERE h.subject_id=c.subject_id AND h.admittime<=c.t0+INTERVAL '7 days' AND h.dischtime>c.t0+INTERVAL '7 days') AS local_hosp_d7,
    (SELECT h.dest FROM adm h WHERE h.subject_id=c.subject_id AND h.dischtime>=c.t0 AND h.dischtime<=c.t0+INTERVAL '7 days' ORDER BY h.dischtime DESC, h.hadm_id DESC LIMIT 1) AS last_dest_d7,
    EXISTS(SELECT 1 FROM icu_all i WHERE i.subject_id=c.subject_id AND i.intime<=c.t0+INTERVAL '7 days' AND i.outtime>c.t0+INTERVAL '7 days') AS any_icu_d7,
    EXISTS(SELECT 1 FROM tr_all t WHERE t.subject_id=c.subject_id AND t.intime<=c.t0+INTERVAL '7 days' AND t.outtime>c.t0+INTERVAL '7 days' AND regexp_matches(upper(COALESCE(t.careunit,'')), 'INTENSIVE CARE UNIT|SICU|CORONARY CARE UNIT')) AS phys_icu_d7,
    EXISTS(SELECT 1 FROM tr_all t WHERE t.subject_id=c.subject_id AND t.intime<=c.t0+INTERVAL '7 days' AND t.outtime>c.t0+INTERVAL '7 days' AND t.careunit IS NOT NULL AND upper(trim(t.careunit)) NOT IN ('UNKNOWN','') AND NOT regexp_matches(upper(t.careunit), 'INTENSIVE CARE UNIT|SICU|CORONARY CARE UNIT')) AS pos_nonicu_d7
  FROM mimic_unified_broad c
),
sf AS (
  SELECT c.stay_id,
    (SELECT MIN(i.starttime) FROM inp_shock i WHERE i.stay_id=c.stay_id AND i.itemid IN (221794,228340,229639) AND i.amount>0
      AND i.starttime>=c.t0 AND i.starttime<LEAST(c.t0+INTERVAL '24 hours', c.outtime, COALESCE(d.exact_death, c.t0+INTERVAL '24 hours'))) AS init_at,
    EXISTS(SELECT 1 FROM proc_shock p WHERE p.stay_id=c.stay_id AND p.itemid IN (225441,225802,225803,225805,225809,225955) AND p.starttime>c.t0 AND p.starttime<=c.t0+INTERVAL '7 days') AS new_rrt_7d,
    (SELECT MAX(l.valuenum) FROM lab_all_cache l WHERE l.stay_id=c.stay_id AND l.itemid IN (50912,52546) AND l.charttime>c.t0 AND l.charttime<=c.t0+INTERVAL '7 days') AS cr_max_7d,
    (SELECT MIN(l.valuenum) FROM lab_all_cache l WHERE l.stay_id=c.stay_id AND l.itemid IN (50971,52610) AND l.charttime>c.t0 AND l.charttime<=c.t0+INTERVAL '7 days') AS k_min_7d,
    EXISTS(SELECT 1 FROM mimic_grid_unified g WHERE g.stay_id=c.stay_id AND g.bin_end_hr>c.bin_end_hr AND g.bin_end_hr<=c.bin_end_hr+48 AND g.max_sum_nee>=c.max_sum_nee+0.10) AS rebound_48h,
    COALESCE((SELECT SUM(GREATEST(0.0, LEAST(epoch(p.endtime-c.t0)/86400.0, 28.0) - GREATEST(epoch(p.starttime-c.t0)/86400.0, 0.0)))
              FROM proc_shock p WHERE p.stay_id=c.stay_id AND p.itemid=225792 AND p.endtime>c.t0 AND p.starttime<c.t0+INTERVAL '28 days'), 0.0) AS vent_days_28
  FROM mimic_unified_broad c JOIN d7 d USING (stay_id)
)
SELECT d.*, lb.* EXCLUDE (stay_id), vb.* EXCLUDE (stay_id),
  (COALESCE(vb.gcs_e,4)+COALESCE(vb.gcs_v,5)+COALESCE(vb.gcs_m,6)) AS gcs_base,
  CASE WHEN vb.spo2_base>0 AND vb.fio2_base>0 THEN vb.spo2_base/(vb.fio2_base/100.0) END AS sf_ratio_base,
  ub.uo_pre6h, ub.uo_pre24h, sf.* EXCLUDE (stay_id),
  ((d.exact_death IS NOT NULL AND d.exact_death<=d.h7) OR (d.dod IS NOT NULL AND d.exact_death IS NULL AND CAST(d.dod AS DATE)<CAST(d.h7 AS DATE))) AS dead_7d,
  ((d.exact_death IS NOT NULL AND d.exact_death<=d.h28) OR (d.dod IS NOT NULL AND CAST(d.dod AS DATE)<=CAST(d.h28 AS DATE))) AS dead_28d,
  (NOT d.local_hosp_d7 AND d.last_dest_d7='HOSPICE') AS hospice_d7,
  CASE
    WHEN ((d.exact_death IS NOT NULL AND d.exact_death<=d.h7) OR (d.dod IS NOT NULL AND d.exact_death IS NULL AND CAST(d.dod AS DATE)<CAST(d.h7 AS DATE))) THEN 'dead'
    WHEN d.phys_icu_d7 THEN 'in_icu' WHEN d.any_icu_d7 AND d.pos_nonicu_d7 THEN 'unknown' WHEN d.any_icu_d7 THEN 'in_icu'
    WHEN (d.exact_death IS NULL AND d.dod IS NOT NULL AND CAST(d.dod AS DATE)=CAST(d.h7 AS DATE)) THEN 'unknown'
    WHEN (NOT d.local_hosp_d7 AND COALESCE(d.last_dest_d7,'') IN ('ACUTE HOSPITAL','CHRONIC/LONG TERM ACUTE CARE','OTHER FACILITY','HEALTHCARE FACILITY','')) THEN 'unknown'
    ELSE 'alive_out_icu' END AS day7_state_4cat,
  CASE WHEN ((d.exact_death IS NOT NULL AND d.exact_death<=d.h28) OR (d.dod IS NOT NULL AND CAST(d.dod AS DATE)<=CAST(d.h28 AS DATE))) THEN 0.0
       ELSE GREATEST(0.0, 28.0 - sf.vent_days_28) END AS vfd_28
FROM d7 d LEFT JOIN lb USING (stay_id) LEFT JOIN vb USING (stay_id) LEFT JOIN ub USING (stay_id) JOIN sf USING (stay_id);
""")

print("[02] 3/4 Building enriched weaning/sedation, fluid fidelity, IV KCl, and SOFA table...", flush=True)
con.execute("""
CREATE OR REPLACE TABLE mimic_u_enriched AS
WITH base_w AS (
  SELECT m.stay_id,
    (SELECT arg_max(w.valuenum, w.charttime) FROM weaning_chart_cache w WHERE w.stay_id=m.stay_id AND w.itemid=228096 AND w.valuenum BETWEEN -5 AND 4 AND w.charttime >= m.t0 - INTERVAL '12 hours' AND w.charttime < m.t0 AND w.storetime <= m.t0) AS rass_base,
    EXISTS(SELECT 1 FROM inp_shock i WHERE i.stay_id=m.stay_id AND i.itemid IN (222168,221668,225150,229420) AND COALESCE(i.amount,0)>0 AND i.start_hr<m.bin_end_hr AND i.end_hr>m.bin_end_hr-6.0) AS sed_inf_base,
    EXISTS(SELECT 1 FROM weaning_chart_cache w WHERE w.stay_id=m.stay_id AND w.charttime>=m.t0-INTERVAL '12 hours' AND w.charttime<m.t0 AND w.storetime<=m.t0
           AND (w.itemid IN (224715,224717) OR (w.itemid IN (223849,229314) AND (LOWER(COALESCE(w.value,'')) LIKE '%cpap%' OR LOWER(COALESCE(w.value,'')) LIKE '%psv%' OR LOWER(COALESCE(w.value,'')) LIKE '%spont%')))) AS spont_sbt_base,
    (SELECT arg_max(ch.valuenum, ch.charttime) FROM chart_cache ch WHERE ch.stay_id=m.stay_id AND ch.itemid IN (220339,224700) AND ch.valuenum BETWEEN 0 AND 30 AND ch.charttime>=m.t0-INTERVAL '12 hours' AND ch.charttime<m.t0-INTERVAL '6 hours' AND ch.storetime<=m.t0) AS peep_prev6,
    (SELECT arg_max(ch.valuenum, ch.charttime) FROM chart_cache ch WHERE ch.stay_id=m.stay_id AND ch.itemid=223835 AND ch.valuenum BETWEEN 21 AND 100 AND ch.charttime>=m.t0-INTERVAL '12 hours' AND ch.charttime<m.t0-INTERVAL '6 hours' AND ch.storetime<=m.t0) AS fio2_prev6,
    (SELECT COALESCE(SUM(CASE WHEN i.itemid=221794 THEN i.amount WHEN i.itemid=229639 THEN i.amount*40.0 ELSE 0 END), 0)
     FROM inp_shock i WHERE i.stay_id=m.stay_id AND i.itemid IN (221794,229639) AND COALESCE(i.amount,0)>0 AND i.start_hr>=m.bin_end_hr AND i.start_hr<m.bin_end_hr+24.0) AS loop_dose_24h_mg,
    (SELECT COALESCE(SUM(CASE WHEN i.end_hr<=i.start_hr THEN i.amount ELSE i.amount*GREATEST(0.0, LEAST(i.end_hr, m.bin_end_hr+24.0)-GREATEST(i.start_hr, m.bin_end_hr))/(i.end_hr-i.start_hr) END), 0)
     FROM inp_shock i WHERE i.stay_id=m.stay_id AND LOWER(COALESCE(i.amountuom,'')) IN ('ml','l') AND COALESCE(i.amount,0)>0 AND i.start_hr<m.bin_end_hr+24.0 AND i.end_hr>m.bin_end_hr)
    - (SELECT COALESCE(SUM(o.val_ml), 0) FROM out_shock o WHERE o.stay_id=m.stay_id AND o.charttime>=m.t0 AND o.charttime<m.t0+INTERVAL '24 hours') AS net_fb_post24h,
    (SELECT COALESCE(SUM(CASE WHEN i.end_hr<=i.start_hr THEN i.amount ELSE i.amount*GREATEST(0.0, LEAST(i.end_hr, m.bin_end_hr+48.0)-GREATEST(i.start_hr, m.bin_end_hr))/(i.end_hr-i.start_hr) END), 0)
     FROM inp_shock i WHERE i.stay_id=m.stay_id AND LOWER(COALESCE(i.amountuom,'')) IN ('ml','l') AND COALESCE(i.amount,0)>0 AND i.start_hr<m.bin_end_hr+48.0 AND i.end_hr>m.bin_end_hr)
    - (SELECT COALESCE(SUM(o.val_ml), 0) FROM out_shock o WHERE o.stay_id=m.stay_id AND o.charttime>=m.t0 AND o.charttime<m.t0+INTERVAL '48 hours') AS net_fb_post48h,
    (SELECT COALESCE(SUM(i.amount), 0) FROM inp_shock i WHERE i.stay_id=m.stay_id AND i.itemid=225166 AND COALESCE(i.amount,0)>0 AND i.start_hr>=m.bin_end_hr AND i.start_hr<m.bin_end_hr+168.0) AS kcl_iv_7d_meq,
    (CASE WHEN m.sf_ratio_base IS NULL THEN 0 WHEN m.sf_ratio_base<150 THEN 4 WHEN m.sf_ratio_base<235 THEN 3 WHEN m.sf_ratio_base<315 THEN 2 WHEN m.sf_ratio_base<400 THEN 1 ELSE 0 END)
    + (CASE WHEN m.plt_base IS NULL THEN 0 WHEN m.plt_base<20 THEN 4 WHEN m.plt_base<50 THEN 3 WHEN m.plt_base<100 THEN 2 WHEN m.plt_base<150 THEN 1 ELSE 0 END)
    + (CASE WHEN m.bili_base IS NULL THEN 0 WHEN m.bili_base>=12 THEN 4 WHEN m.bili_base>=6 THEN 3 WHEN m.bili_base>=2 THEN 2 WHEN m.bili_base>=1.2 THEN 1 ELSE 0 END)
    + (CASE WHEN m.max_sum_nee>0.10 THEN 4 WHEN m.max_sum_nee>0.0 THEN 3 WHEN m.map_latest<70 THEN 1 ELSE 0 END)
    + (CASE WHEN m.gcs_base IS NULL THEN 0 WHEN m.gcs_base<6 THEN 4 WHEN m.gcs_base<=9 THEN 3 WHEN m.gcs_base<=12 THEN 2 WHEN m.gcs_base<=14 THEN 1 ELSE 0 END)
    + (CASE WHEN m.cr_base IS NULL THEN 0 WHEN m.cr_base>=5.0 THEN 4 WHEN m.cr_base>=3.5 THEN 3 WHEN m.cr_base>=2.0 THEN 2 WHEN m.cr_base>=1.2 THEN 1 ELSE 0 END) AS sofa_t0
  FROM mimic_u_analytic m
)
SELECT m.*, bw.* EXCLUDE (stay_id), (m.peep_base - bw.peep_prev6) AS d_peep_base, (m.fio2_base - bw.fio2_prev6) AS d_fio2_base, (bw.kcl_iv_7d_meq > 0) AS kcl_iv_7d_any
FROM mimic_u_analytic m JOIN base_w bw USING (stay_id);
""")

print("[02] 4/4 Extracting 28-day ICU-free days, K+ testing intensity, and negative control outcomes...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE mimic_bonus_features AS
WITH c AS (SELECT stay_id, subject_id, hadm_id, t0, exact_death, dead_28d, plt_base FROM mimic_u_enriched),
adm AS (SELECT hadm_id, CAST(dischtime AS TIMESTAMP) AS dischtime FROM read_csv_auto('{r}hosp/admissions.csv.gz') WHERE hadm_id IN (SELECT hadm_id FROM c)),
icu_all AS (
  SELECT c.stay_id, COALESCE(SUM(GREATEST(0.0, epoch(LEAST(CAST(i.outtime AS TIMESTAMP), c.t0+INTERVAL '28 days', COALESCE(c.exact_death, c.t0+INTERVAL '28 days')) - GREATEST(CAST(i.intime AS TIMESTAMP), c.t0))/86400.0)), 0.0) AS icu_days_28
  FROM c LEFT JOIN read_csv_auto('{r}icu/icustays.csv.gz') i ON i.subject_id=c.subject_id AND CAST(i.outtime AS TIMESTAMP)>c.t0 AND CAST(i.intime AS TIMESTAMP)<c.t0+INTERVAL '28 days' GROUP BY 1
),
k_raw AS (
  SELECT c.stay_id, l.valuenum, FLOOR(epoch(l.charttime-c.t0)/86400.0)::INT AS d_idx,
         ROW_NUMBER() OVER (PARTITION BY c.stay_id, FLOOR(epoch(l.charttime-c.t0)/86400.0)::INT ORDER BY l.charttime) AS rn_d
  FROM c JOIN lab_all_cache l USING (stay_id) WHERE l.itemid IN (50971,52610) AND l.valuenum BETWEEN 1.5 AND 9.0 AND l.charttime>c.t0 AND l.charttime<=c.t0+INTERVAL '7 days'
),
k_agg AS (SELECT stay_id, COUNT(*) AS k_tests_7d, SUM(CASE WHEN d_idx<2 THEN 1 ELSE 0 END) AS k_tests_48h, MIN(CASE WHEN rn_d=1 THEN valuenum END) AS k_min_7d_1perday FROM k_raw GROUP BY 1),
plt_agg AS (SELECT c.stay_id, MIN(l.valuenum) AS plt_min_7d FROM c JOIN lab_all_cache l USING (stay_id) WHERE l.itemid=51265 AND l.valuenum BETWEEN 1 AND 2000 AND l.charttime>c.t0 AND l.charttime<=c.t0+INTERVAL '7 days' GROUP BY 1),
mb_raw AS (
  SELECT c.stay_id, COALESCE(CAST(m.charttime AS TIMESTAMP), CAST(m.chartdate AS TIMESTAMP)) AS mb_time
  FROM c JOIN read_csv_auto('{r}hosp/microbiologyevents.csv.gz') m ON m.subject_id=c.subject_id
  WHERE UPPER(COALESCE(m.spec_type_desc,'')) LIKE '%BLOOD%' AND m.org_name IS NOT NULL AND TRIM(m.org_name)<>'' AND UPPER(m.org_name) NOT LIKE '%CANCEL%'
    AND UPPER(m.org_name) NOT SIMILAR TO '.*(COAGULASE NEGATIVE|STAPHYLOCOCCUS EPIDERMIDIS|STAPHYLOCOCCUS, COAG|CORYNEBACTERIUM|PROPIONIBACTERIUM|CUTIBACTERIUM|MICROCOCCUS|BACILLUS SPECIES).*'
),
bsi AS (SELECT c.stay_id, MAX(CASE WHEN mb.mb_time>c.t0 AND mb.mb_time<=c.t0+INTERVAL '7 days' THEN 1 ELSE 0 END) AS bsi_post7, MAX(CASE WHEN mb.mb_time>=c.t0-INTERVAL '48 hours' AND mb.mb_time<=c.t0 THEN 1 ELSE 0 END) AS bsi_pre48 FROM c LEFT JOIN mb_raw mb USING (stay_id) GROUP BY 1)
SELECT c.stay_id,
       CASE WHEN c.dead_28d THEN 0.0 ELSE GREATEST(0.0, 28.0 - ia.icu_days_28) END AS icufd_28,
       LEAST(7.0, GREATEST(0.25, epoch(LEAST(c.t0+INTERVAL '7 days', COALESCE(c.exact_death, c.t0+INTERVAL '7 days'), COALESCE(adm.dischtime, c.t0+INTERVAL '7 days')) - c.t0)/86400.0)) AS hosp_alive_days_7d,
       COALESCE(ka.k_tests_7d, 0) AS k_tests_7d, COALESCE(ka.k_tests_48h, 0) AS k_tests_48h, ka.k_min_7d_1perday,
       CASE WHEN c.plt_base >= 100 AND pa.plt_min_7d IS NOT NULL THEN (pa.plt_min_7d < 100.0)::DOUBLE ELSE NULL END AS nco_new_plt100,
       CASE WHEN bsi.bsi_pre48 = 0 THEN bsi.bsi_post7::DOUBLE ELSE NULL END AS nco_new_bsi_7d
FROM c LEFT JOIN adm USING (hadm_id) LEFT JOIN icu_all ia USING (stay_id) LEFT JOIN k_agg ka USING (stay_id) LEFT JOIN plt_agg pa USING (stay_id) LEFT JOIN bsi USING (stay_id);
""")
print(f"[02] Completed MIMIC-IV feature and outcome extraction in {time.time()-t0_wall:.1f}s")
con.close()
