"""01. Extract MIMIC-IV v3.1 stabilized post-shock cohort at unified time zero (T0).

Requires environment variable MIMIC_DIR pointing to the MIMIC-IV v3.1 root directory.
Produces DuckDB tables: base_icu, inp_shock, out_shock, proc_shock, lac_shock,
grid_6h, chart_cache, mimic_nee_sum_6h, mimic_grid_unified, and mimic_unified_broad.
"""

import time
from config import open_db, require_dir

t0_wall = time.time()
r = require_dir("MIMIC_DIR")
con = open_db("mimic_deresus.duckdb")

print("[01] 1/4 Extracting adult first ICU stays, cardiac surgery & ESRD exclusions...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE base_icu AS
WITH ranked AS (
  SELECT i.subject_id, i.hadm_id, i.stay_id, i.first_careunit,
         CAST(i.intime AS TIMESTAMP) AS intime, CAST(i.outtime AS TIMESTAMP) AS outtime,
         i.los, p.gender, p.anchor_age, CAST(p.dod AS TIMESTAMP) AS dod,
         CAST(a.deathtime AS TIMESTAMP) AS deathtime, a.hospital_expire_flag,
         ROW_NUMBER() OVER (PARTITION BY i.subject_id ORDER BY CAST(i.intime AS TIMESTAMP)) AS rn
  FROM read_csv_auto('{r}icu/icustays.csv.gz') i
  JOIN read_csv_auto('{r}hosp/patients.csv.gz') p USING (subject_id)
  JOIN read_csv_auto('{r}hosp/admissions.csv.gz') a USING (subject_id, hadm_id)
),
csurg_svc AS (
  SELECT DISTINCT hadm_id FROM read_csv_auto('{r}hosp/services.csv.gz') WHERE upper(curr_service) = 'CSURG'
),
csurg_proc AS (
  SELECT DISTINCT p.hadm_id
  FROM read_csv_auto('{r}hosp/procedures_icd.csv.gz') p
  JOIN read_csv_auto('{r}hosp/d_icd_procedures.csv.gz') d USING (icd_code, icd_version)
  WHERE lower(d.long_title) SIMILAR TO '.*(coronary artery bypass|cardiopulmonary bypass|heart valve|aortic valve|mitral valve|tricuspid valve|heart transplant|ventricular assist).*'
),
dx_flags AS (
  SELECT hadm_id,
    MAX(CASE WHEN icd_code IN ('5856','N186','V4511','Z992') THEN 1 ELSE 0 END) AS esrd,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '428%') OR (icd_version=10 AND icd_code LIKE 'I50%') THEN 1 ELSE 0 END) AS chf,
    MAX(CASE WHEN (icd_version=9 AND icd_code LIKE '585%') OR (icd_version=10 AND icd_code LIKE 'N18%') THEN 1 ELSE 0 END) AS ckd,
    MAX(CASE WHEN (icd_version=9 AND (icd_code LIKE '5712%' OR icd_code LIKE '5715%' OR icd_code LIKE '5716%'))
               OR (icd_version=10 AND (icd_code LIKE 'K703%' OR icd_code LIKE 'K74%')) THEN 1 ELSE 0 END) AS cirrhosis,
    MAX(CASE WHEN (icd_version=9 AND icd_code IN ('99591','99592','78552'))
               OR (icd_version=10 AND (icd_code LIKE 'A40%' OR icd_code LIKE 'A41%' OR icd_code LIKE 'R652%')) THEN 1 ELSE 0 END) AS sepsis_dx
  FROM read_csv_auto('{r}hosp/diagnoses_icd.csv.gz') GROUP BY hadm_id
)
SELECT rk.*,
  (rk.first_careunit LIKE '%CVICU%' OR cs.hadm_id IS NOT NULL OR cp.hadm_id IS NOT NULL) AS is_cardiac_surg,
  COALESCE(dx.esrd, 0) AS esrd, COALESCE(dx.chf, 0) AS chf, COALESCE(dx.ckd, 0) AS ckd,
  COALESCE(dx.cirrhosis, 0) AS cirrhosis, COALESCE(dx.sepsis_dx, 0) AS sepsis_dx
FROM ranked rk
LEFT JOIN csurg_svc cs USING (hadm_id)
LEFT JOIN csurg_proc cp USING (hadm_id)
LEFT JOIN dx_flags dx USING (hadm_id)
WHERE rk.rn = 1 AND rk.anchor_age >= 18 AND rk.los >= 1.0;
""")

print("[01] 2/4 Caching shock inputs, outputs, procedures, and lactate...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE inp_shock AS
WITH raw_inp AS (
  SELECT i.stay_id, i.itemid, CAST(i.starttime AS TIMESTAMP) AS starttime,
         CAST(i.endtime AS TIMESTAMP) AS endtime, i.amount,
         lower(COALESCE(i.amountuom,'')) AS amountuom, i.rate,
         lower(COALESCE(i.rateuom,'')) AS rateuom, i.patientweight,
         date_diff('minute', c.intime, CAST(i.starttime AS TIMESTAMP))/60.0 AS start_hr,
         date_diff('minute', c.intime, CAST(i.endtime AS TIMESTAMP))/60.0 AS end_hr
  FROM read_csv_auto('{r}icu/inputevents.csv.gz') i JOIN base_icu c USING (stay_id)
  WHERE COALESCE(i.statusdescription,'') != 'Rewritten' AND NOT c.is_cardiac_surg AND c.esrd = 0
    AND date_diff('minute', c.intime, CAST(i.starttime AS TIMESTAMP)) BETWEEN -360 AND 14*24*60
),
shock_ids AS (
  SELECT stay_id, MIN(start_hr) AS first_vaso_hr,
         MEDIAN(CASE WHEN patientweight BETWEEN 30 AND 250 THEN patientweight END) AS weight_kg
  FROM raw_inp
  WHERE itemid IN (221906,221289,229617,221662,221749,229630,229631,229632,222315)
    AND COALESCE(amount,0) > 0 AND start_hr <= 48 GROUP BY 1
)
SELECT r.*, s.first_vaso_hr, s.weight_kg FROM raw_inp r JOIN shock_ids s USING (stay_id);

CREATE OR REPLACE TABLE out_shock AS
SELECT o.stay_id, o.itemid, CAST(o.charttime AS TIMESTAMP) AS charttime,
       CAST(o.storetime AS TIMESTAMP) AS storetime,
       date_diff('minute', c.intime, CAST(o.charttime AS TIMESTAMP))/60.0 AS chart_hr,
       CASE WHEN o.itemid=227488 THEN -o.value ELSE o.value END AS val_ml,
       (o.itemid IN (226557,226558,226559,226560,226561,226563,226564,226565,226567,226584,227488,227489)) AS is_urine
FROM read_csv_auto('{r}icu/outputevents.csv.gz') o
JOIN (SELECT DISTINCT stay_id FROM inp_shock) s USING (stay_id) JOIN base_icu c USING (stay_id)
WHERE o.value BETWEEN 0 AND 10000 AND date_diff('minute', c.intime, CAST(o.charttime AS TIMESTAMP)) BETWEEN -360 AND 14*24*60;

CREATE OR REPLACE TABLE proc_shock AS
SELECT p.stay_id, p.itemid, CAST(p.starttime AS TIMESTAMP) AS starttime, CAST(p.endtime AS TIMESTAMP) AS endtime,
       date_diff('minute', c.intime, CAST(p.starttime AS TIMESTAMP))/60.0 AS start_hr,
       date_diff('minute', c.intime, CAST(p.endtime AS TIMESTAMP))/60.0 AS end_hr
FROM read_csv_auto('{r}icu/procedureevents.csv.gz') p
JOIN (SELECT DISTINCT stay_id FROM inp_shock) s USING (stay_id) JOIN base_icu c USING (stay_id)
WHERE p.itemid IN (225441,225802,225803,225805,225809,225955,225792,224385,225468,225477,227194)
  AND lower(COALESCE(p.statusdescription,'')) NOT IN ('rewritten','cancelled','canceled');

CREATE OR REPLACE TABLE lac_shock AS
SELECT c.stay_id, CAST(l.charttime AS TIMESTAMP) AS charttime, CAST(l.storetime AS TIMESTAMP) AS storetime, l.valuenum
FROM read_csv_auto('{r}hosp/labevents.csv.gz') l
JOIN base_icu c ON l.hadm_id = c.hadm_id JOIN (SELECT DISTINCT stay_id FROM inp_shock) s ON c.stay_id = s.stay_id
WHERE l.itemid IN (50813,52442,53154) AND l.valuenum > 0 AND l.valuenum < 40
  AND date_diff('minute', c.intime, CAST(l.charttime AS TIMESTAMP)) BETWEEN -24*60 AND 14*24*60;
""")

print("[01] 3/4 Building 6h time-proportional fluid grid, concurrent NEE, and chartevents cache...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE grid_6h AS
WITH stays AS (SELECT DISTINCT stay_id, first_vaso_hr FROM inp_shock),
bk AS (SELECT s.stay_id, b.hr AS bin_end_hr FROM stays s CROSS JOIN (SELECT UNNEST(range(6, 174, 6)) AS hr) b),
rrt_first AS (SELECT stay_id, MIN(start_hr) AS first_rrt_hr FROM proc_shock WHERE itemid IN (225441,225802,225803,225805,225809,225955) GROUP BY 1),
loop_first AS (SELECT stay_id, MIN(start_hr) AS first_loop_hr FROM inp_shock WHERE itemid IN (221794,228340,229639) AND amount > 0 AND start_hr >= -6 GROUP BY 1),
out_cum AS (
  SELECT bk.stay_id, bk.bin_end_hr, COALESCE(SUM(o.val_ml), 0) AS cum_out_ml, COUNT(o.val_ml) AS n_out
  FROM bk LEFT JOIN out_shock o ON o.stay_id = bk.stay_id AND o.chart_hr >= 0 AND o.chart_hr < bk.bin_end_hr
  WHERE bk.bin_end_hr BETWEEN 24 AND 96 GROUP BY 1, 2
),
in_cum AS (
  SELECT bk.stay_id, bk.bin_end_hr,
         COALESCE(SUM(CASE
           WHEN i.endtime > i.starttime THEN i.amount * GREATEST(0.0, LEAST(i.end_hr, bk.bin_end_hr) - GREATEST(i.start_hr, 0.0)) / (i.end_hr - i.start_hr)
           WHEN i.start_hr >= 0 AND i.start_hr < bk.bin_end_hr THEN i.amount ELSE 0.0 END), 0.0) AS cum_in_ml
  FROM bk LEFT JOIN inp_shock i ON i.stay_id = bk.stay_id AND i.amountuom='ml' AND i.amount > 0 AND i.amount < 20000
   AND i.start_hr < bk.bin_end_hr AND GREATEST(i.end_hr, i.start_hr+0.001) > 0
  WHERE bk.bin_end_hr BETWEEN 24 AND 96 GROUP BY 1, 2
)
SELECT bk.stay_id, bk.bin_end_hr, rf.first_rrt_hr, lf.first_loop_hr,
       ic.cum_in_ml, oc.cum_out_ml, (ic.cum_in_ml - oc.cum_out_ml) AS corrected_bal, oc.n_out
FROM bk LEFT JOIN rrt_first rf USING (stay_id) LEFT JOIN loop_first lf USING (stay_id)
JOIN in_cum ic USING (stay_id, bin_end_hr) JOIN out_cum oc USING (stay_id, bin_end_hr);

CREATE OR REPLACE TABLE mimic_nee_sum_6h AS
WITH vaso_seg AS (
  SELECT stay_id, GREATEST(0.0, start_hr) AS s_hr, LEAST(168.0, GREATEST(end_hr, start_hr + 0.05)) AS e_hr,
    CASE WHEN itemid IN (221906,221289,229617) AND rateuom='mcg/kg/min' THEN rate
         WHEN itemid IN (221749,229630,229631,229632) AND rateuom='mcg/kg/min' THEN rate/10.0
         WHEN itemid=221662 AND rateuom='mcg/kg/min' THEN rate/100.0
         WHEN itemid=222315 THEN CASE WHEN rateuom='units/min' THEN rate*2.5 ELSE (rate/60.0)*2.5 END
         ELSE 0.05 END AS nee_rate
  FROM inp_shock WHERE itemid IN (221906,221289,229617,221662,221749,229630,229631,229632,222315)
    AND COALESCE(amount, 0) > 0 AND start_hr < 168 AND end_hr > 0
),
ticks AS (SELECT UNNEST(range(0, 672)) * 0.25 AS t_hr),
slice_sum AS (SELECT v.stay_id, t.t_hr, SUM(v.nee_rate) AS sum_nee FROM vaso_seg v JOIN ticks t ON t.t_hr >= v.s_hr AND t.t_hr < v.e_hr GROUP BY 1, 2)
SELECT stay_id, CAST(FLOOR(t_hr / 6.0) * 6 + 6 AS INT) AS bin_end_hr, MAX(sum_nee) AS max_sum_nee FROM slice_sum GROUP BY 1, 2;

CREATE OR REPLACE TABLE mimic_grid_unified AS
WITH bk AS (SELECT DISTINCT stay_id FROM inp_shock),
g_all AS (
  SELECT b.stay_id, t.hr AS bin_end_hr, COALESCE(ns.max_sum_nee, 0.0) AS max_sum_nee
  FROM bk b CROSS JOIN (SELECT UNNEST(range(6, 174, 6)) AS hr) t
  LEFT JOIN mimic_nee_sum_6h ns ON ns.stay_id = b.stay_id AND ns.bin_end_hr = t.hr
)
SELECT g.stay_id, g.bin_end_hr, g.max_sum_nee,
       LAG(g.max_sum_nee, 1) OVER (PARTITION BY g.stay_id ORDER BY g.bin_end_hr) AS prev_sum_nee,
       g0.first_rrt_hr, g0.first_loop_hr, g0.corrected_bal, g0.n_out
FROM g_all g LEFT JOIN grid_6h g0 USING (stay_id, bin_end_hr);

CREATE OR REPLACE TABLE chart_cache AS
WITH cand_bounds AS (
  SELECT g.stay_id, MIN(c.intime + g.bin_end_hr*INTERVAL '1 hour') - INTERVAL '24 hours' AS t_lo,
         MAX(c.intime + g.bin_end_hr*INTERVAL '1 hour') + INTERVAL '48 hours' AS t_hi
  FROM mimic_grid_unified g JOIN base_icu c USING (stay_id)
  WHERE g.bin_end_hr BETWEEN 24 AND 96 AND g.corrected_bal >= 2500 AND g.max_sum_nee <= 0.10 GROUP BY 1
)
SELECT ch.stay_id, CAST(ch.charttime AS TIMESTAMP) AS charttime, CAST(ch.storetime AS TIMESTAMP) AS storetime, ch.itemid, ch.valuenum
FROM read_csv_auto('{r}icu/chartevents.csv.gz') ch JOIN cand_bounds sb ON ch.stay_id = sb.stay_id
WHERE ch.itemid IN (220052,220181,225312,220045,220210,224690,220277,223835,220339,224700,220074,220739,223900,223901)
  AND ch.valuenum IS NOT NULL AND CAST(ch.charttime AS TIMESTAMP) BETWEEN sb.t_lo AND sb.t_hi;
""")

print("[01] 4/4 Selecting common T0 (measured lactate <2.5, MAP >=65, summed NEE <=0.10, balance >=2.5 L)...", flush=True)
con.execute("""
CREATE OR REPLACE TABLE mimic_unified_broad AS
WITH cand AS (
  SELECT g.*, c.subject_id, c.hadm_id, c.first_careunit, c.intime, c.outtime, c.los,
         c.gender, c.anchor_age, c.dod, c.deathtime, c.chf, c.ckd, c.cirrhosis, c.sepsis_dx,
         c.intime + g.bin_end_hr * INTERVAL '1 hour' AS t0,
         (SELECT arg_max(l.valuenum, struct_pack(ct:=l.charttime, st:=l.storetime)) FROM lac_shock l
          WHERE l.stay_id=g.stay_id AND l.charttime >= (c.intime + g.bin_end_hr*INTERVAL '1 hour') - INTERVAL '24 hours'
            AND l.charttime < (c.intime + g.bin_end_hr*INTERVAL '1 hour') AND l.storetime <= (c.intime + g.bin_end_hr*INTERVAL '1 hour')) AS lac_24h,
         EXISTS(SELECT 1 FROM proc_shock v WHERE v.stay_id=g.stay_id AND v.itemid=225792 AND v.start_hr < g.bin_end_hr AND v.end_hr > g.bin_end_hr) AS proc_vent_at_t0
  FROM mimic_grid_unified g JOIN base_icu c USING (stay_id) JOIN (SELECT DISTINCT stay_id, first_vaso_hr FROM inp_shock) s USING (stay_id)
  WHERE g.bin_end_hr BETWEEN 24 AND 96 AND g.bin_end_hr < c.los * 24.0 AND s.first_vaso_hr < g.bin_end_hr
    AND (g.first_rrt_hr IS NULL OR g.first_rrt_hr > g.bin_end_hr) AND (g.first_loop_hr IS NULL OR g.first_loop_hr >= g.bin_end_hr)
    AND g.max_sum_nee <= 0.10 AND g.max_sum_nee <= COALESCE(g.prev_sum_nee, 999) AND g.corrected_bal >= 2500 AND g.n_out > 0
    AND (c.deathtime IS NULL OR c.deathtime > c.intime + g.bin_end_hr * INTERVAL '1 hour')
    AND c.outtime > c.intime + g.bin_end_hr * INTERVAL '1 hour'
),
map_vent AS (
  SELECT a.stay_id, a.bin_end_hr,
         arg_max(ch.valuenum, struct_pack(ct:=ch.charttime, st:=ch.storetime, art:=(ch.itemid IN (220052,225312)), tie:=-ch.valuenum))
           FILTER (WHERE ch.itemid IN (220052,220181,225312) AND ch.valuenum BETWEEN 20 AND 180 AND ch.charttime >= a.t0 - INTERVAL '6 hours') AS map_latest,
         BOOL_OR(ch.itemid IN (220339,224700,223835) AND ch.charttime >= a.t0 - INTERVAL '12 hours') AS has_vent_setting_12h
  FROM cand a JOIN chart_cache ch ON ch.stay_id=a.stay_id AND ch.charttime>=a.t0-INTERVAL '12 hours' AND ch.charttime<a.t0 AND ch.storetime<=a.t0
  GROUP BY 1, 2
)
SELECT a.*, mv.map_latest, (a.proc_vent_at_t0 AND COALESCE(mv.has_vent_setting_12h, FALSE)) AS active_inv_vent_t0,
       COALESCE(a.first_loop_hr >= a.bin_end_hr AND a.first_loop_hr < a.bin_end_hr + 24
         AND a.intime + a.first_loop_hr*INTERVAL '1 hour' < a.outtime
         AND (a.deathtime IS NULL OR a.intime + a.first_loop_hr*INTERVAL '1 hour' < a.deathtime), FALSE) AS early_obs
FROM cand a JOIN map_vent mv USING (stay_id, bin_end_hr)
WHERE mv.map_latest >= 65 AND a.lac_24h IS NOT NULL AND a.lac_24h < 2.5
QUALIFY ROW_NUMBER() OVER (PARTITION BY a.stay_id ORDER BY a.bin_end_hr) = 1;
""")
n = con.execute("SELECT COUNT(*) FROM mimic_unified_broad").fetchone()[0]
print(f"[01] Built mimic_unified_broad (N={n}) in {time.time()-t0_wall:.1f}s")
con.close()
