"""04. Extract eICU-CRD v2.0 stabilized post-shock cohort, features, and outcomes.

Requires environment variable EICU_DIR pointing to the eICU-CRD v2.0 directory.
Produces DuckDB tables: eicu_base, eicu_vaso, eicu_shock_ids, eicu_io, eicu_diur,
eicu_labs, eicu_vent_ep, eicu_grid, eicu_cohort_broad, and eicu_analytic.
"""

import time
from config import open_db, require_dir

t0_wall = time.time()
e = require_dir("EICU_DIR")
con = open_db("eicu_deresus.duckdb")

print("[04] 1/4 Building base eICU stays, exclusions (cardiac surgery, ESRD), and comorbidities...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE eicu_base AS
WITH p AS (
  SELECT patientunitstayid, patienthealthsystemstayid, uniquepid, hospitalid, unittype,
         apacheadmissiondx, gender,
         CASE WHEN age = '> 89' THEN 90.0 ELSE TRY_CAST(age AS DOUBLE) END AS age_num,
         unitdischargeoffset / 60.0 AS icu_los_hr, hospitaldischargeoffset / 60.0 AS hosp_los_hr,
         lower(COALESCE(unitdischargestatus,'')) = 'expired' AS icu_exp,
         lower(COALESCE(hospitaldischargestatus,'')) = 'expired' AS hosp_exp,
         upper(trim(COALESCE(hospitaldischargelocation,''))) AS hosp_dest,
         ROW_NUMBER() OVER (PARTITION BY uniquepid ORDER BY patienthealthsystemstayid, unitvisitnumber, patientunitstayid) AS rn
  FROM read_csv_auto('{e}patient.csv.gz')
),
aps AS (
  SELECT patientunitstayid, MAX(intubated) AS aps_intub, MAX(vent) AS aps_vent, MAX(dialysis) AS aps_dial,
         MAX(CASE WHEN eyes>0 AND motor>0 AND verbal>0 THEN eyes+motor+verbal END) AS gcs_aps
  FROM read_csv_auto('{e}apacheApsVar.csv.gz') GROUP BY 1
),
ap4 AS (
  SELECT patientunitstayid, MAX(CASE WHEN apachescore > 0 THEN apachescore END) AS apache4
  FROM read_csv_auto('{e}apachePatientResult.csv.gz') WHERE apacheversion='IVa' GROUP BY 1
),
dx AS (
  SELECT patientunitstayid,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(end stage renal|esrd|chronic dialysis|hemodialysis).*' OR COALESCE(icd9code,'') LIKE '%585.6%' THEN 1 ELSE 0 END) AS esrd_dx,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(congestive heart failure|chf|heart failure).*' THEN 1 ELSE 0 END) AS chf,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(chronic renal|chronic kidney).*' THEN 1 ELSE 0 END) AS ckd,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(cirrhosis|hepatic failure).*' THEN 1 ELSE 0 END) AS cirrhosis,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(sepsis|septic shock).*' THEN 1 ELSE 0 END) AS sepsis_dx,
    MAX(CASE WHEN lower(diagnosisstring) SIMILAR TO '.*(cabg|valve replacement|cardiac surgery|bypass graft).*' THEN 1 ELSE 0 END) AS csurg_dx
  FROM read_csv_auto('{e}diagnosis.csv.gz', ignore_errors=true) GROUP BY 1
)
SELECT p.*, COALESCE(aps.aps_intub,0) AS aps_intub, COALESCE(aps.aps_vent,0) AS aps_vent, aps.gcs_aps, ap4.apache4,
       COALESCE(dx.chf,0) AS chf, COALESCE(dx.ckd,0) AS ckd, COALESCE(dx.cirrhosis,0) AS cirrhosis, COALESCE(dx.sepsis_dx,0) AS sepsis_dx,
       (p.unittype IN ('CSICU','CTICU') OR COALESCE(dx.csurg_dx,0)=1
        OR lower(COALESCE(p.apacheadmissiondx,'')) SIMILAR TO '.*(cabg|valve|cardiac surgery|open heart|bypass graft|aortic aneurysm, thoracic).*') AS is_csurg,
       (COALESCE(aps.aps_dial,0)=1 OR COALESCE(dx.esrd_dx,0)=1) AS is_esrd
FROM p LEFT JOIN aps USING (patientunitstayid) LEFT JOIN ap4 USING (patientunitstayid) LEFT JOIN dx USING (patientunitstayid)
WHERE p.rn = 1 AND p.age_num >= 18 AND p.icu_los_hr >= 24.0;
""")

print("[04] 2/4 Filtering vasopressors, intake/output, IV loop diuretics, labs, and ventilation...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE eicu_vaso AS
SELECT i.patientunitstayid, i.infusionoffset / 60.0 AS hr, lower(i.drugname) AS drugname, TRY_CAST(i.drugrate AS DOUBLE) AS drugrate
FROM read_csv_auto('{e}infusionDrug.csv.gz', ignore_errors=true) i JOIN eicu_base b USING (patientunitstayid)
WHERE NOT b.is_csurg AND NOT b.is_esrd AND i.infusionoffset BETWEEN -360 AND 14*24*60
  AND lower(i.drugname) SIMILAR TO '.*(norepi|levophed|epinephr|vasopress|phenylephr|neosynephr|dopamin).*'
  AND COALESCE(TRY_CAST(i.drugrate AS DOUBLE), 1.0) > 0;

CREATE OR REPLACE TABLE eicu_shock_ids AS
SELECT patientunitstayid, MIN(hr) AS first_vaso_hr FROM eicu_vaso WHERE hr <= 48 GROUP BY 1;

CREATE OR REPLACE TABLE eicu_io AS
WITH raw_io AS (
  SELECT io.patientunitstayid, io.intakeoutputoffset / 60.0 AS hr,
         MAX(COALESCE(io.intaketotal,0)) AS in_ml, MAX(COALESCE(io.outputtotal,0)) AS out_ml, MAX(ABS(COALESCE(io.dialysistotal,0))) AS dial_abs,
         SUM(CASE WHEN lower(COALESCE(io.cellpath,'')) LIKE '%output|urine%' OR lower(COALESCE(io.celllabel,'')) LIKE '%urine%'
                  THEN CASE WHEN io.cellvaluenumeric BETWEEN 0 AND 10000 THEN io.cellvaluenumeric ELSE 0 END ELSE 0 END) AS urine_ml
  FROM read_csv_auto('{e}intakeOutput.csv.gz', ignore_errors=true) io JOIN eicu_shock_ids s USING (patientunitstayid)
  WHERE io.intakeoutputoffset BETWEEN 0 AND 14*24*60 GROUP BY 1, 2
)
SELECT * FROM raw_io WHERE in_ml BETWEEN 0 AND 20000 AND out_ml BETWEEN 0 AND 20000;

CREATE OR REPLACE TABLE eicu_diur AS
SELECT i.patientunitstayid, i.infusionoffset / 60.0 AS hr FROM read_csv_auto('{e}infusionDrug.csv.gz', ignore_errors=true) i
JOIN eicu_shock_ids s USING (patientunitstayid)
WHERE i.infusionoffset BETWEEN -360 AND 14*24*60 AND lower(i.drugname) SIMILAR TO '.*(furosem|lasix|bumetan|bumex).*'
UNION ALL
SELECT m.patientunitstayid, m.drugstartoffset / 60.0 AS hr FROM read_csv_auto('{e}medication.csv.gz', ignore_errors=true) m
JOIN eicu_shock_ids s USING (patientunitstayid)
WHERE m.drugstartoffset BETWEEN -360 AND 14*24*60 AND COALESCE(m.drugordercancelled,'No') != 'Yes'
  AND lower(m.drugname) SIMILAR TO '.*(furosem|lasix|bumetan|bumex|torsemid).*'
  AND (lower(COALESCE(m.routeadmin,'')) SIMILAR TO '.*(iv|intraven|inj|push|piggy|bolus).*' OR lower(m.drugname) SIMILAR TO '.*(inj|iv|soln|vial).*');

CREATE OR REPLACE TABLE eicu_labs AS
SELECT l.patientunitstayid, l.labresultoffset / 60.0 AS hr, lower(l.labname) AS labname, l.labresult AS val
FROM read_csv_auto('{e}lab.csv.gz', ignore_errors=true) l JOIN eicu_shock_ids s USING (patientunitstayid)
WHERE l.labresultoffset BETWEEN -48*60 AND 14*24*60 AND l.labresult IS NOT NULL AND l.labresult > 0
  AND lower(l.labname) IN ('creatinine','lactate','potassium','sodium','bun','bicarbonate','hco3','albumin','platelets x 1000','total bilirubin');

CREATE OR REPLACE TABLE eicu_vent_ep AS
SELECT r.patientunitstayid, r.ventstartoffset / 60.0 AS vs_hr,
       CASE WHEN r.ventendoffset > r.ventstartoffset THEN r.ventendoffset / 60.0 ELSE NULL END AS ve_hr,
       r.respcarestatusoffset / 60.0 AS rc_hr, lower(COALESCE(r.airwaytype,'')) AS airway
FROM read_csv_auto('{e}respiratoryCare.csv.gz', ignore_errors=true) r JOIN eicu_shock_ids s USING (patientunitstayid)
WHERE r.ventstartoffset > 0 OR lower(COALESCE(r.airwaytype,'')) SIMILAR TO '.*(ett|endotrach|trach).*';
""")

print("[04] 3/4 Building 6h fluid/vasopressor grid and selecting common T0...", flush=True)
con.execute("""
CREATE OR REPLACE TABLE eicu_grid AS
WITH bk AS (SELECT s.patientunitstayid, b.hr AS bin_end_hr FROM eicu_shock_ids s CROSS JOIN (SELECT UNNEST(range(6, 174, 6)) AS hr) b),
io6 AS (
  SELECT patientunitstayid, CAST(FLOOR(hr/6.0)*6+6 AS INT) AS bin_end_hr,
         SUM(in_ml) AS in_ml, SUM(out_ml) AS out_ml, SUM(urine_ml) AS uo_ml, MAX(CASE WHEN dial_abs>0 THEN 1 ELSE 0 END) AS dial_flag
  FROM eicu_io WHERE hr >= 0 AND hr < 168 GROUP BY 1, 2
),
v6 AS (SELECT patientunitstayid, CAST(FLOOR(hr/6.0)*6+6 AS INT) AS bin_end_hr, COUNT(*) AS vaso_n FROM eicu_vaso WHERE hr >= 0 AND hr < 168 GROUP BY 1, 2),
dial_f AS (SELECT patientunitstayid, MIN(bin_end_hr) AS first_dial_hr FROM io6 WHERE dial_flag=1 GROUP BY 1),
diur_f AS (SELECT patientunitstayid, MIN(hr) AS first_diur_hr FROM eicu_diur GROUP BY 1)
SELECT bk.patientunitstayid, bk.bin_end_hr, COALESCE(io.in_ml,0) - COALESCE(io.out_ml,0) AS net_ml,
       SUM(COALESCE(io.in_ml,0) - COALESCE(io.out_ml,0)) OVER (PARTITION BY bk.patientunitstayid ORDER BY bk.bin_end_hr) AS cum_fb_ml,
       SUM(COALESCE(io.out_ml,0)) OVER (PARTITION BY bk.patientunitstayid ORDER BY bk.bin_end_hr) AS cum_out_ml,
       COALESCE(io.uo_ml,0) AS uo_6h, COALESCE(v.vaso_n,0) AS vaso_n,
       LAG(COALESCE(v.vaso_n,0),1) OVER (PARTITION BY bk.patientunitstayid ORDER BY bk.bin_end_hr) AS prev_vaso_n,
       df.first_dial_hr, dr.first_diur_hr
FROM bk LEFT JOIN io6 io USING (patientunitstayid, bin_end_hr) LEFT JOIN v6 v USING (patientunitstayid, bin_end_hr)
LEFT JOIN dial_f df USING (patientunitstayid) LEFT JOIN diur_f dr USING (patientunitstayid);

CREATE OR REPLACE TABLE eicu_cohort_broad AS
WITH cand AS (
  SELECT g.*, b.patienthealthsystemstayid, b.hospitalid, b.unittype, b.gender, b.age_num,
         b.icu_los_hr, b.hosp_los_hr, b.icu_exp, b.hosp_exp, b.hosp_dest,
         b.aps_intub, b.aps_vent, b.gcs_aps, b.apache4, b.chf, b.ckd, b.cirrhosis, b.sepsis_dx,
         (SELECT arg_max(l.val, l.hr) FROM eicu_labs l WHERE l.patientunitstayid=g.patientunitstayid AND l.labname='lactate' AND l.hr>=g.bin_end_hr-24 AND l.hr<g.bin_end_hr) AS lac_24h,
         (b.aps_intub = 1 OR EXISTS(SELECT 1 FROM eicu_vent_ep ve WHERE ve.patientunitstayid=g.patientunitstayid AND ve.vs_hr<=g.bin_end_hr AND COALESCE(ve.ve_hr,9999)>g.bin_end_hr)) AS inv_vent_at_t0
  FROM eicu_grid g JOIN eicu_base b USING (patientunitstayid) JOIN eicu_shock_ids s USING (patientunitstayid)
  WHERE g.bin_end_hr BETWEEN 24 AND 96 AND g.bin_end_hr < b.icu_los_hr AND s.first_vaso_hr < g.bin_end_hr
    AND g.cum_fb_ml >= 2500 AND g.cum_out_ml > 0 AND g.vaso_n = 0
    AND (g.first_dial_hr IS NULL OR g.first_dial_hr > g.bin_end_hr)
    AND (g.first_diur_hr IS NULL OR g.first_diur_hr >= g.bin_end_hr)
)
SELECT *, (first_diur_hr IS NOT NULL AND first_diur_hr >= bin_end_hr AND first_diur_hr < LEAST(bin_end_hr + 24.0, icu_los_hr)) AS early_obs
FROM cand WHERE COALESCE(lac_24h, 0) < 2.5
QUALIFY ROW_NUMBER() OVER (PARTITION BY patientunitstayid ORDER BY bin_end_hr) = 1;
""")

print("[04] 4/4 Building eICU-CRD baseline features and dual-stay outcomes...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE eicu_analytic AS
WITH all_stays AS (
  SELECT patienthealthsystemstayid, patientunitstayid, hospitaladmitoffset/60.0 AS ha_hr,
         unitdischargeoffset/60.0 AS ud_hr, hospitaldischargeoffset/60.0 AS hd_hr
  FROM read_csv_auto('{e}patient.csv.gz')
),
idx_ha AS (SELECT patientunitstayid, hospitaladmitoffset/60.0 AS c_ha_hr FROM read_csv_auto('{e}patient.csv.gz')),
lbase AS (
  SELECT c.patientunitstayid,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='creatinine') AS cr_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='potassium') AS k_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='sodium') AS na_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='bun') AS bun_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname IN ('bicarbonate','hco3')) AS hco3_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='albumin') AS alb_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='platelets x 1000') AS plt_base,
    arg_max(l.val, l.hr) FILTER (WHERE l.labname='total bilirubin') AS bili_base
  FROM eicu_cohort_broad c LEFT JOIN eicu_labs l ON l.patientunitstayid=c.patientunitstayid AND l.hr>=c.bin_end_hr-48 AND l.hr<c.bin_end_hr GROUP BY 1
),
uo_base AS (
  SELECT c.patientunitstayid,
    COALESCE(SUM(g.uo_6h) FILTER (WHERE g.bin_end_hr = c.bin_end_hr), 0) AS uo_pre6h,
    COALESCE(SUM(g.uo_6h) FILTER (WHERE g.bin_end_hr > c.bin_end_hr - 24 AND g.bin_end_hr <= c.bin_end_hr), 0) AS uo_pre24h
  FROM eicu_cohort_broad c LEFT JOIN eicu_grid g USING (patientunitstayid) GROUP BY 1
),
outc AS (
  SELECT c.patientunitstayid,
    (c.hosp_exp AND c.hosp_los_hr <= c.bin_end_hr + 168.0) OR (c.icu_exp AND c.icu_los_hr <= c.bin_end_hr + 168.0) AS dead_7d,
    (c.hosp_exp AND c.hosp_los_hr <= c.bin_end_hr + 24.0) OR (c.icu_exp AND c.icu_los_hr <= c.bin_end_hr + 24.0) AS dead_24h,
    CASE WHEN c.icu_exp AND c.icu_los_hr <= c.bin_end_hr + 24.0 THEN c.icu_los_hr
         WHEN c.hosp_exp AND c.hosp_los_hr <= c.bin_end_hr + 24.0 THEN c.hosp_los_hr ELSE NULL END AS death_hr_24,
    (c.icu_los_hr > c.bin_end_hr + 168.0
     OR EXISTS(SELECT 1 FROM all_stays s WHERE s.patienthealthsystemstayid=c.patienthealthsystemstayid AND s.patientunitstayid<>c.patientunitstayid
               AND (ih.c_ha_hr - s.ha_hr) <= c.bin_end_hr + 168.0 AND (ih.c_ha_hr - s.ha_hr + s.ud_hr) > c.bin_end_hr + 168.0)) AS in_icu_d7,
    (c.hosp_los_hr <= c.bin_end_hr + 168.0 AND c.hosp_dest IN ('OTHER HOSPITAL','OTHER EXTERNAL','')) AS ext_fac_d7,
    (c.hosp_los_hr <= c.bin_end_hr + 168.0 AND c.hosp_dest LIKE '%HOSPICE%') AS hospice_d7,
    (c.first_dial_hr IS NOT NULL AND c.first_dial_hr > c.bin_end_hr AND c.first_dial_hr <= c.bin_end_hr + 168.0) AS new_dial_7d,
    EXISTS(SELECT 1 FROM eicu_grid g WHERE g.patientunitstayid=c.patientunitstayid AND g.bin_end_hr>c.bin_end_hr AND g.bin_end_hr<=c.bin_end_hr+48 AND g.vaso_n>0) AS rebound_48h,
    (SELECT MAX(l.val) FROM eicu_labs l WHERE l.patientunitstayid=c.patientunitstayid AND l.labname='creatinine' AND l.hr>c.bin_end_hr AND l.hr<=c.bin_end_hr+168.0) AS cr_max_7d,
    (SELECT MIN(l.val) FROM eicu_labs l WHERE l.patientunitstayid=c.patientunitstayid AND l.labname='potassium' AND l.hr>c.bin_end_hr AND l.hr<=c.bin_end_hr+168.0) AS k_min_7d
  FROM eicu_cohort_broad c JOIN idx_ha ih USING (patientunitstayid)
)
SELECT c.*, lb.* EXCLUDE (patientunitstayid), ub.* EXCLUDE (patientunitstayid), oc.* EXCLUDE (patientunitstayid),
       CASE WHEN oc.dead_7d THEN 'dead' WHEN oc.in_icu_d7 THEN 'in_icu' WHEN oc.ext_fac_d7 THEN 'external_facility' ELSE 'alive_out_icu' END AS day7_state
FROM eicu_cohort_broad c LEFT JOIN lbase lb USING (patientunitstayid) LEFT JOIN uo_base ub USING (patientunitstayid) LEFT JOIN outc oc USING (patientunitstayid);
""")
print(f"[04] Built eicu_analytic in {time.time()-t0_wall:.1f}s")
con.close()
