"""03. Extract AmsterdamUMCdb v1.0.2 stabilized post-shock cohort, features, and outcomes.

Requires environment variable AUMC_DIR pointing to AmsterdamUMCdb v1.0.2 directory.
Produces DuckDB tables: aumc_base, aumc_drugs, aumc_shock_ids, aumc_proc,
aumc_num_cache, aumc_vent_modes, aumc_nee_sum_6h, aumc_grid_unified, and aumc_unified_broad.
"""

import time
from config import open_db, require_dir

t0_wall = time.time()
a = require_dir("AUMC_DIR")
con = open_db("aumc_deresus.duckdb")

print("[03] 1/4 Loading admissions, drugitems, processitems, and ventilator modes...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE aumc_base AS
SELECT admissionid, patientid, agegroup, gender, weightgroup, specialty, urgency, origin, destination,
       admittedat, dischargedat, lengthofstay AS los_hr, dateofdeath,
       (lower(COALESCE(specialty,'')) LIKE '%cardiochir%') AS is_csurg
FROM read_csv_auto('{a}admissions.csv')
WHERE admissioncount = 1 AND lengthofstay >= 24;

CREATE OR REPLACE TABLE aumc_drugs AS
SELECT d.admissionid, d.itemid, d.ordercategory,
       (d.start - b.admittedat) / 3600000.0 AS start_hr,
       (d.stop - b.admittedat) / 3600000.0 AS stop_hr,
       d.duration, d.fluidin, d.solutionadministered, d.rate, d.dose, d.doserateperkg, d.administered
FROM read_csv('{a}drugitems.csv', auto_detect=true, ignore_errors=true, encoding='latin-1') d
JOIN aumc_base b USING (admissionid)
WHERE NOT b.is_csurg AND (d.start - b.admittedat) BETWEEN -6*3600000 AND 14*24*3600000
  AND (d.itemid IN (7229,7179,6818,19929,7244,7135,6882) OR COALESCE(d.fluidin,0) > 0);

CREATE OR REPLACE TABLE aumc_shock_ids AS
SELECT admissionid, MIN(start_hr) AS first_vaso_hr
FROM aumc_drugs WHERE itemid IN (7229,7179,6818,19929) AND start_hr <= 48 GROUP BY 1;

CREATE OR REPLACE TABLE aumc_proc AS
SELECT p.admissionid, p.itemid, lower(COALESCE(p.item,'')) AS item,
       (p.start - b.admittedat) / 3600000.0 AS start_hr, (p.stop - b.admittedat) / 3600000.0 AS stop_hr
FROM read_csv('{a}processitems.csv', auto_detect=true, ignore_errors=true, encoding='latin-1') p
JOIN aumc_shock_ids s USING (admissionid) JOIN aumc_base b USING (admissionid)
WHERE p.itemid IN (12634, 12635) OR lower(COALESCE(p.item,'')) SIMILAR TO '.*(cvvh|dialys|nierfunctie|rrt|crrt).*';

CREATE OR REPLACE TABLE aumc_vent_modes AS
SELECT l.admissionid, (l.measuredat - b.admittedat)/3600000.0 AS hr, l.itemid, l.valueid, l.value
FROM read_csv('{a}listitems.csv', auto_detect=true, ignore_errors=true, encoding='latin-1') l
JOIN aumc_shock_ids s USING (admissionid) JOIN aumc_base b USING (admissionid)
WHERE (l.itemid = 9534 AND l.valueid IN (1,2,3,4,5,6,7,8,9,10,11,12,13))
   OR (l.itemid = 6685 AND l.valueid IN (1,3,5,6,8,9,10,11,12,13,14,20,22))
   OR (l.itemid IN (12290,12347) AND l.valueid IN (2,3,4,5,6,7,8,9,10,11,12,13,14,15,18));
""")

print("[03] 2/4 Streaming numericitems.csv (fluid output, MAP, lactate, labs, urine)...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE aumc_num_cache AS
SELECT n.admissionid, n.itemid, n.unitid, (n.measuredat - b.admittedat) / 3600000.0 AS hr, n.value, n.fluidout
FROM read_csv('{a}numericitems.csv',
  columns={{'admissionid':'BIGINT','itemid':'INTEGER','item':'VARCHAR','tag':'VARCHAR','value':'DOUBLE',
            'unitid':'INTEGER','unit':'VARCHAR','comment':'VARCHAR','measuredat':'BIGINT','registeredat':'BIGINT',
            'registeredby':'VARCHAR','updatedat':'BIGINT','updatedby':'VARCHAR','islabresult':'INTEGER','fluidout':'DOUBLE'}},
  header=true, delim=',', quote='"', ignore_errors=true, encoding='latin-1') n
JOIN aumc_shock_ids s USING (admissionid) JOIN aumc_base b USING (admissionid)
WHERE (n.measuredat - b.admittedat) BETWEEN -48*3600000 AND 14*24*3600000
  AND ((n.fluidout IS NOT NULL AND n.fluidout <> 0)
    OR n.itemid IN (6642,6679,8843, 10053,6837,9580, 6836,9941,14216, 6835,9556,9927,10285,
                    6840,9555,9924,10284, 9964,6797,10409,14252, 6813,9945,
                    7433,9996,21214, 6699,12279,12369,16246, 8794,8796,8798,8800,8803,10743,10745,19921,19922));
""")

print("[03] 3/4 Building 6h time-proportional fluid grid & concurrent summed NEE...", flush=True)
con.execute("""
CREATE OR REPLACE TABLE aumc_nee_sum_6h AS
WITH wt AS (
  SELECT admissionid, CASE weightgroup WHEN '59-' THEN 55.0 WHEN '60-69' THEN 65.0 WHEN '70-79' THEN 75.0
    WHEN '80-89' THEN 85.0 WHEN '90-99' THEN 95.0 WHEN '100-109' THEN 105.0 WHEN '110+' THEN 115.0 ELSE 75.0 END AS wt_kg
  FROM aumc_base
),
vaso_seg AS (
  SELECT d.admissionid, GREATEST(0.0, d.start_hr) AS s_hr, LEAST(168.0, GREATEST(d.stop_hr, d.start_hr + 0.05)) AS e_hr,
    CASE WHEN d.itemid IN (7229,6818) THEN (COALESCE(NULLIF(d.dose,0), d.administered/GREATEST(d.duration/60.0,0.05))*1000.0)/(60.0*w.wt_kg)
         WHEN d.itemid = 7179 THEN ((COALESCE(NULLIF(d.dose,0), d.administered/GREATEST(d.duration/60.0,0.05))*1000.0)/(60.0*w.wt_kg))/100.0
         WHEN d.itemid = 19929 THEN ((COALESCE(NULLIF(d.dose,0), d.administered/GREATEST(d.duration/60.0,0.05))*1000.0)/(60.0*w.wt_kg))/10.0
         ELSE 0.0 END AS nee_rate
  FROM aumc_drugs d JOIN wt w USING (admissionid)
  WHERE d.itemid IN (7229,7179,6818,19929) AND COALESCE(d.dose, d.administered, 0) > 0 AND d.start_hr < 168 AND d.stop_hr > 0
),
ticks AS (SELECT UNNEST(range(0, 672)) * 0.25 AS t_hr),
slice_sum AS (SELECT v.admissionid, t.t_hr, SUM(v.nee_rate) AS sum_nee FROM vaso_seg v JOIN ticks t ON t.t_hr >= v.s_hr AND t.t_hr < v.e_hr GROUP BY 1, 2)
SELECT admissionid, CAST(FLOOR(t_hr / 6.0) * 6 + 6 AS INT) AS bin_end_hr, MAX(sum_nee) AS max_sum_nee FROM slice_sum GROUP BY 1, 2;

CREATE OR REPLACE TABLE aumc_grid_unified AS
WITH bk AS (SELECT s.admissionid, t.hr AS bin_end_hr FROM aumc_shock_ids s CROSS JOIN (SELECT UNNEST(range(6, 174, 6)) AS hr) t),
rrt_f AS (SELECT admissionid, MIN(start_hr) AS first_rrt_hr FROM aumc_proc WHERE itemid NOT IN (12634,12635) GROUP BY 1),
loop_f AS (SELECT admissionid, MIN(start_hr) AS first_loop_hr FROM aumc_drugs WHERE itemid IN (7244,7135,6882) AND lower(COALESCE(ordercategory,'')) NOT LIKE '%niet iv%' AND start_hr >= -6 GROUP BY 1),
in_cum AS (
  SELECT bk.admissionid, bk.bin_end_hr,
    COALESCE(SUM(CASE WHEN d.stop_hr > d.start_hr THEN d.fluidin * GREATEST(0.0, LEAST(d.stop_hr, bk.bin_end_hr) - GREATEST(d.start_hr, 0.0)) / (d.stop_hr - d.start_hr)
                      WHEN d.start_hr >= 0 AND d.start_hr < bk.bin_end_hr THEN d.fluidin ELSE 0.0 END), 0.0) AS cum_in_ml
  FROM bk LEFT JOIN aumc_drugs d ON d.admissionid=bk.admissionid AND COALESCE(d.fluidin,0)>0 AND d.fluidin<20000 AND d.start_hr<bk.bin_end_hr AND GREATEST(d.stop_hr, d.start_hr+0.001)>0
  WHERE bk.bin_end_hr BETWEEN 24 AND 144 GROUP BY 1, 2
),
out_cum AS (
  SELECT bk.admissionid, bk.bin_end_hr, COALESCE(SUM(n.fluidout), 0.0) AS cum_out_ml, COUNT(n.fluidout) AS n_out
  FROM bk LEFT JOIN aumc_num_cache n ON n.admissionid=bk.admissionid AND n.fluidout IS NOT NULL AND n.fluidout BETWEEN -5000 AND 10000 AND n.hr>=0 AND n.hr<bk.bin_end_hr
  WHERE bk.bin_end_hr BETWEEN 24 AND 144 GROUP BY 1, 2
),
bg AS (
  SELECT bk.admissionid, bk.bin_end_hr, COALESCE(ns.max_sum_nee, 0.0) AS max_sum_nee,
         LAG(COALESCE(ns.max_sum_nee, 0.0), 1) OVER (PARTITION BY bk.admissionid ORDER BY bk.bin_end_hr) AS prev_sum_nee,
         rf.first_rrt_hr, lf.first_loop_hr
  FROM bk LEFT JOIN aumc_nee_sum_6h ns USING (admissionid, bin_end_hr) LEFT JOIN rrt_f rf USING (admissionid) LEFT JOIN loop_f lf USING (admissionid)
)
SELECT bg.*, (ic.cum_in_ml - oc.cum_out_ml) AS corrected_bal, oc.n_out
FROM bg LEFT JOIN in_cum ic USING (admissionid, bin_end_hr) LEFT JOIN out_cum oc USING (admissionid, bin_end_hr);
""")

print("[03] 4/4 Selecting common T0 & building AmsterdamUMCdb analytic outcomes...", flush=True)
con.execute(f"""
CREATE OR REPLACE TABLE aumc_unified_broad AS
WITH all_adm AS (SELECT patientid, admissionid, admittedat, dischargedat, dateofdeath, destination FROM read_csv_auto('{a}admissions.csv')),
cand AS (
  SELECT g.*, b.patientid, b.agegroup, b.gender, b.weightgroup, b.specialty, b.urgency, b.los_hr, b.admittedat, b.dischargedat, b.dateofdeath, COALESCE(b.destination,'NULL') AS idx_dest,
         (SELECT arg_max(n.value, struct_pack(t:=n.hr, art:=(n.itemid IN (6642,8843)), tie:=-n.value)) FROM aumc_num_cache n WHERE n.admissionid=g.admissionid AND n.itemid IN (6642,6679,8843) AND n.value BETWEEN 20 AND 180 AND n.hr>=g.bin_end_hr-6 AND n.hr<g.bin_end_hr) AS map_latest,
         (SELECT arg_max(n.value, n.hr) FROM aumc_num_cache n WHERE n.admissionid=g.admissionid AND n.itemid IN (10053,6837,9580) AND n.value BETWEEN 0.1 AND 40 AND n.hr>=g.bin_end_hr-24 AND n.hr<g.bin_end_hr) AS lac_24h,
         EXISTS(SELECT 1 FROM aumc_proc p WHERE p.admissionid=g.admissionid AND p.itemid IN (12634,12635) AND p.start_hr<g.bin_end_hr AND p.stop_hr>g.bin_end_hr) AS airway_in_place,
         EXISTS(SELECT 1 FROM aumc_vent_modes m WHERE m.admissionid=g.admissionid AND m.hr>=g.bin_end_hr-12 AND m.hr<g.bin_end_hr) AS active_vent_mode_12h
  FROM aumc_grid_unified g JOIN aumc_base b USING (admissionid) JOIN aumc_shock_ids s USING (admissionid)
  WHERE g.bin_end_hr BETWEEN 24 AND 96 AND g.bin_end_hr < b.los_hr AND s.first_vaso_hr < g.bin_end_hr
    AND g.corrected_bal >= 2500 AND g.n_out > 0 AND g.max_sum_nee <= 0.10 AND g.max_sum_nee <= COALESCE(g.prev_sum_nee, 999)
    AND (g.first_rrt_hr IS NULL OR g.first_rrt_hr > g.bin_end_hr) AND (g.first_loop_hr IS NULL OR g.first_loop_hr >= g.bin_end_hr)
),
coh AS (
  SELECT *, (airway_in_place AND active_vent_mode_12h) AS active_inv_vent_t0,
         (first_loop_hr IS NOT NULL AND first_loop_hr >= bin_end_hr AND first_loop_hr < LEAST(bin_end_hr + 24.0, los_hr)) AS early_obs
  FROM cand WHERE map_latest >= 65 AND lac_24h IS NOT NULL AND lac_24h < 2.5
  QUALIFY ROW_NUMBER() OVER (PARTITION BY admissionid ORDER BY bin_end_hr) = 1
),
lb AS (
  SELECT c.admissionid,
    arg_max(n.value/88.4, n.hr) FILTER (WHERE n.itemid IN (6836,9941,14216) AND n.value BETWEEN 20 AND 2000) AS cr_base,
    arg_max(n.value, n.hr) FILTER (WHERE n.itemid IN (6835,9556,9927,10285) AND n.value BETWEEN 1.5 AND 9.0) AS k_base,
    arg_max(n.value, n.hr) FILTER (WHERE n.itemid IN (6840,9555,9924,10284) AND n.value BETWEEN 110 AND 180) AS na_base,
    arg_max(n.value, n.hr) FILTER (WHERE n.itemid IN (9964,6797,10409,14252) AND n.value BETWEEN 5 AND 1500) AS plt_base,
    arg_max(n.value, n.hr) FILTER (WHERE n.itemid IN (6813,9945) AND n.value BETWEEN 1 AND 800) AS bili_base,
    arg_max(CASE WHEN n.unitid=152 THEN n.value*7.5006 ELSE n.value END, n.hr) FILTER (WHERE n.itemid IN (7433,9996,21214) AND n.value > 0) AS pao2_base,
    arg_max(n.value, n.hr) FILTER (WHERE n.itemid IN (6699,12279,12369,16246) AND n.value BETWEEN 21 AND 100) AS fio2_base,
    COALESCE(SUM(n.value) FILTER (WHERE n.itemid IN (8794,8796,8798,8800,8803,10743,10745,19921,19922) AND n.hr>=c.bin_end_hr-6 AND n.value BETWEEN 0 AND 5000), 0) AS uo_pre6h,
    COALESCE(SUM(n.value) FILTER (WHERE n.itemid IN (8794,8796,8798,8800,8803,10743,10745,19921,19922) AND n.hr>=c.bin_end_hr-24 AND n.value BETWEEN 0 AND 5000), 0) AS uo_pre24h
  FROM coh c LEFT JOIN aumc_num_cache n ON n.admissionid=c.admissionid AND n.hr>=c.bin_end_hr-48 AND n.hr<c.bin_end_hr GROUP BY 1
)
SELECT c.*, lb.* EXCLUDE (admissionid),
  CASE WHEN lb.pao2_base>0 AND lb.fio2_base>0 THEN lb.pao2_base/(lb.fio2_base/100.0) END AS pf_base,
  ((c.dateofdeath IS NOT NULL AND (c.dateofdeath-c.admittedat)/3600000.0 <= c.bin_end_hr+168.0) OR (c.idx_dest='Overleden' AND c.los_hr <= c.bin_end_hr+168.0)) AS dead_7d,
  ((c.dateofdeath IS NOT NULL AND (c.dateofdeath-c.admittedat)/3600000.0 <= c.bin_end_hr+672.0) OR (c.idx_dest='Overleden' AND c.los_hr <= c.bin_end_hr+672.0)) AS dead_28d,
  (c.los_hr > c.bin_end_hr+168.0 OR EXISTS(SELECT 1 FROM all_adm a WHERE a.patientid=c.patientid AND a.admissionid<>c.admissionid AND a.admittedat<=c.admittedat+(c.bin_end_hr+168.0)*3600000 AND a.dischargedat>c.admittedat+(c.bin_end_hr+168.0)*3600000)) AS in_icu_d7,
  ((c.dateofdeath IS NOT NULL AND (c.dateofdeath-c.admittedat)/3600000.0 > c.bin_end_hr+168.0) OR EXISTS(SELECT 1 FROM all_adm a WHERE a.patientid=c.patientid AND (a.dischargedat-c.admittedat)/3600000.0 > c.bin_end_hr+168.0)) AS direct_post_d7_alive_proof,
  (c.first_rrt_hr IS NOT NULL AND c.first_rrt_hr > c.bin_end_hr AND c.first_rrt_hr <= c.bin_end_hr+168.0) AS new_rrt_7d,
  EXISTS(SELECT 1 FROM aumc_grid_unified g WHERE g.admissionid=c.admissionid AND g.bin_end_hr>c.bin_end_hr AND g.bin_end_hr<=c.bin_end_hr+48 AND g.max_sum_nee >= c.max_sum_nee+0.10) AS rebound_48h,
  (SELECT MAX(n.value/88.4) FROM aumc_num_cache n WHERE n.admissionid=c.admissionid AND n.itemid IN (6836,9941,14216) AND n.value BETWEEN 20 AND 2000 AND n.hr>c.bin_end_hr AND n.hr<=c.bin_end_hr+168.0) AS cr_max_7d,
  (SELECT MIN(n.value) FROM aumc_num_cache n WHERE n.admissionid=c.admissionid AND n.itemid IN (6835,9556,9927,10285) AND n.value BETWEEN 1.5 AND 9.0 AND n.hr>c.bin_end_hr AND n.hr<=c.bin_end_hr+168.0) AS k_min_7d
FROM coh c LEFT JOIN lb USING (admissionid);
""")
print(f"[03] Built aumc_unified_broad in {time.time()-t0_wall:.1f}s")
con.close()
