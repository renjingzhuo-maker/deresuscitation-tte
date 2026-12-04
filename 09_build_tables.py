"""09. Generate clinical baseline tables (broad and ventilated strata) across all three databases."""

import numpy as np
import pandas as pd
from config import RESULTS_DIR, ensure_dirs, open_db

ensure_dirs()


def med_iqr(s, dec=1):
    x = pd.to_numeric(s, errors="coerce").dropna()
    if len(x) == 0:
        return "—"
    q25, q50, q75 = np.quantile(x, [0.25, 0.5, 0.75])
    f = f"{{:.{dec}f}}"
    return f"{f.format(q50)} ({f.format(q25)}–{f.format(q75)})"


def n_pct(s):
    x = pd.to_numeric(s, errors="coerce").dropna()
    if len(x) == 0:
        return "—"
    n1 = int((x > 0).sum())
    return f"{n1} ({100.0 * n1 / len(x):.1f}%)"


def build_table1(df_m, df_a, df_e, out_csv):
    specs = [
        ("Age, years", lambda d: med_iqr(d["anchor_age"], 0), lambda d: "— (banded)", lambda d: med_iqr(d["age_num"], 0)),
        ("Male sex", lambda d: n_pct(d["gender"] == "M"), lambda d: n_pct(d["gender"] == "Man"), lambda d: n_pct(d["gender"] == "Male")),
        ("Time to stabilization T0, h", lambda d: med_iqr(d["bin_end_hr"], 0), lambda d: med_iqr(d["bin_end_hr"], 0), lambda d: med_iqr(d["bin_end_hr"], 0)),
        ("Cumulative fluid balance at T0, mL", lambda d: med_iqr(d["corrected_bal"], 0), lambda d: med_iqr(d["corrected_bal"], 0), lambda d: med_iqr(d["cum_fb_ml"], 0)),
        ("Invasive mechanical ventilation at T0", lambda d: n_pct(d["active_inv_vent_t0"]), lambda d: n_pct(d["active_inv_vent_t0"]), lambda d: n_pct(d["inv_vent_at_t0"])),
        ("Serum lactate (prior 24 h), mmol/L", lambda d: med_iqr(d["lac_24h"], 2), lambda d: med_iqr(d["lac_24h"], 2), lambda d: med_iqr(d["lac_24h"], 2)),
        ("Serum creatinine, mg/dL", lambda d: med_iqr(d["cr_base"], 2), lambda d: med_iqr(d["cr_base"], 2), lambda d: med_iqr(d["cr_base"], 2)),
        ("Serum potassium, mmol/L", lambda d: med_iqr(d["k_base"], 2), lambda d: med_iqr(d["k_base"], 2), lambda d: med_iqr(d["k_base"], 2)),
        ("Urine output (prior 24 h), mL", lambda d: med_iqr(d["uo_pre24h"], 0), lambda d: med_iqr(d["uo_pre24h"], 0), lambda d: med_iqr(d["uo_pre24h"], 0)),
        ("Sepsis diagnosis", lambda d: n_pct(d["sepsis_dx"]), lambda d: "NR", lambda d: n_pct(d["sepsis_dx"])),
        ("Heart failure", lambda d: n_pct(d["chf"]), lambda d: "NR", lambda d: n_pct(d["chf"])),
        ("Chronic kidney disease", lambda d: n_pct(d["ckd"]), lambda d: "NR", lambda d: n_pct(d["ckd"])),
        ("SOFA score at T0 (MIMIC-IV)", lambda d: med_iqr(d["sofa_t0"], 0), lambda d: "NR", lambda d: "NR"),
        ("APACHE IV score (eICU-CRD)", lambda d: "NR", lambda d: "NR", lambda d: med_iqr(d["apache4"], 0)),
        ("RASS score at T0 (MIMIC-IV)", lambda d: med_iqr(d["rass_base"], 1), lambda d: "NR", lambda d: "NR"),
        ("Active sedative infusion (MIMIC-IV)", lambda d: n_pct(d["sed_inf_base"]), lambda d: "NR", lambda d: "NR"),
        ("Spontaneous mode or SBT (MIMIC-IV)", lambda d: n_pct(d["spont_sbt_base"]), lambda d: "NR", lambda d: "NR"),
        ("24h furosemide-equivalent dose, mg", lambda d: med_iqr(d.loc[d["loop_dose_24h_mg"] > 0, "loop_dose_24h_mg"], 0), lambda d: med_iqr(d.loc[d["loop_dose_24h_mg"] > 0, "loop_dose_24h_mg"], 0), lambda d: "NR"),
    ]
    rows = []
    for label, fm, fa, fe in specs:
        rows.append({
            "Characteristic": label,
            "MIMIC_Early": fm(df_m[df_m["early_obs"]]), "MIMIC_Defer": fm(df_m[~df_m["early_obs"]]),
            "AUMC_Early": fa(df_a[df_a["early_obs"]]), "AUMC_Defer": fa(df_a[~df_a["early_obs"]]),
            "eICU_Early": fe(df_e[df_e["early_obs"]]), "eICU_Defer": fe(df_e[~df_e["early_obs"]]),
        })
    pd.DataFrame(rows).to_csv(out_csv, index=False)


def main():
    cm = open_db("mimic_deresus.duckdb", read_only=True)
    dm = cm.execute("SELECT * FROM mimic_u_enriched").df()
    cm.close()
    ca = open_db("aumc_deresus.duckdb", read_only=True)
    da = ca.execute("""
      SELECT b.*, COALESCE((SELECT SUM(CASE WHEN x.itemid=7244 THEN COALESCE(x.administered, x.dose, 0) WHEN x.itemid=7135 THEN COALESCE(x.administered, x.dose, 0)*40.0 ELSE 0 END)
        FROM aumc_drugs x WHERE x.admissionid=b.admissionid AND x.itemid IN (7244,7135) AND x.start_hr>=b.bin_end_hr AND x.start_hr<b.bin_end_hr+24.0), 0) AS loop_dose_24h_mg
      FROM aumc_unified_broad b
    """).df()
    ca.close()
    ce = open_db("eicu_deresus.duckdb", read_only=True)
    de = ce.execute("SELECT * FROM eicu_analytic").df()
    ce.close()
    build_table1(dm, da, de, RESULTS_DIR / "table1_clinical_broad.csv")
    build_table1(dm[dm["active_inv_vent_t0"]], da[da["active_inv_vent_t0"]], de[de["inv_vent_at_t0"]], RESULTS_DIR / "table1_clinical_ventilated.csv")
    print("[09] Generated broad and ventilated clinical baseline tables.")


if __name__ == "__main__":
    main()
