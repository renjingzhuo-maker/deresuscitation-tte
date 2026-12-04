"""10. Generate publication-ready Figure 3 (forest plot) and Figure 4 (ventilation interaction)."""

import json
import matplotlib.pyplot as plt
from config import FIGURES_DIR, RESULTS_DIR, ensure_dirs

ensure_dirs()
plt.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8.8, "axes.edgecolor": "#333333", "axes.linewidth": 0.9})


def plot_fig3(m6, m7):
    fig, axes = plt.subplots(1, 2, figsize=(14.4, 7.4), dpi=300, gridspec_kw={"width_ratios": [1.05, 1.05]})
    mb, mv = m6["broad"]["outcomes"], m6["vent"]["outcomes"]
    ab, av = m7["aumc"]["broad"]["outcomes"], m7["aumc"]["vent"]["outcomes"]
    eb, ev = m7["eicu"]["broad"]["outcomes"], m7["eicu"]["vent"]["outcomes"]

    rows_a = [
        ("Primary Analysis: Broad Cohort Day-7 Recovery", None, None, None, "hdr"),
        ("  MIMIC-IV Broad (Primary, N=3,230)", mb["d7_alive_out_known"]["diff"], mb["d7_alive_out_known"]["ci95"][0], mb["d7_alive_out_known"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Broad (N=1,236)", ab["d7_alive_out_reg"]["diff"], ab["d7_alive_out_reg"]["ci95"][0], ab["d7_alive_out_reg"]["ci95"][1], "aumc"),
        ("  eICU-CRD Broad (82 Hosp, N=2,214)", eb["d7_alive_out_known"]["diff"], eb["d7_alive_out_known"]["ci95"][0], eb["d7_alive_out_known"]["ci95"][1], "eicu"),
        ("MIMIC-IV Broad Day-7 Status Decomposition", None, None, None, "hdr"),
        ("  Alive and out of ICU (all 3,230)", mb["d7_alive_out_all"]["diff"], mb["d7_alive_out_all"]["ci95"][0], mb["d7_alive_out_all"]["ci95"][1], "mimic"),
        ("  Alive in ICU at day 7", mb["d7_in_icu_all"]["diff"], mb["d7_in_icu_all"]["ci95"][0], mb["d7_in_icu_all"]["ci95"][1], "mimic"),
        ("  Dead by day 7", mb["d7_dead_all"]["diff"], mb["d7_dead_all"]["ci95"][0], mb["d7_dead_all"]["ci95"][1], "mimic"),
        ("  Unknown status at day 7", mb["d7_unknown_all"]["diff"], mb["d7_unknown_all"]["ci95"][0], mb["d7_unknown_all"]["ci95"][1], "mimic"),
        ("Broad All-Cause Mortality (Day-28 / Hospital)", None, None, None, "hdr"),
        ("  MIMIC-IV Day-28 mortality", mb["d28_mort"]["diff"], mb["d28_mort"]["ci95"][0], mb["d28_mort"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Day-28 mortality", ab["d28_mort"]["diff"], ab["d28_mort"]["ci95"][0], ab["d28_mort"]["ci95"][1], "aumc"),
        ("  eICU-CRD Hospital mortality", eb["hosp_mort"]["diff"], eb["hosp_mort"]["ci95"][0], eb["hosp_mort"]["ci95"][1], "eicu"),
        ("Exploratory Ventilated Subgroup: Day-7 Recovery", None, None, None, "hdr"),
        ("  MIMIC-IV Ventilated (N=1,775)", mv["d7_alive_out_known"]["diff"], mv["d7_alive_out_known"]["ci95"][0], mv["d7_alive_out_known"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Ventilated (N=740)", av["d7_alive_out_reg"]["diff"], av["d7_alive_out_reg"]["ci95"][0], av["d7_alive_out_reg"]["ci95"][1], "aumc"),
        ("  eICU-CRD Ventilated (69 Hosp, N=1,044)", ev["d7_alive_out_known"]["diff"], ev["d7_alive_out_known"]["ci95"][0], ev["d7_alive_out_known"]["ci95"][1], "eicu"),
    ]
    rows_b = [
        ("7-Day Incident RRT / Dialysis (Broad Cohorts)", None, None, None, "hdr"),
        ("  MIMIC-IV Broad", mb["new_rrt_7d"]["diff"], mb["new_rrt_7d"]["ci95"][0], mb["new_rrt_7d"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Broad", ab["new_rrt_7d"]["diff"], ab["new_rrt_7d"]["ci95"][0], ab["new_rrt_7d"]["ci95"][1], "aumc"),
        ("  eICU-CRD Broad", eb["new_dial_7d"]["diff"], eb["new_dial_7d"]["ci95"][0], eb["new_dial_7d"]["ci95"][1], "eicu"),
        ("7-Day KDIGO Creatinine Progression (Broad)", None, None, None, "hdr"),
        ("  MIMIC-IV Broad", mb["aki_prog_7d"]["diff"], mb["aki_prog_7d"]["ci95"][0], mb["aki_prog_7d"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Broad", ab["aki_prog_7d"]["diff"], ab["aki_prog_7d"]["ci95"][0], ab["aki_prog_7d"]["ci95"][1], "aumc"),
        ("  eICU-CRD Broad", eb["aki_prog_7d"]["diff"], eb["aki_prog_7d"]["ci95"][0], eb["aki_prog_7d"]["ci95"][1], "eicu"),
        ("48-Hour Shock Rebound / Pressor Restart (Broad)", None, None, None, "hdr"),
        ("  MIMIC-IV Broad", mb["rebound_48h"]["diff"], mb["rebound_48h"]["ci95"][0], mb["rebound_48h"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Broad", ab["rebound_48h"]["diff"], ab["rebound_48h"]["ci95"][0], ab["rebound_48h"]["ci95"][1], "aumc"),
        ("  eICU-CRD Broad", eb["rebound_48h"]["diff"], eb["rebound_48h"]["ci95"][0], eb["rebound_48h"]["ci95"][1], "eicu"),
        ("7-Day Hypokalemia (<3.0 mmol/L) & KCl Receipt", None, None, None, "hdr"),
        ("  MIMIC-IV Broad hypokalemia (all tests)", mb["hypok_7d"]["diff"], mb["hypok_7d"]["ci95"][0], mb["hypok_7d"]["ci95"][1], "mimic"),
        ("  MIMIC-IV Broad hypokalemia (1 test/day)", mb["hypok_1perday"]["diff"], mb["hypok_1perday"]["ci95"][0], mb["hypok_1perday"]["ci95"][1], "mimic"),
        ("  MIMIC-IV Broad IV KCl receipt (%)", mb["kcl_iv_7d_any"]["diff"], mb["kcl_iv_7d_any"]["ci95"][0], mb["kcl_iv_7d_any"]["ci95"][1], "mimic"),
        ("  AmsterdamUMCdb Broad hypokalemia", ab["hypok_7d"]["diff"], ab["hypok_7d"]["ci95"][0], ab["hypok_7d"]["ci95"][1], "aumc"),
        ("  eICU-CRD Broad hypokalemia", eb["hypok_7d"]["diff"], eb["hypok_7d"]["ci95"][0], eb["hypok_7d"]["ci95"][1], "eicu"),
    ]
    cols = {"mimic": "#1D4ED8", "aumc": "#0F766E", "eicu": "#D97706"}
    mks = {"mimic": "o", "aumc": "s", "eicu": "^"}
    for ax, rows, title in [
        (axes[0], rows_a, "A. Primary Broad & Exploratory Ventilated Recovery and Mortality"),
        (axes[1], rows_b, "B. Broad Cohort Safety Endpoints and Potassium Supplementation"),
    ]:
        n = len(rows)
        ax.axvline(0, color="#64748B", ls="--", lw=1.0)
        for idx, (lab, est, lo, hi, k) in enumerate(rows):
            y = n - 1 - idx
            if k == "hdr":
                ax.text(-68.0, y, lab, ha="left", va="center", fontsize=8.1, fontweight="bold", color="#0F172A")
            else:
                ax.text(-67.0, y, lab, ha="left", va="center", fontsize=7.4, color="#374151")
                ax.errorbar(est, y, xerr=[[est - lo], [hi - est]], fmt=mks[k], color=cols[k], markersize=4.7, elinewidth=1.3, capsize=2.4, zorder=4)
                ax.text(22.5, y, f"{est:+.2f}% ({lo:+.2f}, {hi:+.2f})", ha="left", va="center", fontsize=7.4, color=cols[k], fontweight=("bold" if k == "mimic" else "normal"))
        ax.set_xlim(-69.0, 52.0); ax.set_ylim(-0.8, n - 0.1); ax.set_xticks([-20, -10, 0, 10, 20]); ax.set_yticks([])
        ax.set_xlabel("Absolute Risk Difference, % (Early vs Deferred)", fontsize=8.8, fontweight="bold")
        ax.set_title(title, fontsize=9.4, fontweight="bold", pad=8)
        for sp in ("top", "right", "left"):
            ax.spines[sp].set_visible(False)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(FIGURES_DIR / f"Fig3_Cohort_Specific_Forest.{ext}", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    m6 = json.loads((RESULTS_DIR / "step06_mimic_tte_1000.json").read_text())
    m7 = json.loads((RESULTS_DIR / "step07_external_tte_1000.json").read_text())
    plot_fig3(m6, m7)
    print("[10] Generated publication figures in", FIGURES_DIR)


if __name__ == "__main__":
    main()
