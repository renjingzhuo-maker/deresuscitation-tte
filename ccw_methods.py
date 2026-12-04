"""Core continuous-time piecewise-exponential clone-censor-weighting (CCW) methods.

Includes:
- Covariate encoding with median imputation and missingness indicators
- Continuous-time piecewise-exponential initiation hazard model (fit_pwexp)
- Unified stratified/cluster nonparametric bootstrap (summarize_unified)
- Weighted balance diagnostics (max_smd, wstat), E-values, and missing-outcome bounds
"""

import numpy as np
import pandas as pd
from scipy.optimize import minimize


def encode_mat(df, num_cols, cat_cols):
    parts = {}
    for c in num_cols:
        x = pd.to_numeric(df[c], errors="coerce").astype(float)
        med = float(x.median()) if x.notna().any() else 0.0
        sd = float(x.fillna(med).std()) or 1.0
        parts[c] = (x.fillna(med) - med) / sd
        if x.isna().mean() > 0.01:
            parts[c + "_miss"] = x.isna().astype(float)
    out = pd.DataFrame(parts, index=df.index)
    if cat_cols:
        out = pd.concat([out, pd.get_dummies(df[cat_cols].astype(str), drop_first=True, dtype=float)], axis=1)
    return np.column_stack([np.ones(len(out)), out.to_numpy(float)]), ["const"] + list(out.columns)


def fit_pwexp(X, y, u, w=None, l2=1e-3, b_init=None):
    """Piecewise-exponential hazard model (rate lambda = exp(X @ b) per 6h interval)."""
    w = np.ones(len(y)) if w is None else w
    wu, wy = w * u, w * y
    b0 = np.zeros(X.shape[1]) if b_init is None else b_init.copy()

    def obj(b):
        eta = np.clip(X @ b, -18.0, 4.0)
        lam = np.exp(eta)
        loss = float(np.sum(wu * lam - wy * eta)) + 0.5 * l2 * float(np.sum(b[1:] ** 2))
        g = X.T @ (wu * lam - wy)
        g[1:] += l2 * b[1:]
        return loss, g

    return minimize(obj, b0, jac=True, method="L-BFGS-B", options={"maxiter": 200, "gtol": 1e-7}).x


def pct_pval(arr):
    a = np.asarray(arr, float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return 1.0
    p = 2.0 * min(np.mean(a <= 0.0), np.mean(a >= 0.0))
    return round(float(min(1.0, max(p, 1.0 / len(a)))), 4)


def wstat(w):
    x = np.asarray(w, float)
    x = x[np.isfinite(x) & (x > 0)]
    return dict(
        n=len(x),
        ess=round(float(x.sum() ** 2 / (x * x).sum()), 1),
        p50=round(float(np.quantile(x, 0.5)), 2),
        p95=round(float(np.quantile(x, 0.95)), 2),
        p99=round(float(np.quantile(x, 0.99)), 2),
        max=round(float(x.max()), 2),
    )


def max_smd(X, cols, w1, w2):
    smds = {}
    m1 = np.isfinite(w1) & (w1 > 0)
    m2 = np.isfinite(w2) & (w2 > 0)
    for j in range(1, X.shape[1]):
        v = X[:, j]
        sd = np.std(v, ddof=1)
        if sd > 1e-8:
            smds[cols[j]] = round(
                float((np.average(v[m1], weights=w1[m1]) - np.average(v[m2], weights=w2[m2])) / sd), 3
            )
    return round(float(max(abs(x) for x in smds.values())), 3), dict(
        sorted(smds.items(), key=lambda kv: -abs(kv[1]))[:6]
    )


def e_value(rr, ci_lim=None):
    """VanderWeele & Ding (2017) E-value for risk ratio."""
    if rr is None or not np.isfinite(rr) or rr <= 0:
        return {"point": None, "ci_limit": None}
    r = rr if rr >= 1.0 else 1.0 / rr
    ev_pt = r + np.sqrt(r * (r - 1.0))
    ev_ci = 1.0
    if ci_lim is not None and np.isfinite(ci_lim) and ci_lim > 0:
        if rr >= 1.0 and ci_lim > 1.0:
            ev_ci = ci_lim + np.sqrt(ci_lim * (ci_lim - 1.0))
        elif rr < 1.0 and ci_lim < 1.0:
            ri = 1.0 / ci_lim
            ev_ci = ri + np.sqrt(ri * (ri - 1.0))
    return {"point": round(float(ev_pt), 2), "ci_limit": round(float(ev_ci), 2)}


def missing_bounds(known_mask, y_known_01, we, wd):
    """Deterministic unconstrained and shared-patient missing-outcome bounds under fixed weights."""
    me = np.isfinite(we) & (we > 0)
    md = np.isfinite(wd) & (wd > 0)
    pe = np.zeros(len(we))
    pd_ = np.zeros(len(wd))
    pe[me] = we[me] / we[me].sum()
    pd_[md] = wd[md] / wd[md].sum()
    u_lo = float((np.sum(pe * np.where(known_mask, y_known_01, 0.0)) - np.sum(pd_ * np.where(known_mask, y_known_01, 1.0))) * 100.0)
    u_hi = float((np.sum(pe * np.where(known_mask, y_known_01, 1.0)) - np.sum(pd_ * np.where(known_mask, y_known_01, 0.0))) * 100.0)
    dp = pe - pd_
    c_lo = float(np.sum(dp * np.where(known_mask, y_known_01, np.where(dp >= 0, 0.0, 1.0))) * 100.0)
    c_hi = float(np.sum(dp * np.where(known_mask, y_known_01, np.where(dp >= 0, 1.0, 0.0))) * 100.0)
    return {"unconstrained": [round(u_lo, 2), round(u_hi, 2)], "shared_patient_exact": [round(c_lo, 2), round(c_hi, 2)]}


def prep_slice(sb, sr, id_col, num_b, cat_b, tv, Y, obs, at_dead, tau_hr):
    sb = sb.reset_index(drop=True)
    sr = sr[sr[id_col].isin(sb[id_col])].merge(sb[[id_col] + num_b + cat_b], on=id_col, validate="many_to_one")
    r_idx = pd.Series(np.arange(len(sb)), index=sb[id_col]).loc[sr[id_col]].to_numpy()
    Xb, bcols = encode_mat(sb, num_b, cat_b)
    Xr, rcols = encode_mat(sr, num_b + tv, ["period"] + cat_b)
    per = sr["period"].to_numpy(int)
    st = sr["started"].to_numpy(float)
    u = sr["u_risk"].to_numpy(float)
    init_row = np.full(len(sb), -1, dtype=int)
    st_pos = np.where(st == 1)[0]
    init_row[r_idx[st_pos]] = st_pos
    b_full = fit_pwexp(Xr, st, u, l2=1e-3)
    return dict(
        sb=sb, sr=sr, r_idx=r_idx, Xb=Xb, bcols=bcols, Xr=Xr, rcols=rcols,
        per=per, st=st, u=u, Y=Y, obs=obs, at_dead=at_dead, tau_hr=tau_hr,
        init_row=init_row, b_full=b_full, n=len(sb),
    )


def eval_slice(P, mult, trim=True, warm=True):
    br = (
        P["b_full"]
        if (not warm and np.all(mult == 1.0))
        else fit_pwexp(P["Xr"], P["st"], P["u"], w=mult[P["r_idx"]], l2=1e-3, b_init=(P["b_full"] if warm else None))
    )
    lam = np.clip(np.exp(np.clip(P["Xr"] @ br, -18.0, 4.0)), 1e-6, 1e3)
    cum_H = np.bincount(P["r_idx"], weights=lam * P["u"], minlength=P["n"])
    wd_raw = np.where(P["obs"] == 1, np.nan, np.exp(np.clip(cum_H, -20.0, 12.0)))
    lam_s = np.where(P["init_row"] >= 0, lam[np.maximum(P["init_row"], 0)], 1.0)
    surv_g = np.clip(1.0 - P["tau_hr"] / 24.0, 0.0, 1.0)
    we_raw = np.where(
        P["obs"] == 1,
        0.25 / lam_s * np.exp(np.clip(cum_H, -20.0, 12.0)),
        np.where(P["at_dead"], np.nan, surv_g * np.exp(np.clip(cum_H, -20.0, 12.0))),
    )
    if trim:
        we_raw = np.where(np.isfinite(we_raw), np.minimum(we_raw, np.nanquantile(we_raw, 0.99)), np.nan)
        wd_raw = np.where(np.isfinite(wd_raw), np.minimum(wd_raw, np.nanquantile(wd_raw, 0.99)), np.nan)
    we, wd = we_raw * mult, wd_raw * mult
    res = {}
    for k, (yv, sc) in P["Y"].items():
        me = np.isfinite(yv) & np.isfinite(we) & (we > 0)
        md = np.isfinite(yv) & np.isfinite(wd) & (wd > 0)
        ve = np.average(yv[me], weights=we[me]) if me.any() else np.nan
        vd = np.average(yv[md], weights=wd[md]) if md.any() else np.nan
        res[k] = (ve * sc, vd * sc, (ve - vd) * sc, (ve / vd if (np.isfinite(vd) and vd > 0) else np.nan))
    return res, we, wd


def summarize_unified(broad_P, vent_P, nonv_P, vent_mask, nonv_mask, primary_key, B=1000, cluster_ids=None, save_t1=None, t1_cols=None, tv_cols=None):
    n_all = broad_P["n"]
    slices = {"broad": (broad_P, np.ones(n_all, bool)), "vent": (vent_P, vent_mask), "nonvent": (nonv_P, nonv_mask)}
    pts, pts_ut, w0 = {}, {}, {}
    for name, (P, _) in slices.items():
        pts[name], we0, wd0 = eval_slice(P, np.ones(P["n"]), trim=True, warm=False)
        pts_ut[name], we_ut, wd_ut = eval_slice(P, np.ones(P["n"]), trim=False, warm=False)
        w0[name] = (we0, wd0, we_ut, wd_ut)
    if save_t1 and t1_cols:
        we0, wd0 = w0["vent"][0], w0["vent"][1]
        sb = vent_P["sb"]
        rows = []
        for col in t1_cols:
            v = pd.to_numeric(sb[col], errors="coerce").to_numpy(float)
            mv = np.isfinite(v)
            me, md = mv & np.isfinite(we0), mv & np.isfinite(wd0)
            sd = float(np.nanstd(v[mv], ddof=1)) or 1.0
            rows.append(dict(
                var=col, raw_early=round(float(np.mean(v[me])), 2), raw_defer=round(float(np.mean(v[md])), 2),
                smd_raw=round(float((np.mean(v[me]) - np.mean(v[md])) / sd), 3),
                wt_early=round(float(np.average(v[me], weights=we0[me])), 2),
                wt_defer=round(float(np.average(v[md], weights=wd0[md])), 2),
                smd_wt=round(float((np.average(v[me], weights=we0[me]) - np.average(v[md], weights=wd0[md])) / sd), 3),
            ))
        pd.DataFrame(rows).to_csv(save_t1, index=False)

    rng = np.random.default_rng(2026)
    bd = {nm: {k: [] for k in P["Y"]} for nm, (P, _) in slices.items()}
    brr = {nm: {k: [] for k in P["Y"]} for nm, (P, _) in slices.items()}
    bi = []
    if cluster_ids is not None:
        u_cl, inv = np.unique(cluster_ids, return_inverse=True)
        n_cl = len(u_cl)
    for _ in range(B):
        if cluster_ids is not None:
            mult_all = rng.multinomial(n_cl, np.full(n_cl, 1.0 / n_cl)).astype(float)[inv]
        else:
            mult_all = rng.multinomial(n_all, np.full(n_all, 1.0 / n_all)).astype(float)
        r_now = {}
        for nm, (P, msk) in slices.items():
            rb, _, _ = eval_slice(P, mult_all[msk], trim=True, warm=True)
            r_now[nm] = rb
            for k in P["Y"]:
                bd[nm][k].append(rb[k][2])
                brr[nm][k].append(rb[k][3])
        bi.append(r_now["vent"][primary_key][2] - r_now["nonvent"][primary_key][2])

    out = {"B": B, "bootstrap_type": ("hospital_cluster" if cluster_ids is not None else "patient_level")}
    for nm, (P, _) in slices.items():
        we0, wd0, we_ut, wd_ut = w0[nm]
        bsmd, btop = max_smd(P["Xb"], P["bcols"], we0, wd0)
        m3 = P["per"] == 3
        p3_id = P["r_idx"][m3]
        Xt3, tcols = encode_mat(P["sr"].loc[m3].reset_index(drop=True), tv_cols, [])
        tsmd, ttop = max_smd(Xt3, tcols, we0[p3_id], wd0[p3_id])
        d_out = {
            "n": P["n"], "early_obs": int(P["obs"].sum()), "w_early": wstat(we0), "w_defer": wstat(wd0),
            "w_sum_ratio_untrimmed": {"early": round(float(np.nansum(we_ut) / P["n"]), 4), "defer": round(float(np.nansum(wd_ut) / P["n"]), 4)},
            "base_max_smd": bsmd, "base_top": btop, "tv18h_max_smd": tsmd, "tv18h_top": ttop,
            "n_covariates_base": len(P["bcols"]) - 1, "outcomes": {}, "outcomes_untrimmed": {},
        }
        for k in P["Y"]:
            lo, hi = np.nanquantile(bd[nm][k], [0.025, 0.975])
            rlo, rhi = np.nanquantile(brr[nm][k], [0.025, 0.975])
            ve, vd, df, rr = pts[nm][k]
            veu, vdu, dfu, _ = pts_ut[nm][k]
            d_out["outcomes"][k] = dict(
                early=round(ve, 2), defer=round(vd, 2), diff=round(df, 2),
                ci95=[round(float(lo), 2), round(float(hi), 2)], p_boot=pct_pval(bd[nm][k]),
                rr=(round(float(rr), 3) if np.isfinite(rr) else None),
                rr_ci95=([round(float(rlo), 3), round(float(rhi), 3)] if np.isfinite(rlo) else None),
                e_value=(e_value(rr, rlo if rr >= 1 else rhi) if (k == primary_key and np.isfinite(rr)) else None),
            )
            d_out["outcomes_untrimmed"][k] = dict(early=round(veu, 2), defer=round(vdu, 2), diff=round(dfu, 2))
        out[nm] = d_out
    v_pt, nv_pt = pts["vent"][primary_key][2], pts["nonvent"][primary_key][2]
    out["unified_interaction"] = dict(
        vent_ard=round(v_pt, 2), vent_ci95=out["vent"]["outcomes"][primary_key]["ci95"],
        nonvent_ard=round(nv_pt, 2), nonvent_ci95=out["nonvent"]["outcomes"][primary_key]["ci95"],
        diff_in_ard=round(v_pt - nv_pt, 2), ci95=[round(float(x), 2) for x in np.nanquantile(bi, [0.025, 0.975])],
        p_boot=pct_pval(bi), untrimmed_diff_in_ard=round(pts_ut["vent"][primary_key][2] - pts_ut["nonvent"][primary_key][2], 2),
    )
    return out, w0
