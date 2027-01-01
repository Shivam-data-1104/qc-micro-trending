"""QC Microbiology trending: excursions, control charts, OOT rules, Pareto of isolates.

Run:  python src/generate_data.py  then  python src/analysis.py
Limits below are illustrative (EU GMP Annex 1 style). Replace them with your own SOP limits.
"""
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

# ---------------------------------------------------------------- settings
EM_ACTION = {"A": 1, "B": 5, "C": 50, "D": 100}   # cfu per 90 mm settle plate / 4 h (illustrative)
EM_ALERT  = {"A": 0, "B": 3, "C": 30, "D": 60}    # illustrative alert levels
WATER_ALERT, WATER_ACTION = 50, 100                # cfu/mL for purified water (illustrative)
ENDO_LIMIT = 0.25                                  # EU/mL

em = pd.read_csv("data/em_settle_plates.csv", parse_dates=["date"])
wt = pd.read_csv("data/water_results.csv", parse_dates=["date"])

# ---------------------------------------------------------------- 1. data quality checks
def quality_report(df, name):
    print(f"\n[{name}] rows={len(df)}  missing={int(df.isna().sum().sum())}  duplicates={int(df.duplicated().sum())}")
quality_report(em.drop(columns=["isolate"]), "EM"); quality_report(wt, "Water")

# ---------------------------------------------------------------- 2. excursion summary
em["level"] = "Within limit"
em.loc[em.cfu_per_plate > em.grade.map(EM_ALERT), "level"] = "Alert"
em.loc[em.cfu_per_plate >= em.grade.map(EM_ACTION), "level"] = "Action"
# Grade A: any growth is an action event
em.loc[(em.grade == "A") & (em.cfu_per_plate > 0), "level"] = "Action"
exc = em[em.level != "Within limit"].sort_values("date")
exc.to_csv("outputs/em_excursions.csv", index=False)
print("\nEM excursions (alert/action):\n", exc[["date","location","cfu_per_plate","level","isolate"]].to_string(index=False))

wt["level"] = "Within limit"
wt.loc[wt.tvc_cfu_per_ml > WATER_ALERT, "level"] = "Alert"
wt.loc[wt.tvc_cfu_per_ml >= WATER_ACTION, "level"] = "Action"
wt.loc[wt.endotoxin_eu_per_ml >= ENDO_LIMIT, "level"] = "Action"
wexc = wt[wt.level != "Within limit"]
wexc.to_csv("outputs/water_excursions.csv", index=False)
print("\nWater excursions:\n", wexc.to_string(index=False))

# ---------------------------------------------------------------- 3. control-chart rules (Western Electric style)
def control_rules(x, baseline=26):
    """Centre line and sigma from the first `baseline` points; return flags per point."""
    base = x[:baseline]
    cl, sd = base.mean(), base.std(ddof=1) or 1e-9
    flags = pd.DataFrame(index=range(len(x)))
    flags["rule1_beyond_3s"] = (x - cl).abs() > 3 * sd
    above = x > cl
    flags["rule_run7"] = above.rolling(7).sum().eq(7) | (~above).rolling(7).sum().eq(7)
    z = (x - cl) / sd
    flags["rule_2of3_beyond_2s"] = ((z > 2).rolling(3).sum() >= 2) | ((z < -2).rolling(3).sum() >= 2)
    inc = x.diff() > 0
    flags["rule_trend6"] = inc.rolling(5).sum().eq(5)
    return cl, sd, flags

def chart(series, dates, title, ylabel, fname, limit=None):
    x = series.reset_index(drop=True)
    dates = dates.reset_index(drop=True)
    cl, sd, flags = control_rules(x)
    fig, ax = plt.subplots(figsize=(10, 4))
    ax.plot(dates, x, marker="o", ms=3, lw=1, label="Result")
    ax.axhline(cl, color="green", label="Centre line")
    ax.axhline(cl + 3*sd, color="red", ls="--", label="+3 sigma")
    ax.axhline(max(cl - 3*sd, 0), color="red", ls="--")
    if limit: ax.axhline(limit, color="black", ls=":", label="Alert/Action limit")
    sig = flags.any(axis=1)
    ax.scatter(dates[sig], x[sig], color="red", zorder=5, label="OOT signal")
    ax.set_title(title); ax.set_ylabel(ylabel); ax.legend(fontsize=7, ncol=5); fig.autofmt_xdate(); fig.tight_layout()
    fig.savefig(fname, dpi=130); plt.close(fig)
    return flags.assign(date=dates.values)[sig.values]

oot_rows = []
for loc, g in em.groupby("location"):
    g = g.sort_values("date")
    if g.grade.iloc[0] in ("C", "D"):
        f = chart(g.cfu_per_plate, g.date, f"EM trend: {loc}", "cfu / plate",
                  f"outputs/em_trend_{g.grade.iloc[0]}.png", limit=EM_ALERT[g.grade.iloc[0]])
        for _, r in f.iterrows():
            oot_rows.append([loc, r["date"].date(), ", ".join(c for c in f.columns[:4] if r[c])])
for pt, g in wt.groupby("sample_point"):
    g = g.sort_values("date")
    f = chart(g.tvc_cfu_per_ml, g.date, f"Purified water TVC: {pt}", "cfu / mL",
              f"outputs/water_tvc_{pt}.png", limit=WATER_ALERT)
    for _, r in f.iterrows():
        oot_rows.append([pt, r["date"].date(), ", ".join(c for c in f.columns[:4] if r[c])])
oot = pd.DataFrame(oot_rows, columns=["location", "date", "rules_triggered"])
oot.to_csv("outputs/oot_signals.csv", index=False)
print("\nOOT signals found:", len(oot)); print(oot.groupby("location").size().to_string())

# ---------------------------------------------------------------- 4. Pareto of isolates
iso = em[em.isolate.notna() & (em.isolate != "")].isolate.value_counts()
cum = iso.cumsum() / iso.sum() * 100
fig, ax = plt.subplots(figsize=(8, 4))
ax.bar(iso.index, iso.values, color="#2A7F8E"); ax.set_ylabel("Count")
ax2 = ax.twinx(); ax2.plot(iso.index, cum.values, color="#1F3A5F", marker="o"); ax2.set_ylim(0, 105); ax2.set_ylabel("Cumulative %")
ax.set_title("Pareto of EM isolates"); plt.setp(ax.get_xticklabels(), rotation=30, ha="right", fontsize=8)
fig.tight_layout(); fig.savefig("outputs/isolate_pareto.png", dpi=130); plt.close(fig)

# ---------------------------------------------------------------- 5. monthly summary and shift view
em["month"] = em.date.dt.to_period("M").astype(str)
monthly = em.pivot_table(index="month", columns="grade", values="cfu_per_plate", aggfunc="mean").round(2)
monthly.to_csv("outputs/em_monthly_mean.csv")
shift = em[em.level != "Within limit"].groupby("shift").size()
print("\nExcursions by shift:\n", shift.to_string())
print("\nMonthly mean cfu by grade:\n", monthly.to_string())
