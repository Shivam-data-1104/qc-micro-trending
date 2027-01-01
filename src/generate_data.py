"""Generate a SYNTHETIC QC Microbiology dataset (environmental monitoring and water testing).

No real company data is used. Values are simulated with a fixed random seed so the
project is reproducible. Some drift and excursions are injected on purpose so the
analysis has something to find.
"""
import numpy as np
import pandas as pd

rng = np.random.default_rng(42)
dates = pd.date_range("2025-01-01", "2025-12-31", freq="W-MON")

# ---------- Environmental monitoring (EM): settle plates, cfu per 4 h ----------
locations = {
    "Grade A - Filling zone":   ("A", 0.02),
    "Grade B - Background":     ("B", 0.6),
    "Grade C - Prep room":      ("C", 6.0),
    "Grade D - Corridor":       ("D", 14.0),
}
organisms = ["Staphylococcus epidermidis", "Micrococcus luteus", "Bacillus spp.",
             "Corynebacterium spp.", "Penicillium spp.", "Pseudomonas spp."]
org_p = [0.34, 0.24, 0.16, 0.12, 0.09, 0.05]

rows = []
for loc, (grade, lam) in locations.items():
    for i, d in enumerate(dates):
        rate = lam
        if grade == "C" and i > 36:           # injected upward drift (an OOT signal)
            rate = lam * (1 + 0.06 * (i - 36))
        cfu = int(rng.poisson(rate))
        if grade == "A" and i == 27: cfu = 1  # injected Grade A excursion
        if grade == "B" and i == 40: cfu = 7  # injected Grade B action excursion
        org = rng.choice(organisms, p=org_p) if cfu > 0 else ""
        rows.append([d.date(), loc, grade, cfu, org, rng.choice(["Shift 1", "Shift 2", "Shift 3"])])
em = pd.DataFrame(rows, columns=["date", "location", "grade", "cfu_per_plate", "isolate", "shift"])
em.to_csv("data/em_settle_plates.csv", index=False)

# ---------- Water: TVC (cfu/mL) and endotoxin (EU/mL), purified water loop ----------
rows = []
for point in ["PW-Loop-Outlet-1", "PW-Loop-Outlet-2", "PW-Return"]:
    for i, d in enumerate(dates):
        base = {"PW-Loop-Outlet-1": 8, "PW-Loop-Outlet-2": 10, "PW-Return": 14}[point]
        tvc = rng.lognormal(mean=np.log(base), sigma=0.45)
        if point == "PW-Loop-Outlet-2" and 30 <= i <= 37:
            tvc *= 1 + 0.35 * (i - 29)        # injected biofilm-like rise
        if point == "PW-Return" and i == 44: tvc = 120  # injected excursion
        endo = rng.lognormal(mean=np.log(0.03), sigma=0.5)
        rows.append([d.date(), point, round(tvc, 1), round(endo, 3)])
wt = pd.DataFrame(rows, columns=["date", "sample_point", "tvc_cfu_per_ml", "endotoxin_eu_per_ml"])
wt.to_csv("data/water_results.csv", index=False)
print("Rows:", len(em), "EM,", len(wt), "water")
