# QC Microbiology Data Trending: Environmental Monitoring and Water Testing
![Water TVC control chart](outputs/water_tvc_PW-Loop-Outlet-2.png)
A small, reproducible data-analysis project that shows how QC Microbiology data can be
checked for excursions and early drift (OOT) using Python. Built by a QC Microbiologist
to practise the kind of trending that cGMP quality systems expect.

> **Data note:** all data in this repository is **synthetic** (simulated with a fixed seed).
> No real company, patient or batch data is used. Limits in the code are **illustrative**
> (EU GMP Annex 1 style) and must be replaced with your own SOP limits for real use.

## Why this project

Most QC micro labs only ask "did this result pass?" Good quality systems also ask
"is the process drifting?" Trending catches problems (biofilm in a water loop, rising
cleanroom counts) **before** they become OOS or a sterility failure.

## What it does

1. **Data quality checks:** missing values and duplicates.
2. **Excursion detection:** alert and action levels for EM (Grades A to D) and purified water (TVC, endotoxin). Any Grade A growth is an action event.
3. **Control charts:** centre line and 3-sigma limits from a baseline period.
4. **OOT rules (Western Electric style):**
   - one point beyond 3 sigma
   - 7 points in a row on one side of the centre line
   - 2 of 3 points beyond 2 sigma
   - 6 points rising in a row
5. **Pareto chart** of EM isolates (which organisms cause most counts).
6. **Summaries:** monthly mean by grade and excursions by shift.

## Repository layout

```
src/generate_data.py    creates the synthetic datasets (with injected drift and excursions)
src/analysis.py         runs the checks, rules and charts
data/                   em_settle_plates.csv, water_results.csv
outputs/                charts (PNG) and result tables (CSV)
```

## How to run

```bash
pip install -r requirements.txt
python src/generate_data.py
python src/analysis.py
```

## Example findings (from the synthetic data)

- The Grade A growth event and a Grade B action-level count are flagged as action excursions.
- The Grade C prep room shows a **rising trend** in the last quarter that stays under the action limit but triggers OOT rules, which is exactly the situation trending is meant to catch.
- One purified water sample point shows a **biofilm-like rise** in TVC followed by recovery.
- The isolate Pareto shows skin flora (Staphylococcus, Micrococcus) dominate, pointing to personnel and gowning as the main contamination source.

## Limitations

- Synthetic data; real data has more noise, missing values and batch context.
- Count data is not normally distributed; for very low counts (Grade A/B) a Poisson or c-chart is more appropriate than a simple 3-sigma chart. A good next step.
- Rule-based signals give false alarms at times; a human review (QA) is always needed.

## Ideas to extend

- Replace the 3-sigma chart with a c-chart or u-chart for low counts.
- Add a dashboard (Streamlit or Power BI).
- Add an LIMS-style data integrity check (timestamps, missing signatures).
- Try a simple forecast or an anomaly-detection model and compare with the rules.

## Author

Shivam Yadav, M.Sc. Microbiology, QC Microbiologist | linkedin.com/in/shivamrkyadav86
