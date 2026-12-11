"""26_top_predictors_xlsx.py: formats the top-10 predictor tables written by 26_top_predictors.R into one
workbook, report/tabS_top_predictors.xlsx (needs openpyxl). Aggregate only.
Run from ukb/ml/ after 26_top_predictors.R: python3 reporting/26_top_predictors_xlsx.py
"""
import csv
from openpyxl import Workbook
from openpyxl.styles import Alignment, Font, PatternFill, Border, Side
from openpyxl.utils import get_column_letter

D = "report/"   # REPORT_DIR in reporting/config_local.R
rd = lambda f: list(csv.DictReader(open(D + f, encoding="utf-8")))
long_, freq, sep = rd("tabS_top_predictors_long.csv"), rd("tabS_top_predictors_frequency.csv"), rd("tabS_top_predictors_not_estimable.csv")
for r in long_:
    r.update({k: "" for k, v in r.items() if v == "NA"})   # R writes NA for missing

HDR = PatternFill("solid", fgColor="DDE3EA"); GRP = PatternFill("solid", fgColor="F2F2F2")
PRS = PatternFill("solid", fgColor="EAE3F4"); PROC = PatternFill("solid", fgColor="FBE9DD")
B = Font(bold=True); thin = Side(style="thin", color="BBBBBB")
wb = Workbook()

def sheet(ws, header, rows, widths):
    ws.append(header)
    for c in ws[1]:
        c.font = B; c.fill = HDR; c.alignment = Alignment(wrap_text=True, vertical="top")
    for r in rows:
        ws.append(r)
    for i, w in enumerate(widths, 1):
        ws.column_dimensions[get_column_letter(i)].width = w
    ws.freeze_panes = "A2"

# --- Read me
ws = wb.active; ws.title = "Read me"
notes = [
    "Top 10 predictors for every model exported to All of Us (ICD-pair definition; >= 1 further stone within 5 years for binary models; recurrent-event models).",
    "UK Biobank training data. Ranks are within each model: the importance measures differ by learner and are not comparable across learners.",
    "Logistic regression: odds ratio (95% CI), ranked by Wald |z| (equivalently by p-value). Continuous predictors per SD.",
    "PWP gap-time / total-time: hazard ratio (95% CI), ranked by Wald |z|.",
    "XGBoost and XGBoost-Cox: share of total gain. Random forest: share of total mean decrease in Gini impurity.",
    "DeepSurv: no built-in importance; would need permutation importance on the UK Biobank test set.",
    "Terms with separation (estimate < 0.01 or > 100: no or almost no events among a handful of carriers) are not ranked; see 'Not estimable'.",
    "'unstable' = flagged by the effect-size table (very wide CI, few carriers).",
    "Summary sheet: aggregate top 10 overall, then each starting stone (1st-4th; one all-features model each, so its own top 10), then any-event and recurrent-event models; share = models with the predictor in their top 10 / models whose feature set includes it (PRS is only in the + PRS models).",
    "Shading: orange = previous stone treatment; purple = polygenic risk score.",
    "Source: reporting/26_top_predictors.R.",
]
for n in notes:
    ws.append([n])
ws.column_dimensions["A"].width = 150
ws["A1"].font = B

# --- Summary: aggregate top 10, overall and by model group
ws = wb.create_sheet("Summary")
ws.append(["Aggregate top 10 predictors: how often each predictor is in a model's top 10, out of the models that could use it"])
ws["A1"].font = Font(bold=True, size=12)
ws.append(["Odds/hazard ratios are from the statistical models (logistic regression, PWP gap-time), which discriminated about as well as the machine-learning models; the + PRS versions are used so every predictor has an estimate. Continuous predictors per SD. 'not in model' = predictor not available to that model; 'not estimable' = separation (no events among a few carriers)."])
ws.append(["Ordered by that share, then count, top-3 count and median rank. Ties at 10th place kept. "
           "Predictors usable in only one model of a group, and the XGBoost-Cox time scale, are left out (see 'Top 10 by model')."])
ws.append([])
cols = ["Position", "Predictor", "In top 10 / models that could use it", "% of those models", "In top 3", "Median rank when in top 10"]
cols1 = ["Position", "Predictor", "Value", "p", "Measure"]
for f in freq:
    f.update({k: "" for k, v in f.items() if v == "NA"})
for g in dict.fromkeys(f["group"] for f in freq):
    blk = [f for f in freq if f["group"] == g]
    single = blk[0]["n_top10"] == ""
    ws.append([g + ("  — single model: its own top 10" if single else f' ({blk[0]["n_models"]} models)')])
    for c in ws[ws.max_row]: c.font = B; c.fill = GRP
    EXTRA = [("or_lr_any", "Odds ratio (95% CI): logistic regression + PRS, any-event model"), ("or_lr_any_p", "p (OR)"),
             ("hr_pwp", "Hazard ratio (95% CI): PWP gap-time + PRS (primary recurrent-event model)"), ("hr_pwp_p", "p (HR)"),
             ("or_lr_2nd", "Odds ratio (95% CI): 2nd-stone logistic regression (fitted in UK Biobank, not exported)"), ("or_lr_2nd_p", "p (OR)")]
    ex = [(k, h) for k, h in EXTRA if any(f.get(k, "") for f in blk)]
    ws.append((cols1 if single else cols) + [h for _, h in ex])
    for c in ws[ws.max_row]: c.font = B; c.fill = HDR; c.alignment = Alignment(wrap_text=True, vertical="top")
    for f in blk:
        if single:
            ws.append([int(f["position"]), f["predictor"], f["value"], f.get("p_model", ""), f["measure"]] + [f[k] for k, _ in ex])
        else:
            ws.append([int(f["position"]), f["predictor"], f'{f["n_top10"]} / {f["n_eligible"]}', round(float(f["pct_top10"])),
                       int(f["n_top3"]), float(f["median_rank"])] + [f[k] for k, _ in ex])
        r = ws[ws.max_row]
        if f["predictor"].startswith("Last stone treated"):
            for c in r[1:4]: c.fill = PROC
        if f["predictor"] == "Polygenic risk score":
            for c in r[1:4]: c.fill = PRS
    ws.append([])
for i, w in enumerate([10, 36, 22, 30, 10, 16, 34, 10, 34, 10], 1):
    ws.column_dimensions[get_column_letter(i)].width = w

# --- Overview: one column per model, rank down the side
keys = list(dict.fromkeys(r["key"] for r in long_))
meta = {r["key"]: r for r in long_}
short = lambda m: f'{m["group"]}: {m["endpoint"]}\n{m["model"]}\n{m["features"]}'
ws = wb.create_sheet("Overview")
ws.append(["Rank"] + [short(meta[k]) for k in keys])
for c in ws[1]:
    c.font = B; c.fill = HDR; c.alignment = Alignment(wrap_text=True, vertical="top")
ws.row_dimensions[1].height = 62
for rank in range(1, 11):
    row = [rank]
    for k in keys:
        hit = [r for r in long_ if r["key"] == k and r["rank"] == str(rank)]
        row.append(hit[0]["predictor"] if hit else ("n/a" if rank == 1 and not any(r["key"] == k and r["rank"] for r in long_) else ""))
    ws.append(row)
for i in range(1, len(keys) + 2):
    ws.column_dimensions[get_column_letter(i)].width = 6 if i == 1 else 24
for row in ws.iter_rows(min_row=2):
    for c in row[1:]:
        c.alignment = Alignment(wrap_text=True, vertical="top")
        v = str(c.value or "")
        if v.startswith("Last stone treated"): c.fill = PROC
        if v == "Polygenic risk score": c.fill = PRS
ws.freeze_panes = "B2"

# --- Top 10 by model (long, with values)
ws = wb.create_sheet("Top 10 by model")
rows, prev = [], None
for r in long_:
    rows.append([r["group"], r["endpoint"], r["model"], r["features"], int(r["rank"]) if r["rank"] else "",
                 r["predictor"], r["value"], r["p"], r["note"], r["measure"]])
sheet(ws, ["Group", "Endpoint", "Model", "Features", "Rank", "Predictor", "Value", "p", "Note", "Measure"],
      rows, [16, 20, 20, 20, 6, 36, 20, 10, 16, 30])
for row in ws.iter_rows(min_row=2):
    v = str(row[5].value or "")
    if v.startswith("Last stone treated"):
        for c in row[4:8]: c.fill = PROC
    if v == "Polygenic risk score":
        for c in row[4:8]: c.fill = PRS
    if row[4].value == 1:
        for c in row: c.border = Border(top=thin)

# --- Not estimable
ws = wb.create_sheet("Not estimable")
sheet(ws, ["Model key", "Predictor", "Estimate (OR/HR)"],
      [[s["key"], s["predictor"], float(s["estimate"])] for s in sep], [46, 32, 16])
for row in ws.iter_rows(min_row=2):
    row[2].number_format = "0.00E+00"

wb.save(D + "tabS_top_predictors.xlsx")
print("saved", D + "tabS_top_predictors.xlsx", len(keys), "models")
