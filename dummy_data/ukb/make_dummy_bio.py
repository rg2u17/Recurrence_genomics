#!/usr/bin/env python3
"""Extend the synthetic extracts: biochemistry + the extra diet columns.

Column names follow the UK Biobank Data Showcase convention "<Field> | Instance N",
because that is what the code actually greps for:
  * metabolic_syndrome_atp3.R  -> pick(b, "Waist circumference") builds
    sprintf("%s \\| Instance %d$", pat, inst)
  * ml_02_biochemistry.R       -> ser_map regexes are anchored display names
    ("^HDL cholesterol", "^Creatinine \\|", "^Creatinine \\(enzymatic\\) in urine")
Renaming these to snake_case would make both modules silently return all-NA.

Values are in UK Biobank units (mmol/L for lipids and glucose, umol/L for
creatinine/urate/bilirubin, mmol/mol for HbA1c) — NOT US units.
"""
import csv, os, random

random.seed(20260813)
OUT = os.path.dirname(os.path.abspath(__file__))
N = 500
PIDS = [9000001 + i for i in range(N)]

# analyte -> (display name, low, high, decimals, coverage at instance 0)
SERUM = [
    ("Calcium",                          2.10, 2.65, 2, 0.92),
    ("Albumin",                          38.0, 51.0, 1, 0.92),
    ("Vitamin D",                        15.0, 95.0, 1, 0.86),
    ("Phosphate",                        0.80, 1.55, 2, 0.92),
    ("Urate",                            180., 480., 1, 0.93),
    ("Creatinine",                       55.0, 105., 1, 0.93),
    ("Cystatin C",                       0.60, 1.25, 3, 0.92),
    ("Urea",                             3.00, 8.50, 2, 0.93),
    ("HDL cholesterol",                  0.80, 2.30, 3, 0.90),
    ("LDL direct",                       1.80, 5.00, 3, 0.92),
    ("Triglycerides",                    0.60, 3.60, 3, 0.92),
    ("Alkaline phosphatase",             45.0, 130., 1, 0.92),
    ("Glycated haemoglobin (HbA1c)",     28.0, 52.0, 1, 0.91),
    ("Sodium in urine",                  30.0, 180., 1, 0.70),
    ("Potassium in urine",               20.0, 110., 1, 0.70),
    ("Creatinine (enzymatic) in urine",  2000, 20000, 0, 0.70),
]
ANTHRO = [
    ("Waist circumference",   68.0, 125.0, 1, 0.96),
    ("Hip circumference",     88.0, 130.0, 1, 0.96),
    ("Body mass index (BMI)", 18.5, 42.0, 2, 0.96),
]
BP = [("Systolic blood pressure, automated reading",  100, 175, 0, 0.94),
      ("Diastolic blood pressure, automated reading",  60, 105, 0, 0.94)]
# ml_02_biochemistry.R reads these four from a SEPARATE extract (cfg$RAW_BLOODS ->
# additional_bloods_participant.csv), not from the biochemistry file, so they get
# their own file rather than being duplicated across both.
BLOODS = [
    ("Alanine aminotransferase",   10.0, 55.0, 2, 0.92),
    ("Aspartate aminotransferase", 15.0, 45.0, 2, 0.92),
    ("Glucose",                     4.10, 7.20, 3, 0.90),
    ("Direct bilirubin",            1.00, 6.00, 2, 0.85),
]


def val(lo, hi, dp):
    v = random.uniform(lo, hi)
    return int(round(v)) if dp == 0 else round(v, dp)


def instances(field, lo, hi, dp, cov0, n_inst):
    """Instance 0 well covered; later instances sparse, as in the real extracts."""
    cols, vals = [], []
    for i in range(n_inst):
        cols.append(f"{field} | Instance {i}")
        cov = cov0 if i == 0 else (0.12 if i == 1 else 0.04)
        vals.append(lambda c=cov, l=lo, h=hi, d=dp: val(l, h, d) if random.random() < c else "")
    return cols, vals


# ---------------------------------------------------------------- biochemistry
hdr, gens = ["participant_id", "Sex"], []
for field, lo, hi, dp, cov in ANTHRO + BP:
    c, g = instances(field, lo, hi, dp, cov, 4)      # PM repeated at instances 0-3
    hdr += c; gens += g
for field, lo, hi, dp, cov in SERUM:
    c, g = instances(field, lo, hi, dp, cov, 2)      # assays at instances 0-1
    hdr += c; gens += g
hdr.append("Townsend deprivation index at recruitment")

rows = []
sexes = {}
for pid in PIDS:
    sexes[pid] = random.choice(["Male", "Female"])
    rows.append([pid, sexes[pid]] + [g() for g in gens] + [round(random.uniform(-6, 8), 3)])

p = os.path.join(OUT, "biochem_participant.csv")
with open(p, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
print(f"  biochem_participant.csv{'':22} {len(rows):>5} rows x {len(hdr):>4} cols "
      f"({os.path.getsize(p)/1024:.0f} KB)")

# ------------------------------------------------- additional bloods extract
hdr_b, gens_b = ["participant_id"], []
for field, lo, hi, dp, cov in BLOODS:
    c, g = instances(field, lo, hi, dp, cov, 2)
    hdr_b += c; gens_b += g
rows_b = [[pid] + [g() for g in gens_b] for pid in PIDS]
pb = os.path.join(OUT, "additional_bloods_participant.csv")
with open(pb, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(hdr_b); w.writerows(rows_b)
print(f"  additional_bloods_participant.csv{'':12} {len(rows_b):>5} rows x {len(hdr_b):>4} cols "
      f"({os.path.getsize(pb)/1024:.0f} KB)")

# ------------------------------------------------------- diet file, extended
# Keeps the three requested snake_case columns AND adds the Showcase-style names
# metabolic_syndrome_atp3.R greps for, plus the first-reported stone dates the
# recurrence-identification scripts read. Both naming styles are present because
# both are genuinely consumed.
old = os.path.join(OUT, "diet_data_updated__participant.csv")
prev = {}
if os.path.exists(old):
    for r in csv.DictReader(open(old, encoding="utf-8")):
        prev[int(r["participant_id"])] = (int(r["month_of_birth"]), int(r["year_of_birth"]))

hdr = ["participant_id", "month_of_birth", "year_of_birth",
       "Month of birth", "Year of birth", "Age at recruitment",
       "date_n20_first_reported_calculus_of_kidney_and_ureter",
       "date_n22_first_reported_calculus_of_urinary_tract_in_diseases_classified_elsewhere",
       "date_n23_first_reported_unspecified_renal_colic"]
rows = []
for pid in PIDS:
    mob, yob = prev.get(pid, (random.randint(1, 12), random.randint(1938, 1970)))
    age0 = random.randint(40, 69)
    def dt(p_):
        if random.random() > p_:
            return ""
        y = yob + random.randint(45, 75)
        return f"{min(y, 2022):04d}-{random.randint(1,12):02d}-{random.randint(1,28):02d}"
    rows.append([pid, mob, yob, mob, yob, age0, dt(0.45), dt(0.05), dt(0.20)])

with open(old, "w", newline="", encoding="utf-8") as f:
    w = csv.writer(f); w.writerow(hdr); w.writerows(rows)
print(f"  diet_data_updated__participant.csv{'':11} {len(rows):>5} rows x {len(hdr):>4} cols "
      f"({os.path.getsize(old)/1024:.0f} KB)  [extended]")
