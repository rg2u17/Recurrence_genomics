#!/usr/bin/env python3
"""Generate SYNTHETIC UK Biobank-shaped extracts for the recurrence pipeline.

Everything here is fabricated. Participant IDs are 9000001+ (outside the real UKB
range) so a dummy file can never be mistaken for, or silently joined against, a
real extract. Written to dummy_data/ rather than the real data directories so it
cannot overwrite anything.

Format constraints required by the parsing code:
  * `diagnoses_icd10` is a "|"-separated string of BARE codes ("N200|E119"), not
    code+description: ukb/phenotype/02_recurrence_identification.R compares with
    `diagnoses_icd10 == "N200"`, which only works on bare codes.
  * the date_..._array_N columns are united with sep="|" and split positionally
    against the code list, so the k-th code must line up with the k-th date.
    Participant with k codes => arrays 0..k-1 populated, the rest NA.
  * dates are ISO yyyy-mm-dd (the reshape calls as.Date() with no format).
"""
import csv, os, random

random.seed(20260813)
OUT = os.path.dirname(os.path.abspath(__file__))
os.makedirs(OUT, exist_ok=True)

N = 500
PIDS = [9000001 + i for i in range(N)]          # deliberately outside real UKB IDs

# --- code vocabularies -------------------------------------------------------
STONE_ICD10 = ["N200", "N201", "N202", "N209", "N210", "N211", "N218", "N219",
               "N220", "N228", "N23"]
OTHER_ICD10 = ["E119", "I10", "E785", "J449", "K219", "M199", "N183", "E668",
               "E210", "N289", "K802", "E870", "D649", "R109", "Z090"]
STONE_ICD9 = ["5920", "5921", "5929", "5940", "5941", "5942", "5948", "5949", "78860"]
OTHER_ICD9 = ["25000", "4019", "2724", "49390", "53081", "71590", "5859"]
# stone procedures: ureteroscopy / lithotripsy / PCNL / stent
OPCS4 = ["M264", "M266", "M271", "M272", "M283", "M311", "M321", "M091", "M131"]
OPCS3 = ["8003", "8004", "8005"]
# Read v2 / CTV3 — stone, and common comorbidity concepts
READV2 = ["K200.", "K2000", "K201.", "K21..", "7B310", "C10..", "G20..", "C110.",
          "K220.", "1O10.", "22K..", "44P..", "246..", "662..", "8B3..", "K19y2"]
CTV3 = ["X30Ge", "XE0Ub", "X30Gf", "XE0Uc", "7B310", "C10..", "G20..", "XaELQ",
        "K220.", "XaBLm", "22K..", "44P..", "246..", "XaIP4", "8B3..", "XE0Ud"]


def d(y, m=None, day=None):
    m = m or random.randint(1, 12)
    day = day or random.randint(1, 28)
    return f"{y:04d}-{m:02d}-{day:02d}"


def w(name, header, rows):
    p = os.path.join(OUT, name)
    with open(p, "w", newline="", encoding="utf-8") as f:
        cw = csv.writer(f)
        cw.writerow(header)
        cw.writerows(rows)
    print(f"  {name:44s} {len(rows):>6} rows x {len(header):>4} cols  "
          f"({os.path.getsize(p)/1024:.0f} KB)")


# roughly 60% of the synthetic cohort are stone formers, with 1-5 events each
profile = {}
for pid in PIDS:
    is_sf = random.random() < 0.60
    n_ev = random.randint(1, 5) if is_sf else 0
    yob = random.randint(1938, 1970)
    first = random.randint(1998, 2015)
    profile[pid] = {
        "sf": is_sf, "n_ev": n_ev, "yob": yob, "mob": random.randint(1, 12),
        "event_years": sorted(random.sample(range(first, min(first + 18, 2023)),
                                            k=min(n_ev, max(1, min(first + 18, 2023) - first)))) if n_ev else [],
    }

print("Writing synthetic extracts to dummy_data/ ...")

# 1. diet_data_updated__participant.csv
w("diet_data_updated__participant.csv",
  ["participant_id", "month_of_birth", "year_of_birth"],
  [[pid, profile[pid]["mob"], profile[pid]["yob"]] for pid in PIDS])

# 2. gp_data_gp_clinical.csv — long format, several rows per participant
rows = []
for pid in PIDS:
    p = profile[pid]
    for yr in p["event_years"]:
        i = random.randrange(len(READV2[:4]))
        rows.append([pid, d(yr), READV2[i], CTV3[i]])
    for _ in range(random.randint(0, 6)):                  # comorbidity entries
        i = random.randrange(4, len(READV2))
        rows.append([pid, d(random.randint(1995, 2022)), READV2[i], CTV3[i]])
w("gp_data_gp_clinical.csv",
  ["participant_id", "date_clinical_code_was_entered", "read_v2_code", "ctv3_read_v3_code"],
  rows)

# 3. data_hesin.csv — admission records
CLASS = [(1, "Ordinary admission"), (2, "Day case"), (3, "Regular attender")]
rows = []
for pid in PIDS:
    for _ in range(len(profile[pid]["event_years"]) or random.randint(0, 2)):
        c, lab = random.choice(CLASS)
        rows.append([pid, c, lab])
w("data_hesin.csv",
  ["participant_id", "patient_classification_on_admission",
   "patient_classification_on_admission_recoded"], rows)

# 4. data_hesin_diag.csv
rows = []
for pid in PIDS:
    p = profile[pid]
    for _ in p["event_years"]:
        rows.append([pid, random.choice(STONE_ICD10), ""])
    for _ in range(random.randint(0, 3)):
        if random.random() < 0.5:
            rows.append([pid, random.choice(OTHER_ICD10), ""])
        else:
            rows.append([pid, "", random.choice(OTHER_ICD9)])
w("data_hesin_diag.csv", ["participant_id", "diagnoses_icd10", "diagnoses_icd9"], rows)

# 5. data_hesin_critical.csv — only a small minority
rows = [[pid, d(random.choice(profile[pid]["event_years"]))]
        for pid in PIDS if profile[pid]["event_years"] and random.random() < 0.05]
w("data_hesin_critical.csv",
  ["participant_id", "date_on_which_the_critical_care_period_started"], rows)

# 6. data_hesin_oper.csv
rows = []
for pid in PIDS:
    for idx, yr in enumerate(profile[pid]["event_years"]):
        if random.random() < 0.65:                          # not every event is operated
            if random.random() < 0.9:
                rows.append([pid, d(yr), idx, "", random.choice(OPCS4)])
            else:
                rows.append([pid, d(yr), idx, random.choice(OPCS3), ""])
w("data_hesin_oper.csv",
  ["participant_id", "date_of_operation", "instance_index",
   "operative_procedures_opcs3", "operative_procedures_opcs4"], rows)


def coded_rows(pids, stone_pool, other_pool, n_date_cols, date_prefix,
               diag_col, extra_cols=None, max_codes=None):
    """Build a wide participant-level frame where the k-th code lines up with
    the k-th date column, and unused array slots are blank."""
    hdr = ["participant_id"] + (extra_cols or []) + [diag_col] + \
          [f"{date_prefix}{i}" for i in range(n_date_cols)]
    out = []
    for pid in pids:
        p = profile[pid]
        codes, dates = [], []
        for yr in p["event_years"]:
            codes.append(random.choice(stone_pool)); dates.append(d(yr))
        for _ in range(random.randint(0, 6)):
            codes.append(random.choice(other_pool))
            dates.append(d(random.randint(1996, 2022)))
        cap = max_codes or n_date_cols
        codes, dates = codes[:cap], dates[:cap]
        if not codes:
            continue
        extras = []
        if extra_cols:
            for c in extra_cols:
                extras.append(random.randint(40, 70) if c == "age_at_recruitment" else "")
        row = [pid] + extras + ["|".join(codes)]
        row += dates + [""] * (n_date_cols - len(dates))
        out.append(row)
    return hdr, out


# 7. icd10_upto196_participant.csv  (arrays 0..196)
hdr, rows = coded_rows(PIDS, STONE_ICD10, OTHER_ICD10, 197,
                       "date_of_first_in_patient_diagnosis_icd10_array_",
                       "diagnoses_icd10", extra_cols=["age_at_recruitment"])
w("icd10_upto196_participant.csv", hdr, rows)

# 8. icd10_morethan196_participant.csv (arrays 197..225, dates only — the tail
#    of the same array; almost always empty in real data)
hdr = ["participant_id"] + [f"date_of_first_in_patient_diagnosis_icd10_array_{i}"
                            for i in range(197, 226)]
w("icd10_morethan196_participant.csv", hdr,
  [[pid] + [""] * 29 for pid in PIDS])

# 9. icd10_extra_participant.csv (main ICD-10, arrays 0..74)
hdr, rows = coded_rows(PIDS, STONE_ICD10, OTHER_ICD10, 75,
                       "date_of_first_in_patient_diagnosis_main_icd10_array_",
                       "diagnoses_main_icd10", max_codes=75)
w("icd10_extra_participant.csv", hdr, rows)

# 10. icd9_participant.csv — secondary (0..46) AND main (0..27) in one file
hdr = (["participant_id", "diagnoses_icd9"] +
       [f"date_of_first_in_patient_diagnosis_icd9_array_{i}" for i in range(47)] +
       ["diagnoses_main_icd9"] +
       [f"date_of_first_in_patient_diagnosis_main_icd9_array_{i}" for i in range(28)])
rows = []
for pid in PIDS:
    p = profile[pid]
    # ICD-9 predates most of the follow-up: sparse, and only for older events
    sec_c, sec_d, main_c, main_d = [], [], [], []
    if p["sf"] and random.random() < 0.25:
        for _ in range(random.randint(1, 3)):
            sec_c.append(random.choice(STONE_ICD9)); sec_d.append(d(random.randint(1993, 1999)))
    for _ in range(random.randint(0, 2)):
        sec_c.append(random.choice(OTHER_ICD9)); sec_d.append(d(random.randint(1993, 1999)))
    if sec_c and random.random() < 0.4:
        main_c.append(sec_c[0]); main_d.append(sec_d[0])
    if not sec_c and not main_c:
        continue
    rows.append([pid, "|".join(sec_c)] + sec_d + [""] * (47 - len(sec_d)) +
                ["|".join(main_c)] + main_d + [""] * (28 - len(main_d)))
w("icd9_participant.csv", hdr, rows)

print(f"\nAll files written to {OUT}")
print(f"{N} synthetic participants, IDs {PIDS[0]}-{PIDS[-1]} "
      f"(outside the real UK Biobank ID range by construction)")
