"""Shared stone-cohort definition for the All of Us v9 notebooks.

Defines (a) what counts as a symptomatic kidney-stone event and (b) the BigQuery
person cohort built from it. Loaded by 01_eau_risk.ipynb and
02_recurrence_phenotype.ipynb so that both notebooks select the same people;
participants missing from eau_risk.csv would otherwise be classed as EAU low risk.
15_umod.ipynb and 16_slc30a10.ipynb load it from the working folder for the same
cohort and for CENSUS_TS. It defines constants and cohort_sql(); it writes nothing.

Cohort = persons with >= 1 symptomatic stone event (SNOMED standard-concept name OR
ICD-9/10 code), with EHR data, aged 18-120. It is not restricted by WGS or
physical-measurement availability. The cohort restricts people only; both notebooks
pull each person's complete condition/procedure history and extract the phenotype
and the EAU comorbidities downstream from the lists below.

Upload this file to the Jupyter home folder (~/stone_cohort.py).
"""

# Reference timestamp for the age criterion (the Dataset Builder census time).
CENSUS_TS = "2026-07-06 15:29:40.000"

# Symptomatic SNOMED standard-concept names. Renal and ureteric colic are included:
# in a patient with established stone disease a colic episode is very likely a stone
# episode, and these are the symptomatic endpoints used in stone-recurrence trials.
SYMPTOMATIC_DX_NAMES = [
    "Calculus in pelviureteric junction", "Calculus of kidney and ureter",
    "Calculus of upper urinary tract",
    "Hydronephrosis due to calculus of kidney and ureter",
    "Ureteric stone of lower third of ureter",
    "Ureteric stone", "Vesicoureteric junction calculus",
    "Renal colic", "Ureteric colic"]

# Concepts that never count as a symptomatic event, even when an ICD-9/10 stone code
# sits on the same row: generic or problem-list labels rather than acute events.
# Checked before the ICD fallback so the fallback cannot relabel them "Colic".
EXCLUDED_DX_NAMES = ["Kidney stone", "Urinary tract obstruction", "Urolithiasis"]
SYMPTOMATIC_PX_NAMES = [
    "Cystourethroscopy, with ureteroscopy and/or pyeloscopy (includes dilation of the ureter and/or pyeloureteral junction by any method); with lithotripsy (ureteral catheterization is included) (Deprecated)",
    "Cystourethroscopy, with ureteroscopy and/or pyeloscopy (includes dilation of the ureter and/or pyeloureteral junction by any method); with removal or manipulation of calculus (ureteral catheterization is included) (Deprecated)",
    "Cystourethroscopy, with ureteroscopy and/or pyeloscopy; with lithotripsy (ureteral catheterization is included)",
    "Cystourethroscopy, with ureteroscopy and/or pyeloscopy; with lithotripsy including insertion of indwelling ureteral stent (eg, Gibbons or double-J type)",
    "Cystourethroscopy, with ureteroscopy and/or pyeloscopy; with removal or manipulation of calculus (ureteral catheterization is included)",
    "Extracorporeal shockwave lithotripsy",
    "Extracorporeal shockwave lithotripsy [ESWL] of the kidney, ureter and/or bladder",
    "Extracorporeal shockwave lithotripsy of calculus of kidney",
    "Extracorporeal shockwave lithotripsy of other sites",
    "Fragmentation in Left Ureter, Open Approach",
    "Fragmentation in Left Ureter, Via Natural or Artificial Opening Endoscopic",
    "Fragmentation in Right Ureter, External Approach",
    "Fragmentation in Right Ureter, Via Natural or Artificial Opening Endoscopic",
    "Nephrolithotomy for removal of calculus",
    "Nephrolithotomy for removal of staghorn calculus ",
    "Percutaneous extraction of kidney stone with fragmentation procedure",
    "Percutaneous nephrolithotomy or pyelolithotomy, lithotripsy, stone extraction, antegrade ureteroscopy, antegrade stent placement and nephrostomy tube placement, when performed, including imaging guidance; complex (eg, stone[s] > 2 cm, branching stones, st",
    "Percutaneous nephrolithotomy or pyelolithotomy, lithotripsy, stone extraction, antegrade ureteroscopy, antegrade stent placement and nephrostomy tube placement, when performed, including imaging guidance; simple (eg, stone[s] up to 2 cm in single location",
    "Pyelolithotomy",
    "Removal of calculus of renal pelvis through percutaneous nephrostomy",
    "Renal endoscopy through established nephrostomy or pyelostomy, with or without irrigation, instillation, or ureteropyelography, exclusive of radiologic service; with removal of foreign body or calculus",
    "Renal endoscopy through nephrotomy or pyelotomy, with or without irrigation, instillation, or ureteropyelography, exclusive of radiologic service; with removal of foreign body or calculus",
    "Ureteral endoscopy through established ureterostomy, with or without irrigation, instillation, or ureteropyelography, exclusive of radiologic service; with removal of foreign body or calculus",
    "Ureterolithotomy, upper one-third of ureter",
    "Ureteroscopic laser fragmentation of ureteric calculus",
    "Ureteroscopy",
    "Ureteroscopy with biopsy "]

# ICD code prefixes, matched to the UK Biobank colic-to-colic recurrence definition.
# AoU stores dotted codes; they are normalised (dots stripped) and prefix-matched.
# ICD-10 is the narrow list (N20.1 ureter, N20.2 kidney + ureter, N13.2 calculous
# hydronephrosis); ICD-9 is the 592.x prefix. Renal colic (ICD-10 N23 / ICD-9 788.0)
# is excluded as too ambiguous.
COLIC_ICD9_PREFIXES  = ("592",)                    # 592.x calculus of kidney/ureter
COLIC_ICD10_PREFIXES = ("N201", "N202", "N132")    # ureter; kidney+ureter; calculous hydronephrosis
PCNL_ICD9_PREFIXES   = ("5501", "5503", "5504")    # nephrolithotomy / perc nephrostomy +/- fragmentation
OPEN_ICD9_PREFIXES   = ("562",)                    # ureterotomy for removal of calculus

# SQL builders
def _sql_strs(xs):
    return ", ".join("'" + str(x).replace("\\", "\\\\").replace("'", "\\'") + "'" for x in xs)


def _like_any(expr, prefixes):
    return "(" + " OR ".join(f"{expr} LIKE '{p}%'" for p in prefixes) + ")"


# Normalise codes (strip dots/spaces, upper case) before prefix-matching, as the
# notebooks' _norm_code() does.
_NORM = "REPLACE(REPLACE(UPPER(src.concept_code), '.', ''), ' ', '')"
_V = "UPPER(src.vocabulary_id)"


def stone_persons_sql(P):
    """Persons with >= 1 symptomatic stone event. `P` = quoted CDR project.dataset."""
    icd_dx = (f"(({_V} LIKE '%ICD9%'  AND {_like_any(_NORM, COLIC_ICD9_PREFIXES)}) OR "
              f" ({_V} LIKE '%ICD10%' AND {_like_any(_NORM, COLIC_ICD10_PREFIXES)}))")
    icd_px = f"({_V} LIKE '%ICD9%' AND {_like_any(_NORM, PCNL_ICD9_PREFIXES + OPEN_ICD9_PREFIXES)})"
    return f"""
    SELECT DISTINCT co.person_id
    FROM {P}.condition_occurrence AS co
    LEFT JOIN {P}.concept AS std ON std.concept_id = co.condition_concept_id
    LEFT JOIN {P}.concept AS src ON src.concept_id = co.condition_source_concept_id
    WHERE std.concept_name IN ({_sql_strs(SYMPTOMATIC_DX_NAMES)})
       OR {icd_dx}
    UNION DISTINCT
    SELECT DISTINCT po.person_id
    FROM {P}.procedure_occurrence AS po
    LEFT JOIN {P}.concept AS std ON std.concept_id = po.procedure_concept_id
    LEFT JOIN {P}.concept AS src ON src.concept_id = po.procedure_source_concept_id
    WHERE std.concept_name IN ({_sql_strs(SYMPTOMATIC_PX_NAMES)})
       OR {icd_px}
"""


def cohort_sql(P, I, census_ts=CENSUS_TS):
    """The person cohort: stone formers with EHR data, aged 18-120.

    P = quoted CDR project.dataset; I = quoted index dataset.
    """
    return ("(SELECT id FROM " + I + ".T_ENT_person WHERE (has_ehr_data = true) "
            "AND (CAST(FLOOR(TIMESTAMP_DIFF(TIMESTAMP('" + census_ts + "'), age, DAY)/365.25) AS INT64) "
            "BETWEEN 18.0 AND 120.0) "
            "AND id IN (" + stone_persons_sql(P) + "))")
