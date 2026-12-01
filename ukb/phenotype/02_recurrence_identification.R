# Stone episodes and recurrences in UK Biobank from GP (Read v2/CTV3), OPCS-3/4 and ICD-9/10 codes.
# Inputs: the UKB extracts loaded by the grid Rmd (recurrence_gp_data, recurrence_data_hesin_oper,
# icd10_dates2, icd10_data_extra, icd9_data).
# Outputs (in memory): episodes_long, first_presentation, dates_detailed, event_dates_long, the ICD long
# tables, transitions_long_by_intervention; writes the KM-by-presentation PDF and CSV.
# Sourced by recurrence_models/01_prognostic_accuracy_grid_search.Rmd.

# Recurrence definition: "original" or "icd_pair" (environment variable RECURRENCE_DEFINITION).
#   original: ICD codes and in-patient diagnosis dates are split into separate long tables and joined
#             on participant_id, so each code takes every diagnosis date the participant has.
#   icd_pair: each ICD code is dated by the date array at the same position (pair_icd_by_position()),
#             main-diagnosis codes are read from diagnoses_main_icd10/_icd9 and ICD-9 uses all date arrays.
RECURRENCE_DEFINITION <- Sys.getenv("RECURRENCE_DEFINITION", "original")
stopifnot(RECURRENCE_DEFINITION %in% c("original", "icd_pair"))

library(gtsummary)

## Define lists of codes ####
# Define lists of ReadV2/3 codes for stone diagnosis
stone_list_readv2_3 <- c("7B07.", #Percutaneous nephrolithotomy
                         "7B070", #Endoscopic ultrasound fragmentation of renal calculus
                         "7B071", #Nephroscopy and electrohydraulic lithotripsy of renal calculus
                         "7B072", #Endoscopic laser fragmentation of renal calculus
                         "7B073", #Percutaneous nephrolithotomy without disintegration
                         "7B074", #Endoscopic extraction of calculus of kidney nec
                         "7B07y", #Other specified percutaneous renal stone surgery
                         "7B07z", #Percutaneous renal stone surgery NOS
                         "7B0B.", #Extracorporeal shockwave lithotripsy for renal calculus
                         "7B0B0", #Extracorporeal shockwave lithotripsy for renal calculus of unspecified size
                         "7B0B1", #Extracorporeal shockwave lithotripsy for renal calculus less than 2 cm in diameter
                         "7B0B2", #Extracorporeal shockwave treatment for renal calculus of 2 cm or more in diameter
                         "7B0By", #Other specified extracorporeal shockwave lithotripsy for renal calculus
                         "7B0Bz", #Extracorporeal shockwave lithotripsy for renal calculus NOS
                         "7B170", #Nephroscopic laser fragmentation of ureteric calculus
                         "7B171", #Other nephroscopic fragmentation of ureteric calculus
                         "7B172", #Nephroscopic removal of ureteric calculus
                         "7B18.", #Ureteroscopic operations: [therapeutic] or [ureteric calculus]
                         "7B180", #Ureteroscopic laser fragmentation of ureteric calculus
                         "7B181", #Other ureteroscopic fragmentation of ureteric calculus
                         "7B182", #Ureteroscopic removal of ureteric calculus
                         "7B19.", #Cystoscopic operation for ureteric calculus
                         "7B190", #Cystoscopic laser lithotripsy of ureteric calculus
                         "7B191", #Other cystoscopic fragmentation of ureteric calculus
                         "7B193", #Cystoscopic catheter drainage for ureteric calculus
                         "7B194", #Cystoscopic dilatation of ureter for calculus
                         "7B19y", #Other specified cystoscopic removal of ureteric calculus
                         "7B19z", #Cystoscopic removal of ureteric calculus NOS
                         "7B1C.", #Extracorporeal shockwave lithotripsy of ureteric calculus
                         "7B1C0", #Extracorporeal shockwave lithotripsy of unspecified ureteric calculus
                         "7B1C1", #Extracorporeal shockwave lithotripsy for stone in upper ureter
                         "7B1C2", #Extracorporeal shockwave lithotripsy for stone in mid-ureter
                         "7B1C3", #Extracorporeal shockwave lithotripsy for stone in lower ureter
                         "7B1Cy", #Other specified extracorporeal shockwave lithotripsy of ureteric calculus
                         "7B1Cz", #Extracorporeal shockwave lithotripsy of ureteric calculus NOS
                         "Xa8bA", #Ureteroscopic extraction of ureteric calculus without disintegration
                         "Xa6m6", #Ureteroscopic operation for ureteric calculus
                         "Xa8P3", #Cystoscopic extraction of ureteric calculus without disintegration
                         "XE0G7", #Ureteroscopic removal of ureteric calculus
                         "XE0G8", #Cystoscopic extraction of ureteric calculus
                         "1A54.", #Ureteric: [colic (& C/O)] or [pain])
                         "4G6..", #O/E - ureteric calculus
                         "K112.", #Hydronephrosis with renal and ureteral calculous obstruction
                         "K121.", #Ureteric calculus
                         "K122.", #Calculus of kidney and ureter
                         "R080.", #[D]Renal colic
                         "R0800", #[D]Renal colic, unspecified
                         "R0801", #[D]Ureteric colic
                         "R080z", #[D]Renal colic NOS
                         "X30Ps",	#Steinstrasse
                         "XE2Pu", #Ureteric colic
                         "XM0CQ", #C/O - ureteric colic
                         "X30Pr"	#Calculus in pelviureteric junction
)

colic_list_readv2_3 <- c(
  "1A54.", #Ureteric: [colic (& C/O)] or [pain])
  "4G6..", #O/E - ureteric calculus
  "K112.", #Hydronephrosis with renal and ureteral calculous obstruction
  "K121.", #Ureteric calculus
  "K122.", #Calculus of kidney and ureter
  "R080.", #[D]Renal colic
  "R0800", #[D]Renal colic, unspecified
  "R0801", #[D]Ureteric colic
  "R080z", #[D]Renal colic NOS
  "X30Ps",	#Steinstrasse
  "XE2Pu", #Ureteric colic
  "XM0CQ", #C/O - ureteric colic
  "X30Pr"	#Calculus in pelviureteric junction
)

pcnl_list_readv2_3 <- c(
  "7B07.", #Percutaneous nephrolithotomy
  "7B070", #Endoscopic ultrasound fragmentation of renal calculus
  "7B071", #Nephroscopy and electrohydraulic lithotripsy of renal calculus
  "7B073", #Percutaneous nephrolithotomy without disintegration
  "7B07y", #Other specified percutaneous renal stone surgery
  "7B07z", #Percutaneous renal stone surgery NOS
  "7B170", #Nephroscopic laser fragmentation of ureteric calculus
  "7B171", #Other nephroscopic fragmentation of ureteric calculus
  "7B172" #Nephroscopic removal of ureteric calculus
)

urs_list_readv2_3 <- c(
  "7B072", #Endoscopic laser fragmentation of renal calculus
  "7B18.", #Ureteroscopic operations: [therapeutic] or [ureteric calculus]
  "7B180", #Ureteroscopic laser fragmentation of ureteric calculus
  "7B181", #Other ureteroscopic fragmentation of ureteric calculus
  "7B182", #Ureteroscopic removal of ureteric calculus
  "7B19.", #Cystoscopic operation for ureteric calculus
  "7B190", #Cystoscopic laser lithotripsy of ureteric calculus
  "7B191", #Other cystoscopic fragmentation of ureteric calculus
  "7B193", #Cystoscopic catheter drainage for ureteric calculus
  "7B194", #Cystoscopic dilatation of ureter for calculus
  "7B19y", #Other specified cystoscopic removal of ureteric calculus
  "7B19z", #Cystoscopic removal of ureteric calculus NOS
  "Xa8bA", #Ureteroscopic extraction of ureteric calculus without disintegration
  "Xa6m6", #Ureteroscopic operation for ureteric calculus
  "Xa8P3", #Cystoscopic extraction of ureteric calculus without disintegration
  "XE0G7", #Ureteroscopic removal of ureteric calculus
  "XE0G8" #Cystoscopic extraction of ureteric calculus
)

swl_list_readv2_3 <- c(
  "7B0B.", #Extracorporeal shockwave lithotripsy for renal calculus
  "7B0B0", #Extracorporeal shockwave lithotripsy for renal calculus of unspecified size
  "7B0B1", #Extracorporeal shockwave lithotripsy for renal calculus less than 2 cm in diameter
  "7B0B2", #Extracorporeal shockwave treatment for renal calculus of 2 cm or more in diameter
  "7B0By", #Other specified extracorporeal shockwave lithotripsy for renal calculus
  "7B0Bz", #Extracorporeal shockwave lithotripsy for renal calculus NOS
  "7B1C.", #Extracorporeal shockwave lithotripsy of ureteric calculus
  "7B1C0", #Extracorporeal shockwave lithotripsy of unspecified ureteric calculus
  "7B1C1", #Extracorporeal shockwave lithotripsy for stone in upper ureter
  "7B1C2", #Extracorporeal shockwave lithotripsy for stone in mid-ureter
  "7B1C3", #Extracorporeal shockwave lithotripsy for stone in lower ureter
  "7B1Cy", #Other specified extracorporeal shockwave lithotripsy of ureteric calculus
  "7B1Cz" #Extracorporeal shockwave lithotripsy of ureteric calculus NOS
)


# Define lists of OPCS(3/4) codes for drainage and stone procedures
drainage_list_opcs3 <- c("561", #Nephrostomy and pyelostomy
                         "5611", #Nephrostomy and pyelostomy: drainage of kidney
                         "5612", #Nephrostomy and pyelostomy: drainage of renal pelvis
                         "5642", #Percutaneous puncture of kidney : other aspiration
                         "5871", #Cystoscopic operation on ureter : catheterisation of ureter, not otherwise stated
                         "5875" #Cystoscopic operation on ureter : pyelography
)

drainage_list_opcs4 <- c(
  "M062", #Drainage of kidney NEC
  "M064", #Attention to nephrostomy tube NEC
  "M132", #Percutaneous drainage of kidney
  "M133", #Percutaneous aspiration of kidney NEC
  "M136", #Percutaneous insertion of nephrostomy tube
  "M264", #Nephroscopic insertion of tubal prosthesis into ureter
  "M274", #Ureteroscopic insertion of ureteric stent
  "M284", #Endoscopic catheter drainage of calculus of ureter
  "M292", #Endoscopic insertion of tubal prosthesis into ureter NEC
  "M302", #Endoscopic catheterisation of ureter
  "M33", #Percutaneous ureteric stent procedures
  "M331", #Percutaneous insertion of metallic stent into ureter
  "M332", #Percutaneous insertion of plastic stent into ureter
  "M335", #Percutaneous insertion of ureteric stent into ureter NEC
  "M338" #Other specified percutaneous ureteric stent procedures
)

intervention_list_opcs3 <- c("563", #Removal of renal calculus
                             "5631", #Removal of renal calculus : nephrolithotomy
                             "5632", #Removal of renal calculus : pyelolithotomy
                             "5633", #Removal of renal calculus : removal without incision
                             "580", #Ureterolithotomy
                             "5872" #Cystoscopic operation on ureter : lithotomy
)

pcnl_list_opcs3 <- c(
  "5631" #Removal of renal calculus : nephrolithotomy
)

urs_list_opcs3 <- c(
  "5633", #Removal of renal calculus : removal without incision
  "5872" #Cystoscopic operation on ureter : lithotomy
)

open_list_opcs3 <- c(
  "580", #Ureterolithotomy
  "563", #Removal of renal calculus
  "5632" #Removal of renal calculus : pyelolithotomy
)

# M07, M078, M079, M26, M268 and M27 (unspecified therapeutic headings) are not included.
intervention_list_opcs4 <- c(
  "M061", #Open removal of calculus from kidney
  "M071", #Ureteroscopic laser fragmentation of calculus of kidney
  "M072", #Ureteroscopic extraction of calculus of kidney NEC
  "M09", #Therapeutic endoscopic operations on calculus of kidney
  "M091", #Endoscopic ultrasound fragmentation of calculus of kidney
  "M092", #Endoscopic electrohydraulic shockwave fragmentation of calculus of kidney
  "M093", #Endoscopic laser fragmentation of calculus of kidney
  "M094", #Endoscopic extraction of calculus of kidney NEC
  "M098", #Other specified therapeutic endoscopic operations on calculus of kidney
  "M099", #Unspecified therapeutic endoscopic operations on calculus of kidney
  "M14", #Extracorporeal fragmentation of calculus of kidney
  "M141", #Extracorporeal shock wave lithotripsy of calculus of kidney
  "M148", #Other specified extracorporeal fragmentation of calculus of kidney
  "M149", #Unspecified extracorporeal fragmentation of calculus of kidney
  "M164", #Percutaneous nephrolithotomy NEC
  "M231", #Open ureterolithotomy
  "M261", #Nephroscopic laser fragmentation of calculus of ureter
  "M262", #Nephroscopic fragmentation of calculus of ureter NEC
  "M263", #Nephroscopic extraction of calculus of ureter
  "M271", #Ureteroscopic laser fragmentation of calculus of ureter
  "M272", #Ureteroscopic fragmentation of calculus of ureter NEC
  "M273", #Ureteroscopic extraction of calculus of ureter
  "M28", #Other endoscopic removal of calculus from ureter
  "M281", #Endoscopic laser fragmentation of calculus of ureter NEC
  "M282", #Endoscopic fragmentation of calculus of ureter NEC
  "M283", #Endoscopic extraction of calculus of ureter NEC
  "M288", #Other specified other endoscopic removal of calculus from ureter
  "M289", #Unspecified other endoscopic removal of calculus from ureter
  "M31", #Extracorporeal fragmentation of calculus of ureter
  "M311", #Extracorporeal shockwave lithotripsy of calculus of ureter
  "M318", #Other specified extracorporeal fragmentation of calculus of ureter
  "M319" #Unspecified extracorporeal fragmentation of calculus of ureter
)

swl_list_opcs4 <- c(
  "M31", #Extracorporeal fragmentation of calculus of ureter
  "M311", #Extracorporeal shockwave lithotripsy of calculus of ureter
  "M318", #Other specified extracorporeal fragmentation of calculus of ureter
  "M319", #Unspecified extracorporeal fragmentation of calculus of ureter
  "M14", #Extracorporeal fragmentation of calculus of kidney
  "M141", #Extracorporeal shock wave lithotripsy of calculus of kidney
  "M148", #Other specified extracorporeal fragmentation of calculus of kidney
  "M149" #Unspecified extracorporeal fragmentation of calculus of kidney

)

pcnl_list_opcs4 <- c(
  "M091", #Endoscopic ultrasound fragmentation of calculus of kidney
  "M092", #Endoscopic electrohydraulic shockwave fragmentation of calculus of kidney
  "M093", #Endoscopic laser fragmentation of calculus of kidney
  "M094", #Endoscopic extraction of calculus of kidney NEC
  "M098", #Other specified therapeutic endoscopic operations on calculus of kidney
  "M099", #Unspecified therapeutic endoscopic operations on calculus of kidney
  "M09", #Therapeutic endoscopic operations on calculus of kidney
  "M164", #Percutaneous nephrolithotomy NEC
  "M261", #Nephroscopic laser fragmentation of calculus of ureter
  "M262", #Nephroscopic fragmentation of calculus of ureter NEC
  "M263" #Nephroscopic extraction of calculus of ureter
)

urs_list_opcs4 <- c(
  "M271", #Ureteroscopic laser fragmentation of calculus of ureter
  "M272", #Ureteroscopic fragmentation of calculus of ureter NEC
  "M273", #Ureteroscopic extraction of calculus of ureter
  "M28", #Other endoscopic removal of calculus from ureter
  "M281", #Endoscopic laser fragmentation of calculus of ureter NEC
  "M282", #Endoscopic fragmentation of calculus of ureter NEC
  "M283", #Endoscopic extraction of calculus of ureter NEC
  "M288", #Other specified other endoscopic removal of calculus from ureter
  "M289", #Unspecified other endoscopic removal of calculus from ureter
  "M071", #Ureteroscopic laser fragmentation of calculus of kidney
  "M072" #Ureteroscopic extraction of calculus of kidney NEC
)

open_list_opcs4 <- c(
  "M061", #Open removal of calculus from kidney
  "M231" #Open ureterolithotomy
)

# 5995 and 560 are not included.
icd9_list_colic_intervention <- c("5501", #Nephrolithotomy
                                  "5503", #Percutaneous nephrostomy without fragmentation
                                  "5504", #Percutaneous nephrostomy with fragmentation
                                  "562", #Ureterotomy for removal of calculus
                                  "592", #Calculus of kidney and ureter
                                  "5921" #Calculus of ureter
)

open_list_icd9 <- c(
  "562" #Ureterotomy for removal of calculus
)

pcnl_list_icd9 <- c(
  "5501", #Nephrolithotomy
  "5503", #Percutaneous nephrostomy without fragmentation
  "5504" #Percutaneous nephrostomy with fragmentation
)
colic_list_icd9 <- c(
  "592", #Calculus of kidney and ureter
  "5921" #Calculus of ureter
)

# N23 (unspecified renal colic) is not included.
icd10_list_colic_intervention <- c(
  "N201", #Calculus of ureter
  "N202", #Calculus of kidney with calculus of ureter
  "N132", #Hydronephrosis with renal and ureteral calculous obstruction
  "N20.1",
  "N20.2",
  "N13.2"
)

colic_list_icd10 <- c(
  "N201", #Calculus of ureter
  "N202", #Calculus of kidney with calculus of ureter
  "N132" #Hydronephrosis with renal and ureteral calculous obstruction
)


## Diagnostic codes
# X30Pm, 14D3. and K12z. are not included.
stone_list_readv2_3_diagnostic <- c("C3411", #(Uric acid nephrolithiasis) or (renal stone - uric acid)
                                    "K12..", #Urinary calculus (& [kidney &/or ureter)
                                    "K120.", #(Calculus of kidney) or (nephrolithiasis NOS)
                                    "K1200", #Staghorn calculus
                                    "K120z", #Renal calculus NOS
                                    "Kyu3.", #Urolithiasis
                                    "X30Po",	#Calyceal renal calculus
                                    "X30Pp",	#Calculus in calyceal diverticulum
                                    "X30Pq",	#Calculus in renal pelvis
                                    "X30Pr",	#Calculus in pelviureteric junction
                                    "X30Pt",	#X-linked recessive nephrolithiasis with renal failure
                                    "X30Pl", #Urolithiasis
                                    "X30Pn", #Nephrolithiasis NOS
                                    "XE0dj", #Calculus of kidney and ureter
                                    "XE0dk" #Calculus of kidney
)

# 5929 (urinary calculus, unspecified) is not included.
icd9_list_diagnostic <- c("5920", #Calculus of kidney
                          "5920A" #Calculus of kidney
)

# N209 (urinary calculus, unspecified) is not included.
icd10_list_diagnostic <- c(
  "N20", #Calculus of kidney
  "N200" #Calculus of kidney
)


## Sort GP Data ####

# Get final date data for GP data
final_gp_date <- recurrence_gp_data %>% subset(select = c(participant_id,
                                                          date_clinical_code_was_entered))
final_gp_date <- final_gp_date %>% drop_na(date_clinical_code_was_entered)
final_gp_date$date_clinical_code_was_entered <- as.Date(final_gp_date$date_clinical_code_was_entered)
gp_last_dates <- final_gp_date %>%
  group_by(participant_id) %>%
  summarize(
    first_date = min(date_clinical_code_was_entered),
    last_date = max(date_clinical_code_was_entered)
  )

gp_last_dates <- gp_last_dates %>% mutate(follow_up = (last_date - first_date)/30)

# filter across recurrence_gp_data to find cases
recurrence_gp_data_1 <- recurrence_gp_data %>% mutate(
  stone_case = case_when(
    read_v2_code  %in% stone_list_readv2_3 |
      ctv3_read_v3_code %in% stone_list_readv2_3 ~ 1,
    TRUE ~ 0),
  initial_code = case_when(
    read_v2_code %in% stone_list_readv2_3 ~ read_v2_code,
    ctv3_read_v3_code %in% stone_list_readv2_3 ~ ctv3_read_v3_code,
    TRUE ~ NA_character_
  )
)
recurrence_gp_data_1 <- recurrence_gp_data_1 %>% filter(stone_case == 1) %>% subset(select = c(participant_id,
                                                                                               stone_case,
                                                                                               initial_code,
                                                                                               date_clinical_code_was_entered))

recurrence_gp_data_1$date_clinical_code_was_entered <- as.Date(recurrence_gp_data_1$date_clinical_code_was_entered)
recurrence_gp_data_1$stone_case <- as.factor(recurrence_gp_data_1$stone_case)
recurrence_gp_data_1 <- recurrence_gp_data_1 %>% drop_na(date_clinical_code_was_entered)

recurrence_gp_data_1 <- recurrence_gp_data_1 %>% mutate(
  initial_presentation = case_when(
    initial_code %in% pcnl_list_readv2_3 ~ "PCNL",
    initial_code %in% colic_list_readv2_3 ~ "Colic",
    initial_code %in% urs_list_readv2_3 ~ "URS",
    initial_code %in% swl_list_readv2_3 ~ "ESWL"
  )
)


## Sort OPCS data ####

recurrence_data_hesin_oper$date_of_operation <-
  as.Date(recurrence_data_hesin_oper$date_of_operation)

# Get final date data for OPCS data
recurrence_data_hesin_oper_final_date <- recurrence_data_hesin_oper %>% subset(select = c(participant_id,
                                                                                          date_of_operation))
recurrence_data_hesin_oper_final_date <- recurrence_data_hesin_oper_final_date %>% drop_na(date_of_operation)
recurrence_data_hesin_oper_final_date$date_of_operation <- as.Date(recurrence_data_hesin_oper_final_date$date_of_operation)
operation_last_dates <- recurrence_data_hesin_oper_final_date %>%
  group_by(participant_id) %>%
  summarize(
    first_date = min(date_of_operation),
    last_date = max(date_of_operation)
  )

operation_last_dates <- operation_last_dates %>% mutate(follow_up = (last_date - first_date)/30)

# Flag drainage and definitive stone interventions in the OPCS records
recurrence_data_hesin_oper$operative_procedures_opcs3 <- as.character(recurrence_data_hesin_oper$operative_procedures_opcs3)

recurrence_data_hesin_oper1 <- recurrence_data_hesin_oper %>% mutate(
  drainage = case_when(
    operative_procedures_opcs3 %in% drainage_list_opcs3 |
      operative_procedures_opcs4 %in% drainage_list_opcs4 ~ 1,
    TRUE ~ 0),
  definitive_intervention = case_when(
    operative_procedures_opcs3 %in% intervention_list_opcs3 |
      operative_procedures_opcs4 %in% intervention_list_opcs4 ~ 1,
    TRUE ~ 0),
  initial_code_opcs3 = case_when(
    operative_procedures_opcs3 %in% intervention_list_opcs3 ~ operative_procedures_opcs3,
    TRUE ~ NA_character_),
  initial_code_opcs4 = case_when(
    operative_procedures_opcs4 %in% intervention_list_opcs4 ~ operative_procedures_opcs4,
    TRUE ~ NA_character_
  )
)


stone_cases_intervention <- recurrence_data_hesin_oper1 %>% filter(definitive_intervention == 1) %>% subset(select = c(participant_id,
                                                                                                                       definitive_intervention,
                                                                                                                       initial_code_opcs3,
                                                                                                                       initial_code_opcs4,
                                                                                                                       date_of_operation))

stone_cases_intervention$date_of_operation <- as.Date(stone_cases_intervention$date_of_operation)
stone_cases_intervention$definitive_intervention <- as.factor(stone_cases_intervention$definitive_intervention)
stone_cases_intervention <- stone_cases_intervention %>% drop_na(date_of_operation)

stone_cases_intervention <- stone_cases_intervention %>% mutate(
  initial_presentation = case_when(
    initial_code_opcs3 %in% pcnl_list_opcs3 |
      initial_code_opcs4 %in% pcnl_list_opcs4  ~ "PCNL",
    initial_code_opcs4 %in% swl_list_opcs4 ~ "ESWL",
    initial_code_opcs3 %in% urs_list_opcs3 |
      initial_code_opcs4 %in% urs_list_opcs4  ~ "URS",
    initial_code_opcs3 %in% open_list_opcs3 |
      initial_code_opcs4 %in% open_list_opcs4  ~ "Open"
  )
)


## Sort ICD 10 Data ####


# icd_pair: pair each ICD code with the date array at the same position. Array columns are
# ordered by their numeric index, not by file order.
if (RECURRENCE_DEFINITION == "icd_pair") {
  pair_icd_by_position <- function(df, dx_col, date_prefix) {
    date_cols <- grep(paste0("^", date_prefix, "[0-9]+$"), names(df), value = TRUE)
    date_cols <- date_cols[order(as.integer(sub(date_prefix, "", date_cols, fixed = TRUE)))]
    codes <- df %>%
      dplyr::select(participant_id, diagnostic_code = dplyr::all_of(dx_col)) %>%
      dplyr::filter(!is.na(diagnostic_code), diagnostic_code != "") %>%
      tidyr::separate_rows(diagnostic_code, sep = "\\|") %>%
      dplyr::group_by(participant_id) %>%
      dplyr::mutate(pos = dplyr::row_number() - 1L) %>%
      dplyr::ungroup()
    dates <- data.table::as.data.table(
      df[df$participant_id %in% codes$participant_id, c("participant_id", date_cols)])
    dates[, (date_cols) := lapply(.SD, as.character), .SDcols = date_cols]
    dates <- data.table::melt(dates, id.vars = "participant_id", measure.vars = date_cols,
                              variable.name = "pos", value.name = "date_of_code",
                              na.rm = TRUE, variable.factor = FALSE)
    dates <- dates[date_of_code != ""][, pos := as.integer(sub(date_prefix, "", pos, fixed = TRUE))]
    out <- dplyr::inner_join(codes, tibble::as_tibble(dates), by = c("participant_id", "pos"))
    cat(sprintf("pair_icd_by_position(%s): %d codes, %d dated at the same position (%d undated)\n",
                dx_col, nrow(codes), nrow(out), nrow(codes) - nrow(out)))
    out %>% dplyr::select(participant_id, diagnostic_code, date_of_code)
  }
}

# ICD 10 dates data
icd10_dates1 <- icd10_dates2 %>%
  mutate(across(
    starts_with("date_of_first_in_patient_diagnosis_icd10_array_"),
    ~ as.Date(.x)
  ))


if (RECURRENCE_DEFINITION == "original") {
  icd10_dates4 <-
    icd10_dates2 %>% unite(
      icd_dates,
      starts_with("date_of_first_in_patient_diagnosis_icd10_array_"),
      sep = "|",
      remove = TRUE
    )

  icd10_dates4_long <- icd10_dates4 %>%
    pivot_longer(cols = c(diagnoses_icd10, icd_dates),
                 names_to = "variable",
                 values_to = "value",
                 names_prefix = "icd_") %>%
    separate_rows(value, sep = "\\|")

  icd10_dates4_long <- icd10_dates4_long %>% subset(value != "NA")


  icd10_dates4_long_dates <- icd10_dates4_long %>% subset(variable == "dates") %>% mutate(date_of_code = value,
                                                                                          .keep = "all") %>% dplyr::select(
                                                                                            participant_id,
                                                                                            date_of_code
                                                                                          )
  icd10_dates4_long_diagnoses <- icd10_dates4_long %>% subset(variable == "diagnoses_icd10") %>% mutate(diagnostic_code = value,
                                                                                                        .keep = "all") %>% dplyr::select(
                                                                                                          participant_id,
                                                                                                          age_at_recruitment,
                                                                                                          diagnostic_code
                                                                                                        )
  icd10_dates4_long2 <- full_join(
    icd10_dates4_long_diagnoses,
    icd10_dates4_long_dates,
    by = "participant_id"
  )

  icd10_dates4_long3 <- icd10_dates4_long2 %>% subset(select = c(participant_id,
                                                                 diagnostic_code,
                                                                 date_of_code))
} else {

  icd10_dates4_long3 <- pair_icd_by_position(
    icd10_dates2, "diagnoses_icd10", "date_of_first_in_patient_diagnosis_icd10_array_")
}

chunk_size <- 10000  # split diagnostic_code into icd_code and description in chunks

total_rows <- nrow(icd10_dates4_long3)
num_chunks <- ceiling(total_rows / chunk_size)

chunk_list <- list()

for (i in 1:num_chunks) {
  start_row <- (i - 1) * chunk_size + 1
  end_row <- min(i * chunk_size, total_rows)

  chunk <- icd10_dates4_long3[start_row:end_row, ]

  chunk_separated <- chunk %>%
    separate(
      diagnostic_code,
      into = c("icd_code", "description"),
      sep = " ",
      extra = "merge",
      fill = "right"
    )

  chunk_list[[i]] <- chunk_separated

  cat("Processed chunk", i, "of", num_chunks, "\n")
}

icd10_dates4_long3_separated <- bind_rows(chunk_list)


icd10_dates4_long_stone_cases <- icd10_dates4_long3_separated %>%
  mutate(
    stone_case = case_when(icd_code %in%  icd10_list_colic_intervention ~ 1,
                           TRUE ~ 0
    ))

icd10_dates4_long_stone_cases1 <- icd10_dates4_long_stone_cases %>% subset(stone_case == 1)

icd10_dates4_long_stone_cases1 <- icd10_dates4_long_stone_cases1 %>%
  mutate(
    initial_presentation = ifelse(stone_case == TRUE,
                                  "Colic",
                                  NA
    )
  )


# Get final date data for ICD10 dates data
final_icd10_date <- icd10_dates1 %>%
  rowwise() %>%
  mutate(
    first_date = min(c_across(starts_with("date_of_first_in_patient_diagnosis_icd10_array_")), na.rm = TRUE),
    last_date = max(c_across(starts_with("date_of_first_in_patient_diagnosis_icd10_array_")), na.rm = TRUE)
  ) %>%
  ungroup()

final_icd10_date <- final_icd10_date %>% mutate(follow_up = (last_date - first_date)/30)
final_icd10_date <- final_icd10_date %>% subset(select = c(participant_id,
                                                           first_date,
                                                           last_date,
                                                           follow_up))


# ICD10 Extra data
icd10_data_extra1 <- icd10_data_extra %>%
  mutate(across(
    starts_with("date_of_first_in_patient_diagnosis_main_icd10_array_"),
    ~ as.Date(.x)
  ))

icd10_data_extra2 <- icd10_data_extra1 %>%
  separate(col = diagnoses_main_icd10,
           into = paste0("diagnosis_main_icd10_", 1:75),
           sep = "\\|")

# Get final date data for ICD10 dates data
final_icd10_date_extra <- icd10_data_extra2 %>%
  rowwise() %>%
  mutate(
    first_date = min(c_across(starts_with("date_of_first_in_patient_diagnosis_main_icd10_array_")), na.rm = TRUE),
    last_date = max(c_across(starts_with("date_of_first_in_patient_diagnosis_main_icd10_array_")), na.rm = TRUE)
  ) %>%
  ungroup()

final_icd10_date_extra <- final_icd10_date_extra %>% mutate(follow_up = (last_date - first_date)/30)
final_icd10_date_extra <- final_icd10_date_extra %>% subset(select = c(participant_id,
                                                                       first_date,
                                                                       last_date,
                                                                       follow_up))


# ICD 10 main-diagnosis dates data
icd10_data_extra1 <- icd10_data_extra %>%
  mutate(across(
    starts_with("date_of_first_in_patient_diagnosis_main_icd10_array_"),
    ~ as.Date(.x)
  ))


if (RECURRENCE_DEFINITION == "original") {
  icd10_dates_extra4 <-
    icd10_data_extra1 %>% unite(
      icd_dates,
      starts_with("date_of_first_in_patient_diagnosis_main_icd10_array_"),
      sep = "|",
      remove = TRUE
    )

  icd10_dates4_extra_long <- icd10_dates_extra4 %>%
    pivot_longer(cols = c(diagnoses_main_icd10, icd_dates),
                 names_to = "variable",
                 values_to = "value",
                 names_prefix = "icd_") %>%
    separate_rows(value, sep = "\\|")

  icd10_dates4_extra_long <- icd10_dates4_extra_long %>% subset(value != "NA")


  icd10_dates4_extra_long_dates <- icd10_dates4_extra_long %>% subset(variable == "dates") %>% mutate(date_of_code = value,
                                                                                                      .keep = "all")
  icd10_dates4_extra_long_diagnoses <- icd10_dates4_extra_long %>% subset(variable == "diagnoses_icd10") %>% mutate(diagnostic_code = value,
                                                                                                                    .keep = "all")
  icd10_dates4_extra_long2 <- merge(
    icd10_dates4_extra_long_diagnoses,
    icd10_dates4_extra_long_dates,
    by.x = "participant_id",
    by.y = "participant_id",
    all.x = TRUE,
    all.y = TRUE
  )

  icd10_dates4_extra_long3 <- icd10_dates4_extra_long2 %>% subset(select = c(participant_id,
                                                                             diagnostic_code,
                                                                             date_of_code))
} else {
  icd10_dates4_extra_long3 <- pair_icd_by_position(
    icd10_data_extra1, "diagnoses_main_icd10", "date_of_first_in_patient_diagnosis_main_icd10_array_")
}

## Amalgamate data ####
chunk_size <- 10000  # split diagnostic_code into icd_code and description in chunks

total_rows <- nrow(icd10_dates4_extra_long3)
num_chunks <- ceiling(total_rows / chunk_size)

chunk_list <- list()

for (i in 1:num_chunks) {
  start_row <- (i - 1) * chunk_size + 1
  end_row <- min(i * chunk_size, total_rows)

  chunk <- icd10_dates4_long3[start_row:end_row, ]

  chunk_separated <- chunk %>%
    separate(
      diagnostic_code,
      into = c("icd_code", "description"),
      sep = " ",
      extra = "merge",
      fill = "right"
    )

  chunk_list[[i]] <- chunk_separated

  cat("Processed chunk", i, "of", num_chunks, "\n")
}

icd10_dates4_extra_long3_separated <- bind_rows(chunk_list)


### Pivot data ####
icd10_dates4_extra_long_stone_cases <- icd10_dates4_extra_long3_separated %>%
  mutate(
    stone_case = case_when(icd_code %in%  icd10_list_colic_intervention ~ 1,
                           TRUE ~ 0)
  )

icd10_dates4_extra_long_stone_cases <- icd10_dates4_extra_long_stone_cases %>% mutate(
  initial_presentation = ifelse(stone_case == 1, "Colic", NA)
)

icd10_dates4_extra_long_stone_cases1 <- icd10_dates4_extra_long_stone_cases %>% subset(stone_case == 1)


## Sort ICD 9 ####
icd9_dates1 <- icd9_data %>% subset(select = c(participant_id,
                                               diagnoses_icd9,
                                               date_of_first_in_patient_diagnosis_icd9_array_0,
                                               date_of_first_in_patient_diagnosis_icd9_array_1,
                                               date_of_first_in_patient_diagnosis_icd9_array_2,
                                               date_of_first_in_patient_diagnosis_icd9_array_3,
                                               date_of_first_in_patient_diagnosis_icd9_array_4,
                                               date_of_first_in_patient_diagnosis_icd9_array_5,
                                               date_of_first_in_patient_diagnosis_icd9_array_6,
                                               date_of_first_in_patient_diagnosis_icd9_array_7,
                                               date_of_first_in_patient_diagnosis_icd9_array_8,
                                               date_of_first_in_patient_diagnosis_icd9_array_9,
                                               date_of_first_in_patient_diagnosis_icd9_array_10,
                                               date_of_first_in_patient_diagnosis_icd9_array_11,
                                               date_of_first_in_patient_diagnosis_icd9_array_12,
                                               date_of_first_in_patient_diagnosis_icd9_array_13,
                                               date_of_first_in_patient_diagnosis_icd9_array_14,
                                               date_of_first_in_patient_diagnosis_icd9_array_15,
                                               date_of_first_in_patient_diagnosis_icd9_array_16,
                                               date_of_first_in_patient_diagnosis_icd9_array_17,
                                               date_of_first_in_patient_diagnosis_icd9_array_18,
                                               date_of_first_in_patient_diagnosis_icd9_array_19,
                                               date_of_first_in_patient_diagnosis_icd9_array_20,
                                               date_of_first_in_patient_diagnosis_icd9_array_21,
                                               date_of_first_in_patient_diagnosis_icd9_array_22,
                                               date_of_first_in_patient_diagnosis_icd9_array_23,
                                               date_of_first_in_patient_diagnosis_icd9_array_24,
                                               date_of_first_in_patient_diagnosis_icd9_array_25,
                                               date_of_first_in_patient_diagnosis_icd9_array_26,
                                               date_of_first_in_patient_diagnosis_icd9_array_27,
                                               date_of_first_in_patient_diagnosis_icd9_array_28,
                                               date_of_first_in_patient_diagnosis_icd9_array_29,
                                               date_of_first_in_patient_diagnosis_icd9_array_30,
                                               date_of_first_in_patient_diagnosis_icd9_array_31,
                                               date_of_first_in_patient_diagnosis_icd9_array_32,
                                               date_of_first_in_patient_diagnosis_icd9_array_33,
                                               date_of_first_in_patient_diagnosis_icd9_array_34,
                                               date_of_first_in_patient_diagnosis_icd9_array_35,
                                               date_of_first_in_patient_diagnosis_icd9_array_36,
                                               date_of_first_in_patient_diagnosis_icd9_array_37,
                                               date_of_first_in_patient_diagnosis_icd9_array_38,
                                               date_of_first_in_patient_diagnosis_icd9_array_39,
                                               date_of_first_in_patient_diagnosis_icd9_array_40,
                                               date_of_first_in_patient_diagnosis_icd9_array_41,
                                               date_of_first_in_patient_diagnosis_icd9_array_42,
                                               date_of_first_in_patient_diagnosis_icd9_array_43,
                                               date_of_first_in_patient_diagnosis_icd9_array_44,
                                               date_of_first_in_patient_diagnosis_icd9_array_45,
                                               date_of_first_in_patient_diagnosis_icd9_array_46)) %>% as_tibble()

icd9_data_extra <- icd9_data %>% subset(select = c(participant_id,
                                                   diagnoses_main_icd9,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_0,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_1,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_2,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_3,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_4,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_5,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_6,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_7,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_8,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_9,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_10,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_11,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_12,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_13,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_14,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_15,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_16,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_17,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_18,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_19,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_20,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_21,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_22,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_23,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_24,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_25,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_26,
                                                   date_of_first_in_patient_diagnosis_main_icd9_array_27)) %>% as_tibble()

# ICD 9 dates data
icd9_dates2 <- icd9_dates1 %>%
  mutate(across(
    starts_with("date_of_first_in_patient_diagnosis_main_icd9_array_"),
    ~ as.Date(.x)
  ))

icd9_dates1<- icd9_dates2 %>%
  separate(col = diagnoses_icd9,
           into = paste0("diagnosis_icd9_", 1:47),
           sep = "\\|")

# Get final date data for ICD9 dates data
final_icd9_date <- icd9_dates1 %>%
  mutate(
    first_date = do.call(pmin, c(across(starts_with("date_of_first_in_patient_diagnosis_icd9_array_")), na.rm = TRUE)),
    last_date  = do.call(pmax, c(across(starts_with("date_of_first_in_patient_diagnosis_icd9_array_")), na.rm = TRUE)),
    first_date = as.Date(first_date),
    last_date = as.Date(last_date)
  )

final_icd9_date <- final_icd9_date %>% mutate(follow_up = (last_date - first_date)/30)
final_icd9_date <- final_icd9_date %>% subset(select = c(participant_id,
                                                         first_date,
                                                         last_date,
                                                         follow_up))

if (RECURRENCE_DEFINITION == "original") {
  icd9_dates4 <-
    icd9_dates2 %>% unite(
      icd_dates,
      starts_with("date_of_first_in_patient_diagnosis_icd9_array_"),
      sep = "|",
      remove = TRUE
    )

  icd9_dates4_long <- icd9_dates4 %>%
    pivot_longer(cols = c(diagnoses_icd9, icd_dates),
                 names_to = "variable",
                 values_to = "value",
                 names_prefix = "icd_") %>%
    separate_rows(value, sep = "\\|")

  icd9_dates4_long <- icd9_dates4_long %>% subset(value != "NA")


  icd9_dates4_long_dates <- icd9_dates4_long %>% subset(variable == "dates") %>% mutate(date_of_code = value,
                                                                                        .keep = "all")
  icd9_dates4_long_diagnoses <- icd9_dates4_long %>% subset(variable == "diagnoses_icd9") %>% mutate(diagnostic_code = value,
                                                                                                     .keep = "all")
  icd9_dates4_long2 <- merge(
    icd9_dates4_long_diagnoses,
    icd9_dates4_long_dates,
    by.x = "participant_id",
    by.y = "participant_id",
    all.x = TRUE,
    all.y = TRUE
  )

  icd9_dates4_long3 <- icd9_dates4_long2 %>% subset(select = c(participant_id,
                                                               diagnostic_code,
                                                               date_of_code))
} else {
  # all 47 date arrays from icd9_data
  icd9_dates4_long3 <- pair_icd_by_position(
    icd9_data, "diagnoses_icd9", "date_of_first_in_patient_diagnosis_icd9_array_")
}


## Amalgamate data 2 ####
chunk_size <- 10000  # split diagnostic_code into icd_code and description in chunks

total_rows <- nrow(icd9_dates4_long3)
num_chunks <- ceiling(total_rows / chunk_size)

chunk_list <- list()

for (i in 1:num_chunks) {
  start_row <- (i - 1) * chunk_size + 1
  end_row <- min(i * chunk_size, total_rows)

  chunk <- icd9_dates4_long3[start_row:end_row, ]

  chunk_separated <- chunk %>%
    separate(
      diagnostic_code,
      into = c("icd_code", "description"),
      sep = " ",
      extra = "merge",
      fill = "right"
    )

  chunk_list[[i]] <- chunk_separated

  cat("Processed chunk", i, "of", num_chunks, "\n")
}

icd9_dates4_long3_separated <- bind_rows(chunk_list)

### Pivot data 2 ####
icd9_dates4_long_stone_cases <- icd9_dates4_long3_separated %>%
  mutate(
    stone_case = case_when(icd_code %in%  icd9_list_colic_intervention ~ 1,
                           TRUE ~ 0)
  )

icd9_dates4_long_stone_cases1 <- icd9_dates4_long_stone_cases %>% subset(stone_case == 1)

icd9_dates4_long_stone_cases1 <- icd9_dates4_long_stone_cases1 %>% mutate(
  initial_presentation = case_when(
    icd_code %in% pcnl_list_icd9 ~ "PCNL",
    icd_code %in% open_list_icd9  ~ "Open",
    icd_code %in% colic_list_icd9  ~ "Colic"
  )
)

# ICD 9 main-diagnosis data

icd9_data_extra1 <- icd9_data_extra %>%
  mutate(across(
    starts_with("date_of_first_in_patient_diagnosis_main_icd9_array_"),
    ~ as.Date(.x)
  ))


# Get final date data for ICD9 main-diagnosis data
final_icd9_date_extra <- icd9_data_extra1 %>%
  mutate(
    first_date = do.call(pmin, c(across(starts_with("date_of_first_in_patient_diagnosis_main_icd9_array_")), na.rm = TRUE)),
    last_date  = do.call(pmax, c(across(starts_with("date_of_first_in_patient_diagnosis_main_icd9_array_")), na.rm = TRUE)),
    first_date = as.Date(first_date),
    last_date = as.Date(last_date)
  )

final_icd9_date_extra <- final_icd9_date_extra %>% mutate(follow_up = (last_date - first_date)/30)
final_icd9_date_extra <- final_icd9_date_extra %>% subset(select = c(participant_id,
                                                                     first_date,
                                                                     last_date,
                                                                     follow_up))

if (RECURRENCE_DEFINITION == "original") {
  icd9_dates4_extra <-
    icd9_data_extra1 %>% unite(
      icd_dates,
      starts_with("date_of_first_in_patient_diagnosis_main_icd9_array_"),
      sep = "|",
      remove = TRUE
    )

  icd9_dates4_extra_long <- icd9_dates4_extra %>%
    pivot_longer(cols = c(diagnoses_main_icd9, icd_dates),
                 names_to = "variable",
                 values_to = "value",
                 names_prefix = "icd_") %>%
    separate_rows(value, sep = "\\|")

  icd9_dates4_extra_long <- icd9_dates4_extra_long %>% subset(value != "NA")


  icd9_dates4_extra_long_dates <- icd9_dates4_extra_long %>% subset(variable == "dates") %>% mutate(date_of_code = value,
                                                                                                    .keep = "all")
  icd9_dates4_extra_long_diagnoses <- icd9_dates4_extra_long %>% subset(variable == "diagnoses_icd9") %>% mutate(diagnostic_code = value,
                                                                                                                 .keep = "all")
  icd9_dates4_extra_long2 <- merge(
    icd9_dates4_extra_long_diagnoses,
    icd9_dates4_extra_long_dates,
    by.x = "participant_id",
    by.y = "participant_id",
    all.x = TRUE,
    all.y = TRUE
  )

  icd9_dates4_extra_long3 <- icd9_dates4_extra_long2 %>% subset(select = c(participant_id,
                                                                           diagnostic_code,
                                                                           date_of_code))
} else {
  # all 28 main-diagnosis date arrays from icd9_data
  icd9_dates4_extra_long3 <- pair_icd_by_position(
    icd9_data, "diagnoses_main_icd9", "date_of_first_in_patient_diagnosis_main_icd9_array_")
}

## Amalgamate data 3 ####
chunk_size <- 10000  # split diagnostic_code into icd_code and description in chunks

total_rows <- nrow(icd9_dates4_long3)
num_chunks <- ceiling(total_rows / chunk_size)

chunk_list <- list()

for (i in 1:num_chunks) {
  start_row <- (i - 1) * chunk_size + 1
  end_row <- min(i * chunk_size, total_rows)

  chunk <- icd9_dates4_extra_long3[start_row:end_row, ]

  chunk_separated <- chunk %>%
    separate(
      diagnostic_code,
      into = c("icd_code", "description"),
      sep = " ",
      extra = "merge",
      fill = "right"
    )

  chunk_list[[i]] <- chunk_separated

  cat("Processed chunk", i, "of", num_chunks, "\n")
}

icd9_dates4_extra_long3_separated <- bind_rows(chunk_list)


### Pivot data 3 ####
icd9_dates4_extra_long_stone_cases <- icd9_dates4_extra_long3_separated %>%
  mutate(
    stone_case = case_when(icd_code %in%  icd9_list_colic_intervention ~ 1,
                           TRUE ~ 0)
  )

icd9_dates4_extra_long_stone_cases1 <- icd9_dates4_extra_long_stone_cases %>% subset(stone_case == 1)

icd9_dates4_extra_long_stone_cases1 <- icd9_dates4_extra_long_stone_cases1 %>% mutate(
  initial_presentation = case_when(
    icd_code %in% pcnl_list_icd9 ~ "PCNL",
    icd_code %in% open_list_icd9  ~ "Open",
    icd_code %in% colic_list_icd9  ~ "Colic"
  )
)


## Finalise dataset ####
# Overall length of follow-up
participant_id_list <-
  cbind(
    participant_id = c(
      gp_last_dates$participant_id,
      operation_last_dates$participant_id,
      final_icd10_date$participant_id,
      final_icd10_date_extra$participant_id,
      final_icd9_date$participant_id,
      final_icd9_date_extra$participant_id
    ),
    first_date = as.Date(c(
      gp_last_dates$first_date,
      operation_last_dates$first_date,
      final_icd10_date$first_date,
      final_icd10_date_extra$first_date,
      final_icd9_date$first_date,
      final_icd9_date_extra$first_date
    )),
    last_date = as.Date(c(
      gp_last_dates$last_date,
      operation_last_dates$last_date,
      final_icd10_date$last_date,
      final_icd10_date_extra$last_date,
      final_icd9_date$last_date,
      final_icd9_date_extra$last_date
    ))
  ) %>% as_tibble()

participant_ids <- participant_id_list %>% distinct(participant_id)
participant_id_list$first_date <- as.Date(participant_id_list$first_date)
participant_id_list$last_date <- as.Date(participant_id_list$last_date)

overall_follow_up <-
  participant_id_list %>% group_by(participant_id) %>%
  summarise(first_date = min(first_date),
            last_date = max(last_date)) %>%
  mutate(follow_up = last_date - first_date)

overall_follow_up$follow_up <- as.numeric(overall_follow_up$follow_up, units = "days")


## Time to event data ####

icd10_dates4_long_stone_cases2 <- icd10_dates4_long_stone_cases1 %>% subset(select = c(participant_id,
                                                                                       stone_case,
                                                                                       initial_presentation,
                                                                                       date_of_code))

icd10_dates4_extra_long_stone_cases2 <- icd10_dates4_extra_long_stone_cases1 %>% subset(select = c(participant_id,
                                                                                                   stone_case,
                                                                                                   initial_presentation,
                                                                                                   date_of_code))

icd9_dates4_long_stone_cases2 <- icd9_dates4_long_stone_cases1 %>% subset(select = c(participant_id,
                                                                                     stone_case,
                                                                                     initial_presentation,
                                                                                     date_of_code))

icd9_dates4_extra_long_stone_cases2 <- icd9_dates4_extra_long_stone_cases1 %>% subset(select = c(participant_id,
                                                                                                 stone_case,
                                                                                                 initial_presentation,
                                                                                                 date_of_code))

icd10_dates4_long_stone_cases2$stone_case <- as.integer(as.factor(icd10_dates4_long_stone_cases2$stone_case))
icd10_dates4_long_stone_cases2$date_of_code <- as.Date(icd10_dates4_long_stone_cases2$date_of_code)

icd10_dates4_extra_long_stone_cases2$stone_case <- as.integer(as.factor(icd10_dates4_extra_long_stone_cases2$stone_case))
icd10_dates4_extra_long_stone_cases2$date_of_code <- as.Date(icd10_dates4_extra_long_stone_cases2$date_of_code)

icd9_dates4_long_stone_cases2$stone_case <- as.integer(as.factor(icd9_dates4_long_stone_cases2$stone_case))
icd9_dates4_long_stone_cases2$date_of_code <- as.Date(icd9_dates4_long_stone_cases2$date_of_code)

icd9_dates4_extra_long_stone_cases2$stone_case <- as.integer(as.factor(icd9_dates4_extra_long_stone_cases2$stone_case))
icd9_dates4_extra_long_stone_cases2$date_of_code <- as.Date(icd9_dates4_extra_long_stone_cases2$date_of_code)

stone_cases_intervention <- stone_cases_intervention %>% rename(
  stone_case = definitive_intervention,
  date_of_code = date_of_operation
) %>% dplyr::select(participant_id,
             stone_case,
             initial_presentation,
             date_of_code)

recurrence_gp_data_1 <- recurrence_gp_data_1 %>% rename(
  date_of_code = date_clinical_code_was_entered
) %>% dplyr::select(participant_id,
             stone_case,
             initial_presentation,
             date_of_code)


overall_data <- rbind(recurrence_gp_data_1,
                      stone_cases_intervention,
                      icd10_dates4_long_stone_cases2,
                      icd10_dates4_extra_long_stone_cases2,
                      icd9_dates4_long_stone_cases2,
                      icd9_dates4_extra_long_stone_cases2
) %>% arrange(date_of_code)

### Episode assignment (clustering) ############################################
# A clinical stone event generates a cluster of codes (admission, imaging, clinic follow-up,
# procedure); each cluster is collapsed to one event before recurrences are counted.
# Episodes are anchored, not single-linkage: each code is compared with the start of the current
# episode, so continuous care with frequent codes cannot chain into one open-ended episode.
# The same algorithm is used for the All of Us cohort.
EPISODE_WINDOW_DAYS <- 182.5

assign_episodes <- function(d, window = EPISODE_WINDOW_DAYS) {
  ep <- integer(length(d))
  if (!length(d)) return(ep)
  anchor <- d[1]
  k <- 1L
  for (i in seq_along(d)) {
    if (as.numeric(difftime(d[i], anchor, units = "days")) > window) {
      k <- k + 1L
      anchor <- d[i]
    }
    ep[i] <- k
  }
  ep
}

# --- presentation within a cluster --------------------------------------------
# Within an episode the most definitive intervention wins; colic-only clusters stay "Colic".
# NA presentations score 0 and fall through to "Colic". Ties take the earliest of the tied codes.
INTERVENTION_PRIORITY <- c("Open surgery" = 5L, "Open" = 4L, "PCNL" = 3L,
                           "URS" = 2L, "ESWL" = 1L, "SWL" = 1L)

episode_presentation <- function(pres) {
  p <- dplyr::coalesce(unname(INTERVENTION_PRIORITY[as.character(pres)]), 0L)
  if (max(p) > 0L) as.character(pres)[which.max(p)] else "Colic"
}

# One row per (participant x episode): the single source of episodes for first_presentation,
# episode_anchors, dates_detailed and event_dates_long. 1 January dates before 2000 are dropped
# (placeholder dates in GP records).
episodes_long <- overall_data %>%
  filter(!(format(date_of_code, "%m-%d") == "01-01" &
             year(date_of_code) < 2000)) %>%
  arrange(participant_id, date_of_code) %>%
  group_by(participant_id) %>%
  mutate(episode_num = assign_episodes(date_of_code)) %>%
  group_by(participant_id, episode_num) %>%
  summarise(
    # episode_start (the cluster anchor) is the event date; anchor-to-anchor gaps exceed
    # 182.5 days by construction (asserted below).
    episode_start     = min(date_of_code),
    episode_last_code = max(date_of_code),   # end of the cluster; reference only
    presentation      = episode_presentation(initial_presentation),
    n_codes           = dplyr::n(),
    # Distinct intervention days, not codes: one operation emits several procedure codes.
    # Multi-session ESWL and re-look URS stay inside one episode (re-treatment of the same stone).
    n_intervention_days = dplyr::n_distinct(
      date_of_code[as.character(initial_presentation) %in% names(INTERVENTION_PRIORITY)]),
    .groups = "drop"
  ) %>%
  arrange(participant_id, episode_num)

# --- Floor assertion: >6 months between consecutive episodes --------------------
# The defining rule of the phenotype, enforced here.
.gaps <- episodes_long %>%
  group_by(participant_id) %>%
  mutate(gap = as.numeric(episode_start - lag(episode_start))) %>%
  filter(!is.na(gap)) %>%
  ungroup()

cat(sprintf("inter-episode gaps: n=%d, min=%.1f days, %d at or below 182.5\n",
            nrow(.gaps), min(.gaps$gap), sum(.gaps$gap <= 182.5)))
stopifnot(nrow(.gaps) == 0 || min(.gaps$gap) > 182.5)
### Get first presentation date ####

# Presentation at the index event = most definitive intervention in episode 1.
# date_of_first_code and index_event_date are both the index episode anchor.
first_presentation <- episodes_long %>%
  dplyr::filter(episode_num == 1L) %>%
  dplyr::transmute(
    participant_id,
    date_of_first_code   = episode_start,
    index_event_date     = episode_start,   # anchor: == date_of_first_code
    initial_presentation = presentation
  )

follow_up <- overall_follow_up %>% filter(participant_id %in% first_presentation$participant_id)

### Get 1st date data ####

# --- first recurrence from anchored episodes -----------------------------------
# Episode 1 is the index event and episode 2 the first recurrence; the survival time is the gap
# between their anchors, the same rule as dates_detailed / event_dates_long.
#
# `first_date` means three different things in this script:
#   overall_follow_up$first_date  = start of follow-up (registration)
#   first_presentation$date_of_first_code = first stone code (the index event)
#   dates_detailed$first_date     = the FIRST RECURRENCE
# so the episode anchors are named explicitly here to keep them apart.
episode_anchors <- episodes_long %>%
  group_by(participant_id) %>%
  summarise(
    episode_index_date     = nth(episode_start, 1),   # index clinical event
    first_recurrence_date  = nth(episode_start, 2),   # 1st recurrence
    second_recurrence_date = nth(episode_start, 3),   # 2nd recurrence
    third_recurrence_date  = nth(episode_start, 4),   # 3rd recurrence
    n_episodes             = max(episode_num),
    .groups = "drop"
  )

time_to_first_recurrence <-
  first_presentation %>%
  left_join(episode_anchors, by = c("participant_id" = "participant_id")) %>%
  left_join(follow_up, by = c("participant_id" = "participant_id")) %>%
  mutate(
    pheno = ifelse(!is.na(first_recurrence_date), 1, 0),
    time_diff = ifelse(
      !is.na(first_recurrence_date),
      as.numeric(difftime(first_recurrence_date, episode_index_date, units = "days")),
      as.numeric(difftime(last_date, episode_index_date, units = "days"))
    )
  )

# sanity: episodes_long and episode_anchors must agree on the index event
cat("index event date agrees for",
    sum(time_to_first_recurrence$episode_index_date ==
        time_to_first_recurrence$index_event_date, na.rm = TRUE),
    "of", sum(!is.na(time_to_first_recurrence$episode_index_date)), "participants\n")
cat("negative or zero follow-up:",
    sum(time_to_first_recurrence$time_diff <= 0, na.rm = TRUE), "\n")


### Get 2nd date data ####

# Time to second recurrence, conditional on a first (gap time: the clock starts at the previous
# recurrence and only participants who reached that state are at risk).
#   episode 1 = index, 2 = 1st recurrence, 3 = 2nd recurrence, 4 = 3rd recurrence
time_to_second_recurrence <-
  first_presentation %>%
  left_join(episode_anchors, by = c("participant_id" = "participant_id")) %>%
  left_join(follow_up, by = c("participant_id" = "participant_id")) %>%
  filter(!is.na(first_recurrence_date)) %>%        # at risk only after recurrence 1
  mutate(
    pheno = ifelse(!is.na(second_recurrence_date), 1, 0),
    time_diff = ifelse(
      !is.na(second_recurrence_date),
      as.numeric(difftime(second_recurrence_date, first_recurrence_date, units = "days")),
      as.numeric(difftime(last_date,              first_recurrence_date, units = "days"))
    )
  )

cat("time_to_second_recurrence: risk set", nrow(time_to_second_recurrence),
    "| events", sum(time_to_second_recurrence$pheno == 1),
    "| non-positive time", sum(time_to_second_recurrence$time_diff <= 0, na.rm = TRUE), "\n")

### Get 3rd date data ####

# Time to third recurrence, conditional on a second (gap time, as above).
#   episode 1 = index, 2 = 1st recurrence, 3 = 2nd recurrence, 4 = 3rd recurrence
time_to_third_recurrence <-
  first_presentation %>%
  left_join(episode_anchors, by = c("participant_id" = "participant_id")) %>%
  left_join(follow_up, by = c("participant_id" = "participant_id")) %>%
  filter(!is.na(second_recurrence_date)) %>%       # at risk only after recurrence 2
  mutate(
    pheno = ifelse(!is.na(third_recurrence_date), 1, 0),
    time_diff = ifelse(
      !is.na(third_recurrence_date),
      as.numeric(difftime(third_recurrence_date,  second_recurrence_date, units = "days")),
      as.numeric(difftime(last_date,              second_recurrence_date, units = "days"))
    )
  )

cat("time_to_third_recurrence: risk set", nrow(time_to_third_recurrence),
    "| events", sum(time_to_third_recurrence$pheno == 1),
    "| non-positive time", sum(time_to_third_recurrence$time_diff <= 0, na.rm = TRUE), "\n")

# time_diff in years
time_to_first_recurrence1 <- time_to_first_recurrence %>%
  mutate(time_diff_years = time_diff / 365)

time_to_first_recurrence <- time_to_first_recurrence %>%
  mutate(time_diff_years = time_diff / 365)

### Last follow-up date ####

last_date <- overall_follow_up %>% subset(select = c(participant_id,
                                                     last_date))

## 2nd Event onwards ####
### Get dates of each event ####

dates_detailed <- episodes_long %>%
  group_by(participant_id) %>%
  mutate(
    recurrence_num = episode_num - 1,
    episode_gap    = as.numeric(episode_start - lag(episode_start))
  ) %>%
  summarise(
    index_date = first(episode_start),
    first_date = nth(episode_start, 2),
    second_date = nth(episode_start, 3),
    third_date = nth(episode_start, 4),
    fourth_date = nth(episode_start, 5),
    fifth_date = nth(episode_start, 6),
    n_recurrences = max(recurrence_num),
    mean_time_between = mean(episode_gap, na.rm = TRUE),
    .groups = "drop"
  )

# ---------------------------------------------------------------------------
# All event dates per participant, one row per (participant x event), not capped at five
# recurrences (dates_detailed keeps only first_date ... fifth_date). Used for the recurrent-event
# (tstart, tstop] intervals.
#
# Schema of `event_dates_long`:
#   participant_id : participant
#   event_num      : 1 = index_date, 2 = 1st recurrence, … (the event ordinal)
#   event_date     : Date
# ---------------------------------------------------------------------------
event_dates_long <- episodes_long %>%
  transmute(
    participant_id,
    event_num  = episode_num,            # 1 = index, 2 = 1st recurrence, ...
    event_date = episode_start           # cluster ANCHOR (canonical)
  )

cat("event_dates_long built: ",
    nrow(event_dates_long), " rows; ",
    dplyr::n_distinct(event_dates_long$participant_id), " participants; ",
    "max events per participant = ",
    max(table(event_dates_long$participant_id)), "\n", sep = "")

# How many participants had a diagnostic code prior to first symptomatic episode? ####

# Participants in first_presentation with a diagnostic stone code recorded more than 6 months
# before their date_of_first_code, by source:
#   GP (read v2/v3) : stone_list_readv2_3_diagnostic  -> recurrence_gp_data_1
#   ICD-9           : icd9_list_diagnostic            -> icd9_dates1 + icd9_data_extra
#   ICD-10          : icd10_list_diagnostic           -> icd10_dates1 + icd10_data_extra1
#
# UKB stores diagnoses and their dates as PARALLEL arrays: the i-th element of the
# `diagnoses_*` field is dated by `..._array_i`, so codes and dates are paired by array position.

.first_pres_dates <- first_presentation %>%
  dplyr::transmute(participant_id, date_of_first_code = as.Date(date_of_first_code))

.SIX_MONTHS_DAYS <- 6 * 30.4375   # "more than 6 months" prior (≈182.6 days)

# Generic: from a wide frame with parallel code/date arrays, return the
# participant_ids (restricted to first_presentation) who have a code from
# `diag_codes` dated > 6 months before their date_of_first_code.
#  - diag_string  : name of a single "|"-separated diagnosis column, OR
#  - diag_prefix  : prefix of pre-split diagnosis columns (e.g. "diagnosis_icd9_")
#  - date_prefix  : prefix of the parallel date-array columns
.diag_prior_arrays <- function(df, diag_codes, date_prefix,
                               diag_string = NULL, diag_prefix = NULL) {
  if (!is.null(diag_string)) {
    codes_long <- df %>%
      dplyr::select(participant_id, dplyr::all_of(diag_string)) %>%
      tidyr::separate_rows(dplyr::all_of(diag_string), sep = "\\|") %>%
      dplyr::rename(code = dplyr::all_of(diag_string)) %>%
      # assign the array index over ALL separated elements FIRST (so interior
      # NA/empty placeholders keep their position), THEN drop the empties — this
      # preserves the code<->date positional alignment.
      dplyr::group_by(participant_id) %>%
      dplyr::mutate(idx = dplyr::row_number() - 1L) %>%      # 0-based -> array index
      dplyr::ungroup() %>%
      dplyr::filter(!is.na(code), code != "", code != "NA")
  } else {
    codes_long <- df %>%
      dplyr::select(participant_id, dplyr::starts_with(diag_prefix)) %>%
      tidyr::pivot_longer(dplyr::starts_with(diag_prefix), names_to = "cn", values_to = "code") %>%
      dplyr::mutate(idx = as.integer(sub(".*_", "", cn)) - 1L) %>%  # diagnosis_*_1 -> array_0
      dplyr::filter(!is.na(code), code != "", code != "NA") %>%
      dplyr::select(participant_id, idx, code)
  }
  dates_long <- df %>%
    dplyr::select(participant_id, dplyr::starts_with(date_prefix)) %>%
    tidyr::pivot_longer(dplyr::starts_with(date_prefix), names_to = "dn", values_to = "date") %>%
    dplyr::mutate(idx = as.integer(sub(".*_array_", "", dn)), date = as.Date(date)) %>%
    dplyr::filter(!is.na(date)) %>%
    dplyr::select(participant_id, idx, date)
  dplyr::inner_join(codes_long, dates_long, by = c("participant_id", "idx")) %>%
    dplyr::filter(code %in% diag_codes) %>%
    dplyr::inner_join(.first_pres_dates, by = "participant_id") %>%
    dplyr::filter(as.numeric(date_of_first_code - date) > .SIX_MONTHS_DAYS) %>%
    dplyr::distinct(participant_id) %>% dplyr::pull(participant_id)
}

# (1) GP read v2/v3, from recurrence_gp_data (recurrence_gp_data_1 does not carry the codes).
gp_prior <- recurrence_gp_data %>%
  dplyr::filter(read_v2_code %in% stone_list_readv2_3_diagnostic |
                ctv3_read_v3_code %in% stone_list_readv2_3_diagnostic) %>%
  dplyr::transmute(participant_id,
                   date_of_code = as.Date(date_clinical_code_was_entered)) %>%
  dplyr::filter(!is.na(date_of_code)) %>%
  dplyr::inner_join(.first_pres_dates, by = "participant_id") %>%
  dplyr::filter(as.numeric(date_of_first_code - date_of_code) > .SIX_MONTHS_DAYS) %>%
  dplyr::distinct(participant_id) %>% dplyr::pull(participant_id)

# (2) ICD-9 — secondary (icd9_dates1: pre-split codes) + main (icd9_data_extra: string)
icd9_dates1_prior <- .diag_prior_arrays(
  icd9_dates1, icd9_list_diagnostic,
  date_prefix = "date_of_first_in_patient_diagnosis_icd9_array_",
  diag_prefix = "diagnosis_icd9_")
icd9_extra_prior <- .diag_prior_arrays(
  icd9_data_extra, icd9_list_diagnostic,
  date_prefix = "date_of_first_in_patient_diagnosis_main_icd9_array_",
  diag_string = "diagnoses_main_icd9")

# (3) ICD-10 — secondary (icd10_dates1) + main (icd10_data_extra1), both "|"-strings
icd10_dates1_prior <- .diag_prior_arrays(
  icd10_dates1, icd10_list_diagnostic,
  date_prefix = "date_of_first_in_patient_diagnosis_icd10_array_",
  diag_string = "diagnoses_icd10")
icd10_extra_prior <- .diag_prior_arrays(
  icd10_data_extra1, icd10_list_diagnostic,
  date_prefix = "date_of_first_in_patient_diagnosis_main_icd10_array_",
  diag_string = "diagnoses_main_icd10")

# Per-source and overall (unique participants across all sources) counts.
.prior_by_source <- list(
  `GP read v2/v3`   = gp_prior,
  `ICD-9 secondary` = icd9_dates1_prior,
  `ICD-9 main`      = icd9_extra_prior,
  `ICD-10 secondary`= icd10_dates1_prior,
  `ICD-10 main`     = icd10_extra_prior)
diagnostic_prior_any <- Reduce(union, .prior_by_source)

diagnostic_prior_summary <- tibble::tibble(
  source = c(names(.prior_by_source), "ANY source (unique)"),
  n_participants = c(vapply(.prior_by_source, length, integer(1)), length(diagnostic_prior_any)))
diagnostic_prior_summary$pct_of_first_presentation <-
  round(100 * diagnostic_prior_summary$n_participants / dplyr::n_distinct(first_presentation$participant_id), 1)

cat("\nParticipants with a DIAGNOSTIC stone code > 6 months before date_of_first_code\n",
    "(denominator = ", dplyr::n_distinct(first_presentation$participant_id),
    " participants in first_presentation):\n", sep = "")
print(diagnostic_prior_summary)


# transitions_long_by_intervention: presentation/intervention at each event ####

# Same columns as transitions_long plus the presentation at each stone event. Events are the
# episodes used by dates_detailed / event_dates_long, dated at the episode anchor. Within an
# episode the most definitive intervention (Open, PCNL, URS, ESWL/SWL) is the presentation;
# episodes with no intervention are "Colic".

# definitiveness ranking for choosing the representative intervention in an episode
.intervention_priority <- c("Open surgery" = 5L, "Open" = 4L, "PCNL" = 3L,
                            "URS" = 2L, "ESWL" = 1L, "SWL" = 1L)

# (1) presentation ascertained at each event (intervention-within-episode wins)
event_presentation_long <- overall_data %>%
  filter(!(format(date_of_code, "%m-%d") == "01-01" & year(date_of_code) < 2000)) %>%
  arrange(participant_id, date_of_code) %>%
  group_by(participant_id) %>%
  mutate(
    episode_num = assign_episodes(date_of_code)
  ) %>%
  ungroup() %>%
  mutate(.prio = dplyr::coalesce(
    unname(.intervention_priority[as.character(initial_presentation)]), 0L)) %>%
  group_by(participant_id, episode_num) %>%
  mutate(episode_anchor_date = min(date_of_code)) %>%   # cluster anchor (canonical)
  # pick the most definitive intervention in the episode (highest priority);
  # ties / colic-only episodes fall back to the earliest (episode-start) code.
  arrange(dplyr::desc(.prio), date_of_code, .by_group = TRUE) %>%
  dplyr::slice_head(n = 1) %>%
  ungroup() %>%
  arrange(participant_id, episode_num) %>%
  transmute(participant_id,
            event_num    = episode_num,           # 1 = index, 2 = 1st recurrence, ...
            event_date   = episode_anchor_date,   # cluster ANCHOR, matches dates_detailed
            presentation = initial_presentation)  # intervention if present, else Colic

# (2) assemble the transition rows (event N -> N+1, N = 1..4), carrying the
#     presentation at the from-event (`presentation`) and the to-event
#     (`next_presentation`). Time/censoring mirror transitions_long (5-yr horizon).
follow_up_years <- 5

.tbi_from <- event_presentation_long %>%
  dplyr::filter(event_num <= 4L) %>%
  dplyr::transmute(participant_id, from_event_num = event_num,
                   from_date = event_date, presentation = presentation)
.tbi_to <- event_presentation_long %>%            # the NEXT event (recurrence)
  dplyr::transmute(participant_id, from_event_num = event_num - 1L,
                   to_date = event_date, next_presentation = presentation)
.tbi_prev <- event_presentation_long %>%          # the PRECEDING event (for the prior gap)
  dplyr::transmute(participant_id, from_event_num = event_num + 1L,
                   prev_date = event_date)
.tbi_meta <- dates_detailed %>%
  dplyr::transmute(participant_id, n_recurrences, total_events = n_recurrences + 1L)
.tbi_last <- last_date %>% dplyr::select(participant_id, last_date)

transitions_long_by_intervention <- .tbi_from %>%
  dplyr::left_join(.tbi_to,   by = c("participant_id", "from_event_num")) %>%
  dplyr::left_join(.tbi_prev, by = c("participant_id", "from_event_num")) %>%
  dplyr::left_join(.tbi_last, by = "participant_id") %>%
  dplyr::left_join(.tbi_meta, by = "participant_id") %>%
  dplyr::mutate(
    transition         = factor(paste0(from_event_num, "→", from_event_num + 1L),
                                levels = c("1→2", "2→3", "3→4", "4→5")),
    n_previous_events  = from_event_num,
    prior_gap_months   = as.numeric(from_date - prev_date) / 30.44,           # NA at event 1
    event_or_censor    = dplyr::if_else(!is.na(to_date), to_date, as.Date(last_date)),
    raw_time_years     = as.numeric(event_or_censor - from_date) / 365.25,
    had_next_event     = dplyr::if_else(!is.na(to_date) & raw_time_years <= follow_up_years, 1L, 0L),
    time_to_next_years = pmin(raw_time_years, follow_up_years)
  ) %>%
  dplyr::filter(raw_time_years > 0) %>%            # positive follow-up only (as transitions_long)
  dplyr::select(participant_id, transition, from_event_num, from_date, to_date,
                last_date, time_to_next_years, had_next_event, n_previous_events,
                prior_gap_months, n_recurrences, total_events,
                presentation, next_presentation)

cat("transitions_long_by_intervention: ", nrow(transitions_long_by_intervention),
    " rows; ", dplyr::n_distinct(transitions_long_by_intervention$participant_id),
    " participants\n", sep = "")
cat("presentation at event x transition (counts):\n")
print(table(transitions_long_by_intervention$transition,
            transitions_long_by_intervention$presentation, useNA = "ifany"))


# KM: time to next stone event stratified by presentation/intervention ####

# Pooled across all transitions, stratified by the presentation at the FROM event
# (how the current event presented).
suppressMessages({ library(survival); library(survminer) })

km_presentation_data <- transitions_long_by_intervention %>%
  dplyr::filter(!is.na(presentation), presentation != "")

.pres_levels <- sort(unique(km_presentation_data$presentation))   # strata order

fit_presentation <- surv_fit(Surv(time_to_next_years, had_next_event) ~ presentation,
                             data = km_presentation_data)

km_by_presentation <- ggsurvplot(
  fit_presentation, data = km_presentation_data,
  pval = TRUE, pval.method = TRUE,
  conf.int = TRUE, censor = FALSE,
  risk.table = TRUE, risk.table.height = 0.30,
  surv.median.line = "hv", break.time.by = 1,
  xlim = c(0, follow_up_years),
  xlab = "Time (years)", ylab = "Event-free probability",
  title = "Time to Next Stone Event by Presentation / Intervention at Event (UK Biobank)",
  legend.title = "Presentation at event",
  legend.labs = .pres_levels,
  palette = "Dark2"
)
print(km_by_presentation)
ggsave("recurrent_disease_km_by_presentation.pdf",
       plot = km_by_presentation$plot, width = 10, height = 7)

# 5-year event-free survival / cumulative recurrence by presentation
km_pres_5y <- summary(fit_presentation, times = follow_up_years, extend = TRUE)
km_pres_5y_df <- data.frame(
  presentation = sub("presentation=", "", as.character(km_pres_5y$strata)),
  n_at_risk    = km_pres_5y$n.risk,
  surv_5y      = km_pres_5y$surv,
  rec_5y_pct   = (1 - km_pres_5y$surv)  * 100,
  rec_5y_lo    = (1 - km_pres_5y$upper) * 100,
  rec_5y_hi    = (1 - km_pres_5y$lower) * 100)
write.csv(km_pres_5y_df, "km_5y_recurrence_by_presentation.csv", row.names = FALSE)
cat("\n5-year recurrence by presentation/intervention (UK Biobank):\n")
print(km_pres_5y_df)
