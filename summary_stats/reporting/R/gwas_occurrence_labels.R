# Labels of the occurrence Manhattan (figure 1) by FUMA genomic risk locus, and the known / novel lists used for its
# colours; the locus Miami (figure 3) takes its names from that Manhattan. Needs MHC38 (R/gwas_lookup.R).
# NM_RELABEL: label per FUMA locus number (NA = unlabelled); † = no gene within 250 kb (labelled by position);
# * = lead SNP not near a protein-coding gene (FUMA's nearest gene kept).
NM_RELABEL <- c(`4` = "chr1:88.2M†", `58` = "chr10:9.2M†",   # novel, no gene within 250 kb: position, marked †
                `20` = NA,   # PBRM1, drawn at its top peak (NM_EXTRA)
                `12` = "SLC5A6/SLC30A3/GCKR/RBKS", `43` = "AC006458.3*", `46` = "AQP1", `70` = "SETD8 (KMT5A)",
                `82` = "UMOD", `91` = "PLEKHM1/CRHR1/MAPT", `99` = "PTGER1",
                `101` = "C19orf48", `106` = "GNAZ", `107` = "H1-0", `108` = "CHADL")
# Labels not at a mapped FUMA lead: the MHC (FUMA excludes it), labelled HLA-DQA1 at its top peak; peaks whose lead
# has no rsID in the meta (NA = covered but not drawn); secondary peaks inside FUMA loci.
NM_EXTRA <- rbind(
  data.table(CHR = 6L, BP = 32619290L, label = "HLA-DQA1", lo = MHC38[1], hi = MHC38[2]),
  data.table(CHR   = c(7L, 10L, 3L, 1L, 15L, 4L),
             BP    = c(142925031L, 133756013L, 14602311L, 246448704L, 32804465L, 99318162L),
             label = c("TRPV5", NA, "RHBDF1P1*", NA, NA, "ADH1B"))[, `:=`(lo = BP, hi = BP)],   # FRG2B, SMYD3, FMN1: unlabelled
  data.table(CHR   = c(2L, 2L, 3L, 3L, 6L, 17L),
             BP    = c(27164561L, 27795426L, 52588070L, 121919119L, 51616055L, 46748690L),
             label = c(NA, NA, "PBRM1", NA, "PKHD1", "NSF"))[, `:=`(lo = BP, hi = BP)])
# Known (black) and novel (green) labels. A label in neither list falls back to the published-locus rule.
NM_KNOWN <- c("ALPL", "CLDN19", "FAM46C", "PTGS2", "SLC30A10", "FAM49A", "SLC5A6/SLC30A3/GCKR/RBKS", "THADA",
              "AP1S3", "DGKD", "PBRM1", "WNT5A", "CASR", "HEG1", "ADRA2C", "SHROOM3", "ABCG2", "UGT8", "PDE4D",
              "TMEM171", "SLC34A1", "HLA-DQA1", "KCNK5", "VEGFA", "TFAP2B", "PKHD1", "ASCC3", "L3MBTL3", "SLC22A2",
              "HIBADH", "AQP1", "TRPV5", "PRKAG2", "STC1", "TMEM252", "TRPM6", "C9orf3", "PARD3", "FAM35A", "AMPD3",
              "KCNJ1", "CPNE8", "PPHLN1", "DGKH", "CLDN10", "PRKD1", "MIPOL1", "AP4E1", "WDR72", "UMOD", "SCNN1B",
              "FTO", "SLC12A3", "ZFPM1", "MAP2K4", "FBXL20", "PLEKHM1/CRHR1/MAPT", "BCAS3", "SOX9", "STAP2",
              "PTGER1", "GIPR", "C19orf48", "CYP24A1", "CLDN14", "GNAZ", "H1-0", "CHADL")
NM_NOVEL <- c("RSG1", "KYAT3", "ANXA9", "SDC1", "PLCL1", "ALPI", "RHBDF1P1*", "IP6K1", "ADAMTS9", "ST3GAL6",
              "SLC2A9", "ADH1B", "BANK1", "RREB1", "AC006458.3*", "HDAC9", "CPNE3", "VPS13B", "GLIS3", "FAM120A", "RGS3",
              "ITGA8", "CUBN", "CNNM2/NT5C2", "RNASEH2C", "PDE3A", "SETD8 (KMT5A)", "KLF12", "FUT8", "CHAC1", "TLN2",
              "ABCC6", "ZFHX3", "DYNLRB2", "NSF", "HLF", "INTS2", "ACE", "SLC14A2", "USP25", "RCAN1",
              "chr1:88.2M†", "chr10:9.2M†")
