# Packages ----
library(httr)
library(jsonlite)
library(cbioportalR)

# Mutational Data ---------------------
# Records, denominators and functions from the mutational analysis
if (!exists("comb_records")) source("01_mutational_analysis.R")
set_cbioportal_db("public")

# Hypermutation thresholds
mb_exome    <- 38    # Exome (Mb)
tmb_hyper   <- 10    # Mutations per Mb
mantis_cut  <- 0.4   # MSI-H: MANTIS score
msisens_cut <- 10    # MSI-H: MSIsensor score

# Pathogenic POLE exonuclease domain mutations (León-Castillo et al. 2020)
pole_edm <- c("P286R", "S297F", "S459F", "V411L", "A456P", "F367S", "L424I", "M295R", "P436R", "M444K", "D368Y")

# Study and project information
all_studies   <- cbp_get("/studies", list(projection = "SUMMARY"))
gdc_projects  <- as.data.frame(TCGAbiolinks::getGDCprojects())
project_names <- setNames(gdc_projects$name, gdc_projects$project_id)

# Shared Functions ---------------------
count_unique <- function(x) length(unique(x[!is.na(x) & x != ""]))
collapse     <- function(x) paste(sort(unique(x)), collapse = "; ")
residue_of   <- function(aa) sub("^([A-Za-z*]+[0-9]+).*$", "\\1", aa)
fill_na      <- function(x) { x[is.na(x) | x == ""] <- "Not reported"; x }
lookup       <- function(tab, keys, default = 0) { v <- tab[keys]; v[is.na(v)] <- default; unname(v) }

# Patient IDs unique across studies
pooled_key <- function(patient, study) {
  ifelse(grepl("^TCGA-", patient) | grepl("^P-[0-9]{7}$", patient), patient, paste(study, patient, sep = ":"))
}

# Interaction sets containing a residue
interface_label <- function(gene, pos) {
  mapply(function(g, p) {
    sets <- interface_sets[[g]]
    paste(names(sets)[vapply(sets, function(v) p %in% v, logical(1))], collapse = "; ")
  }, gene, pos, USE.NAMES = FALSE)
}

# 95% Wilson confidence interval
wilson <- function(x, n, z = 1.96) {
  p  <- x / n
  d  <- 1 + z^2 / n
  ctr <- (p + z^2 / (2 * n)) / d
  hw  <- z * sqrt(p * (1 - p) / n + z^2 / (4 * n^2)) / d
  cbind(lo = pmax(0, ctr - hw), hi = pmin(1, ctr + hw))
}

# Mutation frequency of each gene, overall or by group
freq_table <- function(den, num, group_col = NULL) {
  out <- do.call(rbind, lapply(c(genes_of_interest, "ANY"), function(g) {
    d <- den[den$gene == g, ]
    n <- num[num$gene == g, ]
    group_d <- if (is.null(group_col)) rep("ALL", nrow(d)) else d[[group_col]]
    group_n <- if (is.null(group_col)) rep("ALL", nrow(n)) else n[[group_col]]
    
    # Patients per group
    profiled  <- tapply(d$pkey, group_d, count_unique)
    mutated   <- tapply(n$pkey, group_n, count_unique)
    propeller <- tapply(n$pkey[n$in_propeller], group_n[n$in_propeller], count_unique)
    
    data.frame(gene = g, group = names(profiled),
               n_patients_profiled          = as.integer(profiled),
               n_patients_mutated           = as.integer(lookup(mutated, names(profiled))),
               n_patients_mutated_propeller = as.integer(lookup(propeller, names(profiled))),
               stringsAsFactors = FALSE)
  }))
  
  # Percentages and confidence intervals
  for (s in c("mutated", "mutated_propeller")) {
    n  <- out[[paste0("n_patients_", s)]]
    ci <- wilson(n, out$n_patients_profiled)
    out[[paste0("pct_", s)]]           <- round(100 * n / out$n_patients_profiled, 2)
    out[[paste0("pct_", s, "_lo95")]]  <- round(100 * ci[, "lo"], 2)
    out[[paste0("pct_", s, "_hi95")]]  <- round(100 * ci[, "hi"], 2)
  }
  out
}

# Cohorts (Tables S1 - S2) ---------------------
{#### S1: TCGA Cohorts ####
  summarise_tcga <- function(d, project) {
    samples_per_patient <- tapply(d$sample_id, d$patient_id, function(s) length(unique(s)))
    data.frame(GDC_project                 = project,
               cancer_type                 = unname(project_names[project]),
               n_samples                   = count_unique(d$sample_id),
               n_patients                  = count_unique(d$patient_id),
               n_patients_multiple_samples = sum(samples_per_patient > 1),
               stringsAsFactors            = FALSE)
  }
  
  S1 <- do.call(rbind, lapply(split(tcga_long, tcga_long$study), function(d) summarise_tcga(d, d$study[1])))
  S1 <- rbind(S1, summarise_tcga(tcga_long, "TOTAL"))
  S1$data_source <- paste("GDC open-access Masked Somatic Mutation MAF",
                          "(Aliquot Ensemble Somatic Variant Merging and Masking)")
}

{#### S2: cBioPortal Studies ####
  # Cohorts shown in a figure
  in_figure <- function(freq, set) tapply(freq[[paste0("in_figure_", set)]], freq$cohort, any)
  
  cbp_studies   <- sort(unique(cbp_profiled$study))
  meta          <- all_studies[match(cbp_studies, all_studies$studyId), ]
  has_propeller <- tapply(cbp_records$in_propeller, cbp_records$study, any)
  
  S2 <- data.frame(
    studyId                     = cbp_studies,
    study_name                  = meta$name,
    cancerTypeId                = meta$cancerTypeId,
    pmid                        = meta$pmid,
    citation                    = meta$citation,
    study_group                 = ifelse(grepl("msk|memorial", cbp_studies, ignore.case = TRUE), "MSK", "Other"),
    figure_label_cbp_only       = toupper(cbp_studies),
    figure_label_combined       = cbp_cohort_label(cbp_studies),
    n_samples_profiled          = lookup(tapply(cbp_profiled$sampleId, cbp_profiled$study, count_unique), cbp_studies),
    n_patients_profiled         = lookup(tapply(cbp_profiled$patientId, cbp_profiled$study, count_unique), cbp_studies),
    n_patients_TCGA_barcode     = lookup(tapply(cbp_profiled$patientId, cbp_profiled$study,
                                                function(p) count_unique(p[grepl("^TCGA-", p)])), cbp_studies),
    denominator_source          = vapply(cbp_studies, function(s) paste("sample list", screen[[s]]$list_used), ""),
    has_propeller_mutation      = lookup(has_propeller, cbp_studies, FALSE),
    in_cbp_figure_all_mutations = lookup(in_figure(cbp_freq, "all_mutations"), cbp_studies, FALSE),
    in_cbp_figure_missense_only = lookup(in_figure(cbp_freq, "missense_only"), cbp_studies, FALSE),
    stringsAsFactors            = FALSE)
  S2 <- S2[order(!S2$in_cbp_figure_all_mutations, S2$figure_label_cbp_only), ]
  
  # S2b: figure label of each study
  S2b <- data.frame(figure_label = S2$figure_label_cbp_only,
                    S2[, c("studyId", "study_name", "in_cbp_figure_all_mutations", "in_cbp_figure_missense_only")])
  
  # S2c: cohorts of the combined TCGA + cBioPortal figure
  labels <- sort(unique(comb_freq$cohort))
  S2c <- data.frame(
    figure_label                     = labels,
    contributing_studies             = as.character(tapply(comb_den$study, comb_den$cohort, collapse)[labels]),
    in_combined_figure_all_mutations = lookup(in_figure(comb_freq, "all_mutations"), labels, FALSE),
    in_combined_figure_missense_only = lookup(in_figure(comb_freq, "missense_only"), labels, FALSE),
    stringsAsFactors                 = FALSE)
  S2c <- S2c[order(!S2c$in_combined_figure_all_mutations, S2c$figure_label), ]
  
  # S2d: studies screened, with the reason for exclusion
  S2d <- selection[order(!selection$included, selection$reason, -selection$n_patients),
                   c("studyId", "name", "cancerTypeId", "pmid", "included", "reason", "n_patients",
                     "n_patients_included", "pct_patients_with_large_gene_mutation")]
}

# Patient Overlap (Table S3) ---------------------
{#### S3a - S3b: Patients Shared Between Cohorts ####
  membership <- unique(rbind(
    data.frame(studyId = paste0("GDC:", tcga_patients$study), patientId = tcga_patients$patient_id, stringsAsFactors = FALSE),
    data.frame(studyId = cbp_profiled$study, patientId = cbp_profiled$patientId, stringsAsFactors = FALSE)))
  membership <- membership[!is.na(membership$patientId) & membership$patientId != "", ]
  n_cbp_studies <- table(membership$patientId[!grepl("^GDC:", membership$studyId)])
  
  # S3a: overlap of each cBioPortal study
  S3a <- do.call(rbind, lapply(split(cbp_profiled, cbp_profiled$study), function(x) {
    p         <- unique(x$patientId)
    in_gdc    <- p %in% tcga_patients$patient_id
    other_cbp <- n_cbp_studies[p] > 1
    data.frame(studyId                        = x$study[1],
               n_patients_profiled            = length(p),
               n_TCGA_barcode                 = sum(grepl("^TCGA-", p)),
               n_shared_with_GDC_TCGA         = sum(in_gdc),
               n_shared_with_other_cBioPortal = sum(other_cbp, na.rm = TRUE),
               n_unique_to_study              = sum(!in_gdc & !other_cbp, na.rm = TRUE),
               stringsAsFactors               = FALSE)
  }))
  S3a$pct_shared_with_GDC_TCGA <- round(100 * S3a$n_shared_with_GDC_TCGA / S3a$n_patients_profiled, 1)
  S3a <- merge(S3a, S2[, c("studyId", "study_name", "figure_label_cbp_only", "in_cbp_figure_all_mutations")], by = "studyId")
  S3a <- S3a[order(-S3a$n_shared_with_GDC_TCGA, S3a$studyId), ]
  
  # S3b: pairs of cohorts sharing patients
  by_patient <- split(membership$studyId, membership$patientId)
  by_patient <- by_patient[lengths(by_patient) > 1]
  S3b <- NULL
  if (length(by_patient)) {
    pairs    <- do.call(rbind, lapply(by_patient, function(s) t(combn(sort(unique(s)), 2))))
    n_shared <- table(paste(pairs[, 1], pairs[, 2], sep = "||"))
    n_cohort <- table(membership$studyId)
    S3b <- data.frame(study_A = sub("\\|\\|.*", "", names(n_shared)), study_B = sub(".*\\|\\|", "", names(n_shared)),
                      n_shared_patients = as.integer(n_shared), stringsAsFactors = FALSE)
    S3b$n_patients_A <- as.integer(n_cohort[S3b$study_A])
    S3b$n_patients_B <- as.integer(n_cohort[S3b$study_B])
    S3b <- S3b[order(-S3b$n_shared_patients), ]
  }
}

{#### S3f - S3g: Patients Removed From cBioPortal Studies ####
  # Patients of included studies, and studies excluded after meeting the sequencing rule
  screened <- unique(cbp_screened[, c("study", "patientId", "reason")])
  excluded <- selection[selection$meets_rule & !selection$included, ]
  
  # S3f: patients removed per study
  S3f <- do.call(rbind, lapply(split(screened, screened$study), function(x) data.frame(
    studyId                              = x$study[1],
    status                               = "retained",
    n_patients_listed                    = count_unique(x$patientId),
    n_removed_TCGA_patient               = sum(x$reason == "TCGA patient"),
    n_removed_in_larger_cBioPortal_study = sum(x$reason == "patient already in a larger study"),
    n_removed_added_after_cutoff         = sum(x$reason == "added after the cutoff date"),
    n_patients_in_analysis               = count_unique(x$patientId[x$reason == "kept"]),
    stringsAsFactors                     = FALSE)))
  if (nrow(excluded)) {
    S3f <- rbind(S3f, data.frame(studyId = excluded$studyId, status = excluded$reason, n_patients_listed = 0,
                                 n_removed_TCGA_patient = 0, n_removed_in_larger_cBioPortal_study = 0,
                                 n_removed_added_after_cutoff = 0, n_patients_in_analysis = 0))
  }
  S3f <- S3f[order(-S3f$n_patients_in_analysis, S3f$studyId), ]
  
  # S3g: TCGA patients removed
  S3g <- screened[screened$reason == "TCGA patient", ]
  S3g$GDC_project <- tcga_patients$study[match(substr(S3g$patientId, 1, 12), tcga_patients$patient_id)]
  S3g <- S3g[order(S3g$study, S3g$patientId), ]
}

{#### S3e: Studies Without Shared Patients ####
  comb_den$pkey     <- pooled_key(comb_den$patient_id, comb_den$study)
  comb_records$pkey <- pooled_key(comb_records$patient_id, comb_records$study)
  
  gdc_cohorts  <- unique(comb_den$study[comb_den$source == "TCGA"])
  cbp_cohorts  <- unique(comb_den$study[comb_den$source == "CBIO"])
  tcga_derived <- S3a$studyId[S3a$n_shared_with_GDC_TCGA > 0 | S3a$n_TCGA_barcode > 0]
  
  # Keeping studies from largest to smallest when no patient is already included
  candidates  <- comb_den[comb_den$study %in% setdiff(cbp_cohorts, tcga_derived), ]
  nonoverlap  <- character(0)
  seen        <- character(0)
  for (s in names(sort(tapply(candidates$pkey, candidates$study, count_unique), decreasing = TRUE))) {
    p <- unique(candidates$pkey[candidates$study == s])
    if (any(p %in% seen)) next
    nonoverlap <- c(nonoverlap, s)
    seen       <- c(seen, p)
  }
  
  S3e <- data.frame(studyId                    = cbp_cohorts,
                    retained_in_nonoverlap_set = cbp_cohorts %in% nonoverlap,
                    reason = ifelse(cbp_cohorts %in% tcga_derived, "TCGA-derived (shares patients with GDC TCGA)",
                                    ifelse(cbp_cohorts %in% nonoverlap, "",
                                           "shares patients with a larger retained cBioPortal study")),
                    stringsAsFactors = FALSE)
  S3e <- S3e[order(S3e$retained_in_nonoverlap_set, S3e$studyId), ]
}

# Mutational Frequency (Table S8) ---------------------
{#### S8a - S8c: Frequency by Cohort, by Study and Pooled ####
  overlap_sets <- list(
    "All TCGA (GDC) + cBioPortal, patient-deduplicated" = c(gdc_cohorts, cbp_cohorts),
    "TCGA (GDC) only"                                   = gdc_cohorts,
    "cBioPortal only, patient-deduplicated"             = cbp_cohorts,
    "TCGA (GDC) + non-overlapping cBioPortal studies"   = c(gdc_cohorts, nonoverlap))
  
  # Adding "ANY": a mutation in any gene, among patients profiled for all three
  add_any <- function(d, full) {
    any_gene <- d[paste(d$study, d$pkey) %in% full, ]
    any_gene$gene <- rep("ANY", nrow(any_gene))
    rbind(d, unique(any_gene))
  }
  n_genes <- tapply(comb_den$gene, paste(comb_den$study, comb_den$pkey), count_unique)
  full    <- names(n_genes)[n_genes == length(genes_of_interest)]
  
  freq_den <- add_any(comb_den, full)
  freq_num <- lapply(variant_sets, function(classes) {
    add_any(comb_records[comb_records$Variant_Classification %in% classes, ], full)
  })
  
  # S8a: frequency by cohort
  S8a <- do.call(rbind, lapply(names(variant_sets), function(vs) {
    data.frame(variant_set = vs, freq_table(freq_den, freq_num[[vs]], "cohort"), stringsAsFactors = FALSE)
  }))
  names(S8a)[names(S8a) == "group"] <- "figure_label"
  contributing <- tapply(freq_den$study, paste(freq_den$gene, freq_den$cohort), collapse)
  S8a$contributing_studies <- as.character(contributing[paste(S8a$gene, S8a$figure_label)])
  S8a$meets_min_profiled   <- S8a$n_patients_profiled >= min_cohort_patients
  S8a <- S8a[order(S8a$variant_set, S8a$gene, -S8a$n_patients_profiled), ]
  
  # S8b: frequency by study
  S8b <- do.call(rbind, lapply(names(variant_sets), function(vs) {
    data.frame(variant_set = vs, freq_table(freq_den, freq_num[[vs]], "study"), stringsAsFactors = FALSE)
  }))
  names(S8b)[names(S8b) == "group"] <- "study"
  S8b$source <- ifelse(S8b$study %in% gdc_cohorts, "TCGA (GDC)", "cBioPortal")
  S8b$in_nonoverlap_set <- S8b$study %in% c(gdc_cohorts, nonoverlap)
  S8b <- S8b[order(S8b$variant_set, S8b$gene, S8b$source, S8b$study), ]
  
  # S8c: pooled frequency
  pooled_freq <- function(vs, set) {
    d <- freq_den[freq_den$study %in% overlap_sets[[set]], ]
    n <- freq_num[[vs]][freq_num[[vs]]$study %in% overlap_sets[[set]], ]
    f <- freq_table(d, n)
    f$group <- NULL
    f$n_patient_study_records     <- as.integer(tapply(paste(d$study, d$pkey), d$gene, count_unique)[f$gene])
    f$n_duplicate_records_removed <- f$n_patient_study_records - f$n_patients_profiled
    f$n_studies                   <- as.integer(tapply(d$study, d$gene, count_unique)[f$gene])
    data.frame(variant_set = vs, set = set, f, stringsAsFactors = FALSE)
  }
  S8c <- do.call(rbind, lapply(names(variant_sets), function(vs) {
    do.call(rbind, lapply(names(overlap_sets), function(set) pooled_freq(vs, set)))
  }))
}

{#### S8e: Cohort Exclusion Summary ####
  range_of <- function(v) if (length(v)) paste0(min(v), " - ", max(v)) else NA_character_
  
  S8e <- do.call(rbind, lapply(split(S8a, paste(S8a$variant_set, S8a$gene)), function(x) {
    inc <- x[x$meets_min_profiled, ]
    data.frame(variant_set                   = x$variant_set[1],
               gene                          = x$gene[1],
               n_cohorts_total               = nrow(x),
               n_excluded_below_min_profiled = sum(!x$meets_min_profiled),
               n_cohorts_analysed            = nrow(inc),
               n_zero_mutated                = sum(inc$n_patients_mutated == 0),
               n_zero_mutated_propeller      = sum(inc$n_patients_mutated_propeller == 0),
               pct_range_incl_zero           = range_of(inc$pct_mutated),
               pct_range_excl_zero           = range_of(inc$pct_mutated[inc$n_patients_mutated > 0]),
               pct_propeller_range_incl_zero = range_of(inc$pct_mutated_propeller),
               pct_propeller_range_excl_zero = range_of(inc$pct_mutated_propeller[inc$n_patients_mutated_propeller > 0]),
               median_pct_incl_zero          = median(inc$pct_mutated),
               zero_mutated_cohorts          = paste(inc$figure_label[inc$n_patients_mutated == 0], collapse = "; "),
               stringsAsFactors              = FALSE)
  }))
}

{#### Adding Gene Frequencies to Tables S1 - S2 ####
  # Looking up a column of S8 by mutation set, gene and cohort
  s8_value <- function(tab, id_col, column, vs, g, ids) {
    lookup(setNames(tab[[column]], paste(tab$variant_set, tab$gene, tab[[id_col]])), paste(vs, g, ids))
  }
  pct <- function(n, total) round(100 * n / total, 2)
  
  tcga_total <- S8c[S8c$set == "TCGA (GDC) only", ]
  suffix     <- c(all_mutations = "all", missense_only = "missense")
  
  for (vs in names(variant_sets)) for (g in genes_of_interest) {
    profiled  <- paste0(g, "_n_patients_profiled")
    patients  <- paste0(g, "_", suffix[[vs]], "_patients")
    propeller <- paste0(patients, "_propeller")
    percent   <- paste0(g, "_", suffix[[vs]], "_pct_propeller")
    
    # TCGA cohorts
    total <- tcga_total[tcga_total$variant_set == vs & tcga_total$gene == g, ]
    S1[[patients]]  <- s8_value(S8b, "study", "n_patients_mutated", vs, g, S1$GDC_project)
    S1[[propeller]] <- s8_value(S8b, "study", "n_patients_mutated_propeller", vs, g, S1$GDC_project)
    S1[S1$GDC_project == "TOTAL", c(patients, propeller)] <- total[, c("n_patients_mutated", "n_patients_mutated_propeller")]
    S1[[percent]]   <- pct(S1[[propeller]], S1$n_patients)
    
    # cBioPortal studies
    S2[[profiled]]  <- s8_value(S8b, "study", "n_patients_profiled", vs, g, S2$studyId)
    S2[[patients]]  <- s8_value(S8b, "study", "n_patients_mutated", vs, g, S2$studyId)
    S2[[propeller]] <- s8_value(S8b, "study", "n_patients_mutated_propeller", vs, g, S2$studyId)
    S2[[percent]]   <- pct(S2[[propeller]], S2[[profiled]])
    
    # Combined cohorts
    S2c[[profiled]]  <- s8_value(S8a, "figure_label", "n_patients_profiled", vs, g, S2c$figure_label)
    S2c[[propeller]] <- s8_value(S8a, "figure_label", "n_patients_mutated_propeller", vs, g, S2c$figure_label)
    S2c[[percent]]   <- pct(S2c[[propeller]], S2c[[profiled]])
  }
}

# Hypermutation (Table S9) ---------------------
{#### S9a: TCGA Hypermutation Status ####
  # Tumour mutational burden (highest sample per patient)
  patients   <- unique(tcga_patients$patient_id)
  n_sample   <- table(tcga_long$sample_id[tcga_long$Variant_Classification %in% nonsyn])
  n_patient  <- tapply(as.integer(n_sample), substr(names(n_sample), 1, 12), max)
  n_nonsilent <- as.numeric(lookup(n_patient, patients))
  
  # Patients with a pathogenic POLE mutation
  pole_patients <- tcga_long$patient_id[tcga_long$gene == "POLE" & tcga_long$protein_change %in% pole_edm]
  
  # MSI scores and subtypes from the PanCancer Atlas
  pancan_studies <- grep("_tcga_pan_can_atlas_2018$", all_studies$studyId, value = TRUE)
  pancan_clin <- do.call(rbind, lapply(pancan_studies, function(s) {
    do.call(rbind, lapply(c("SAMPLE", "PATIENT"), function(type) {
      d <- cbp_get(paste0("/studies/", s, "/clinical-data"), list(clinicalDataType = type, projection = "SUMMARY"))
      if (!is.data.frame(d)) return(NULL)
      d[d$clinicalAttributeId %in% c("MSI_SCORE_MANTIS", "MSI_SENSOR_SCORE", "TMB_NONSYNONYMOUS", "SUBTYPE"),
        c("patientId", "clinicalAttributeId", "value")]
    }))
  }))
  
  # Highest score per patient
  pancan_score <- function(attribute) {
    x <- pancan_clin[pancan_clin$clinicalAttributeId == attribute, ]
    x$value <- suppressWarnings(as.numeric(x$value))
    x <- x[!is.na(x$value), ]
    as.numeric(tapply(x$value, x$patientId, max)[patients])
  }
  mantis    <- pancan_score("MSI_SCORE_MANTIS")
  msisensor <- pancan_score("MSI_SENSOR_SCORE")
  subtypes  <- pancan_clin[pancan_clin$clinicalAttributeId == "SUBTYPE", ]
  
  S9a <- data.frame(patientId        = patients,
                    project          = tcga_patients$study[match(patients, tcga_patients$patient_id)],
                    n_nonsilent      = n_nonsilent,
                    TMB_per_Mb_MAF   = round(n_nonsilent / mb_exome, 2),
                    TMB_cBioPortal   = pancan_score("TMB_NONSYNONYMOUS"),
                    MSI_SCORE_MANTIS = mantis,
                    MSI_SENSOR_SCORE = msisensor,
                    MSI_H            = ifelse(is.na(mantis) & is.na(msisensor), NA,
                                              (mantis >= mantis_cut) %in% TRUE | (msisensor >= msisens_cut) %in% TRUE),
                    POLE_EDM         = patients %in% pole_patients,
                    pancan_subtype   = subtypes$value[match(patients, subtypes$patientId)],
                    stringsAsFactors = FALSE)
  S9a$stratum <- ifelse(S9a$POLE_EDM, "POLE-EDM",
                        ifelse(S9a$MSI_H %in% TRUE, "MSI-H",
                               ifelse(S9a$TMB_per_Mb_MAF >= tmb_hyper, "Other hypermutated (TMB>=10)", "Non-hypermutated")))
}

{#### S9b: Frequency by Hypermutation Status ####
  # Grouping TCGA patients by cohort and status
  add_stratum <- function(d) {
    d <- d[d$source == "TCGA", ]
    d$stratum_group <- paste(d$cohort, S9a$stratum[match(d$patient_id, S9a$patientId)], sep = " | ")
    d
  }
  
  S9b <- do.call(rbind, lapply(names(variant_sets), function(vs) {
    f <- freq_table(add_stratum(freq_den), add_stratum(freq_num[[vs]]), "stratum_group")
    data.frame(variant_set = vs, gene = f$gene, cohort = sub(" \\| .*", "", f$group), stratum = sub(".* \\| ", "", f$group),
               f[, setdiff(names(f), c("gene", "group"))], stringsAsFactors = FALSE)
  }))
  S9b <- S9b[order(S9b$variant_set, S9b$gene, S9b$cohort, S9b$stratum), ]
}

# Mutation Tables (Tables S4 - S7) ---------------------
{#### Mutation Records ####
  mutations <- data.frame(gene                   = comb_records$gene,
                          Mutation.AA            = mutation_id(comb_records),
                          Variant_Classification = comb_records$Variant_Classification,
                          AA_position            = comb_records$AA_position,
                          patient_id             = comb_records$patient_id,
                          patient_key            = comb_records$pkey,
                          sample_id              = comb_records$sample_id,
                          source                 = comb_records$source,
                          study                  = comb_records$study,
                          cohort_label           = comb_records$cohort,
                          in_propeller           = comb_records$in_propeller,
                          stringsAsFactors       = FALSE)
  mutations$residue        <- residue_of(mutations$Mutation.AA)
  mutations$key            <- key(mutations$gene, mutations$Mutation.AA, mutations$patient_key)
  mutations$is_missense    <- mutations$Variant_Classification == "Missense_Mutation"
  mutations$conserved      <- mapply(function(g, p) p %in% conserved_positions[[g]], mutations$gene, mutations$AA_position)
  mutations$interface_sets <- interface_label(mutations$gene, mutations$AA_position)
  
  # Sources reporting each mutation
  sources <- tapply(mutations$source, mutations$key, function(x) paste(intersect(c("TCGA", "CBIO"), x), collapse = "+"))
  mutations$reported_in_sources <- as.character(sources[mutations$key])
}

{#### Cancer Types ####
  # Cancer types of the mutated cBioPortal samples
  cbp_clin <- do.call(rbind, lapply(unique(cbp_records$study), function(s) {
    clin <- tryCatch(as.data.frame(get_clinical_by_sample(study_id  = s,
                                                          sample_id = unique(cbp_records$sample_id[cbp_records$study == s]),
                                                          clinical_attribute = c("CANCER_TYPE", "CANCER_TYPE_DETAILED"))),
                     error = function(e) NULL)
    if (is.null(clin) || !nrow(clin)) return(NULL)
    data.frame(id = paste(s, clin$sampleId), attribute = clin$clinicalAttributeId, value = clin$value,
               stringsAsFactors = FALSE)
  }))
  cbp_cancer_type <- function(attribute) {
    clin <- cbp_clin[cbp_clin$attribute == attribute, ]
    clin$value[match(paste(mutations$study, mutations$sample_id), clin$id)]
  }
  
  # Falling back on the cancer type of the study
  type       <- cbp_cancer_type("CANCER_TYPE")
  study_type <- all_studies$cancerTypeId[match(mutations$study, all_studies$studyId)]
  is_tcga    <- mutations$source == "TCGA"
  mutations$cancer_type <- fill_na(ifelse(is_tcga, tcga_label(mutations$study), ifelse(is.na(type), study_type, type)))
  mutations$cancer_type_detailed <- fill_na(ifelse(is_tcga, project_names[mutations$study],
                                                   cbp_cancer_type("CANCER_TYPE_DETAILED")))
}

{#### Tumour Samples ####
  # Every sample of a patient carrying the mutation (TCGA aliquots collapsed to samples)
  sample_key <- function(study, id) {
    id <- ifelse(grepl("^TCGA-", id), substr(id, 1, 16), id)
    ifelse(grepl("^TCGA-", id) | grepl("^P-[0-9]{7}", id), id, paste(study, id, sep = ":"))
  }
  
  sample_cols <- c("study", "sample_id", "patient_id", "gene", "protein_change")
  samples <- rbind(tcga_long[tcga_long$gene %in% genes_of_interest, sample_cols], cbp_long[, sample_cols])
  samples <- samples[!is.na(samples$protein_change) & samples$protein_change != "", ]
  samples_by_mutation <- tapply(sample_key(samples$study, samples$sample_id),
                                key(samples$study, samples$patient_id, samples$gene, samples$protein_change),
                                function(x) paste(unique(x), collapse = ";"))
  
  sample_keys <- as.character(samples_by_mutation[key(mutations$study, mutations$patient_id, mutations$gene,
                                                      mutations$Mutation.AA)])
  mutations$sample_keys <- ifelse(is.na(sample_keys), sample_key(mutations$study, mutations$sample_id), sample_keys)
  count_samples <- function(x) count_unique(unlist(strsplit(x, ";", fixed = TRUE)))
  
  prop_mutations <- mutations[mutations$in_propeller, ]
}

{#### S4 - S7: Propeller Mutations ####
  # Patients per group, formatted as "group (n)"
  count_by <- function(patient, group) {
    n <- sort(tapply(patient, group, count_unique), decreasing = TRUE)
    paste0(names(n), " (", n, ")", collapse = "; ")
  }
  
  # One row per amino acid change and cohort
  profiled <- with(S8a[S8a$variant_set == "all_mutations", ], setNames(n_patients_profiled, paste(gene, figure_label)))
  mutations_by_cohort <- function(d) {
    cols <- c("gene", "AA_position", "residue", "Mutation.AA", "Variant_Classification",
              "cohort_label", "cancer_type", "cancer_type_detailed")
    out <- aggregate(d["patient_key"], d[cols], count_unique)
    names(out)[names(out) == "patient_key"] <- "n_patients"
    n_samples <- tapply(d$sample_keys, do.call(key, unname(d[cols])), count_samples)
    out$n_samples         <- as.integer(n_samples[do.call(key, unname(out[cols]))])
    out$cohort_n_patients <- unname(profiled[paste(out$gene, out$cohort_label)])
    out$pct_of_cohort     <- round(100 * out$n_patients / out$cohort_n_patients, 3)
    out$interface_sets    <- interface_label(out$gene, out$AA_position)
    out[order(out$AA_position, out$Mutation.AA, -out$n_patients), ]
  }
  
  # One row per amino acid change
  mutations_summary <- function(d) {
    out <- do.call(rbind, lapply(split(d, paste(d$gene, d$Mutation.AA, d$Variant_Classification)), function(x) data.frame(
      gene                   = x$gene[1],
      residue                = x$residue[1],
      AA_position            = x$AA_position[1],
      AA_change              = x$Mutation.AA[1],
      Variant_Classification = x$Variant_Classification[1],
      n_patients_total       = count_unique(x$patient_key),
      n_samples_total        = count_samples(x$sample_keys),
      cancer_types           = count_by(x$patient_key, x$cancer_type),
      cohorts                = count_by(x$patient_key, x$cohort_label),
      sources                = paste(intersect(c("TCGA", "CBIO"), x$source), collapse = "+"),
      in_propeller           = x$in_propeller[1],
      conserved              = x$conserved[1],
      interface_sets         = x$interface_sets[1],
      stringsAsFactors       = FALSE)))
    out[order(out$AA_position, out$AA_change), ]
  }
  
  # One row per residue
  residues_summary <- function(d) {
    out <- do.call(rbind, lapply(split(d, paste(d$gene, d$AA_position)), function(x) data.frame(
      gene               = x$gene[1],
      residue            = x$residue[1],
      AA_position        = x$AA_position[1],
      n_patients_total   = count_unique(x$patient_key),
      n_mutation_records = nrow(x),
      AA_changes         = count_by(x$patient_key, x$Mutation.AA),
      cancer_types       = count_by(x$patient_key, x$cancer_type),
      conserved          = x$conserved[1],
      interface_sets     = x$interface_sets[1],
      stringsAsFactors   = FALSE)))
    out[order(out$AA_position), ]
  }
  
  # Tables for one gene
  gene_tables <- function(gene) {
    d         <- prop_mutations[prop_mutations$gene == gene, ]
    missense  <- d[d$is_missense, ]
    interface <- missense[missense$conserved & missense$AA_position %in% unlist(interface_sets[[gene]]), ]
    list(mutations_by_cohort = mutations_by_cohort(d),
         mutations_summary   = mutations_summary(d),
         residues_summary    = residues_summary(d),
         missense_summary    = if (nrow(missense)) mutations_summary(missense),
         interface_mutations = if (nrow(interface)) mutations_summary(interface))
  }
  
  S4 <- gene_tables("WDR5")
  S5 <- gene_tables("RBBP5")
  S6 <- gene_tables("WDR82")
  S7 <- mutations_summary(prop_mutations[prop_mutations$is_missense, ])
}

{#### S3c: Mutations Shared Between Sources ####
  source_overlap <- function(d, label) {
    counts <- as.data.frame(table(gene = d$gene, reported_in_sources = d$reported_in_sources),
                            responseName = "n_patient_mutations_deduplicated")
    counts <- counts[counts$n_patient_mutations_deduplicated > 0, ]
    raw    <- mutations[mutations$key %in% d$key, ]
    for (s in c("TCGA", "CBIO")) {
      counts[[paste0("raw_records_", s)]] <- as.integer(lookup(table(raw$gene[raw$source == s]), as.character(counts$gene)))
    }
    data.frame(counts[order(counts$gene), ], set = label)
  }
  
  S3c <- rbind(
    source_overlap(prop_mutations, "all mutations, beta-propeller (TCGA + cBioPortal, as in the barplot)"),
    source_overlap(prop_mutations[prop_mutations$is_missense, ], "missense, beta-propeller (TCGA + cBioPortal)"),
    source_overlap(prop_mutations[prop_mutations$is_missense & prop_mutations$conserved, ],
                   "missense, beta-propeller, conserved (TCGA + cBioPortal)"))
}

# Mutated Patients (Table S10) ---------------------
# Patients profiled for all three genes
patient_mutations <- mutations[paste(mutations$study, mutations$patient_key) %in% full, ]
patient_mutations$coding <- !grepl(":", patient_mutations$Mutation.AA)
patient_mutations$label  <- ifelse(patient_mutations$coding,
                                   paste0(patient_mutations$Mutation.AA, " (", patient_mutations$Variant_Classification, ")"),
                                   patient_mutations$Variant_Classification)

S10 <- do.call(rbind, lapply(split(patient_mutations, patient_mutations$patient_key), function(x) {
  out <- data.frame(patient_key      = x$patient_key[1],
                    patientId        = x$patient_id[1],
                    source           = x$source[1],
                    studies          = collapse(x$study),
                    cohort_label     = x$cohort_label[1],
                    n_genes_mutated  = count_unique(x$gene),
                    genes_mutated    = collapse(x$gene),
                    n_mutations      = count_unique(paste(x$study, x$gene, x$label)),
                    any_coding       = any(x$coding),
                    any_missense     = any(x$is_missense),
                    any_propeller    = any(x$in_propeller),
                    stringsAsFactors = FALSE)
  for (g in genes_of_interest) out[[g]] <- paste(unique(x$label[x$gene == g]), collapse = "; ")
  out
}))
S10$hypermutation_stratum <- S9a$stratum[match(S10$patientId, S9a$patientId)]
S10 <- S10[order(S10$source, S10$cohort_label, S10$patientId), ]

# Propeller Mutation Burden (Table S11) ---------------------
{#### S11a: Mutation Classes ####
  # Each mutation once per patient, per gene and across all genes
  split_genes <- function(d) {
    d <- d[!duplicated(d$key), ]
    d <- rbind(d, transform(d, gene = "ANY"))
    split(d, d$gene)
  }
  
  class_composition <- function(d, label) {
    do.call(rbind, lapply(split_genes(d), function(x) {
      n          <- sort(table(x$Variant_Classification), decreasing = TRUE)
      n_patients <- tapply(x$patient_key, x$Variant_Classification, count_unique)
      data.frame(set                    = label,
                 gene                   = x$gene[1],
                 Variant_Classification = names(n),
                 n_mutations            = as.integer(n),
                 pct_of_mutations       = round(100 * as.integer(n) / nrow(x), 2),
                 n_patients             = as.integer(n_patients[names(n)]),
                 n_mutations_total      = nrow(x),
                 n_patients_total       = count_unique(x$patient_key),
                 stringsAsFactors       = FALSE)
    }))
  }
  
  S11a <- rbind(class_composition(prop_mutations, "TCGA + cBioPortal (combined barplot)"),
                class_composition(prop_mutations[prop_mutations$source == "TCGA", ], "TCGA (GDC) only"))
}

{#### S11b: Cohorts Ranked by Propeller Frequency ####
  cols <- c("variant_set", "gene", "cohort", "n_patients_profiled", "n_patients_mutated_propeller",
            "pct_mutated_propeller", "pct_mutated_propeller_lo95", "pct_mutated_propeller_hi95")
  by_cohort  <- transform(S8a[S8a$meets_min_profiled, ], cohort = figure_label)
  by_project <- transform(S8b[S8b$source == "TCGA (GDC)", ], cohort = tcga_label(study))
  
  S11b <- rbind(data.frame(set = "TCGA + cBioPortal (figure labels)", by_cohort[, cols]),
                data.frame(set = "TCGA (GDC) only", by_project[, cols]))
  S11b <- S11b[order(S11b$set, S11b$variant_set, S11b$gene, -S11b$pct_mutated_propeller), ]
  S11b$rank <- ave(-S11b$pct_mutated_propeller, S11b$set, S11b$variant_set, S11b$gene,
                   FUN = function(x) rank(x, ties.method = "min"))
}

{#### S11c: Mutation Totals ####
  mutation_totals <- function(d, label) {
    do.call(rbind, lapply(split_genes(d), function(x) {
      p <- x[x$in_propeller, ]
      data.frame(set                             = label,
                 gene                            = x$gene[1],
                 n_mutations_all_positions       = nrow(x),
                 n_mutations_propeller           = nrow(p),
                 n_mutations_propeller_conserved = sum(p$conserved),
                 pct_propeller_conserved         = round(100 * mean(p$conserved), 2),
                 n_missense_propeller            = sum(p$is_missense),
                 n_missense_propeller_conserved  = sum(p$is_missense & p$conserved),
                 n_patients_propeller            = count_unique(p$patient_key),
                 n_patients_propeller_conserved  = count_unique(p$patient_key[p$conserved]),
                 stringsAsFactors                = FALSE)
    }))
  }
  
  S11c <- rbind(mutation_totals(mutations, "TCGA + cBioPortal (combined barplot)"),
                mutation_totals(mutations[mutations$source == "TCGA", ], "TCGA (GDC) only"))
}

# Final Tables ---------------------
# Listing missense mutations (primary analysis) first
format_table <- function(d) {
  if ("variant_set" %in% names(d)) {
    d <- data.frame(analysis = ifelse(d$variant_set == "missense_only", "Primary", "Secondary"), d)
    d <- d[order(d$analysis), ]
    d$variant_set <- sub("all_mutations", "protein_altering", d$variant_set)
  }
  names(d)    <- sub("all_mutations", "protein_altering", names(d))
  rownames(d) <- NULL
  d
}

Final_tables <- c(
  list(S1 = S1, S2 = S2, S2b = S2b, S2c = S2c, S2d = S2d,
       S3a = S3a, S3b = S3b, S3c = S3c, S3e = S3e, S3f = S3f, S3g = S3g),
  setNames(S4, paste0("S4_WDR5_", names(S4))),
  setNames(S5, paste0("S5_RBBP5_", names(S5))),
  setNames(S6, paste0("S6_WDR82_", names(S6))),
  list(S7 = S7, S8a = S8a, S8b = S8b, S8c = S8c, S8e = S8e, S9a = S9a, S9b = S9b, S10 = S10,
       S11a = S11a, S11b = S11b, S11c = S11c))
Final_tables <- lapply(Filter(Negate(is.null), Final_tables), format_table)