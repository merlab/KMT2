# Packages ----
library(ggplot2)
library(httr)
library(jsonlite)

# Mutational Data ---------------------
# Records, denominators and functions from the mutational analysis
if (!exists("comb_records")) source("01_mutational_analysis.R")

# Thresholds
exome_mb     <- 38   # Callable exome (Mb)
hypermut_cut <- 10   # Hypermutated (mutations per Mb)
low_info_exp <- 3    # Expected mutated patients below which a cohort is flagged
min_rank_n   <- 30   # Minimum patients for a cohort to be ranked or plotted

# Coding length of each β-propeller (Mb)
cds_mb <- 3 * (prop_end - prop_start + 1) / 1e6

# Mutation sets
numerators <- c(all = "protein_altering", mis = "missense_only")

# Tumour Mutational Burden ---------------------
max_or_na <- function(x) if (all(is.na(x))) NA_real_ else max(x, na.rm = TRUE)

# Adding the profiled and β-propeller mutation status of each gene
add_status <- function(patients, den, rec) {
  id       <- key(patients$study, patients$patient_id)
  missense <- rec$Variant_Classification == "Missense_Mutation"
  rec_id   <- key(rec$study, rec$patient_id)
  for (g in genes_of_interest) {
    patients[[paste0(g, "_prof")]] <- id %in% key(den$study, den$patient_id)[den$gene == g]
    patients[[paste0(g, "_all")]]  <- id %in% rec_id[rec$gene == g]
    patients[[paste0(g, "_mis")]]  <- id %in% rec_id[rec$gene == g & missense]
  }
  patients
}

{#### TCGA Patients ####
  # Protein-altering mutations per Mb (highest sample per patient)
  samples    <- unique(tcga_long[, c("study", "patient_id", "sample_id")])
  n_nonsyn   <- table(tcga_long$sample_id[tcga_long$Variant_Classification %in% nonsyn])
  sample_tmb <- as.numeric(n_nonsyn[samples$sample_id]) / exome_mb
  sample_tmb[is.na(sample_tmb)] <- 0
  patient_tmb <- tapply(sample_tmb, key(samples$study, samples$patient_id), max)
  
  tcga_tmb <- data.frame(source           = "TCGA",
                         cohort           = tcga_label(tcga_patients$study),
                         tcga_patients[, c("study", "patient_id")],
                         TMB              = as.numeric(patient_tmb[key(tcga_patients$study, tcga_patients$patient_id)]),
                         stringsAsFactors = FALSE)
  tcga_tmb <- add_status(tcga_tmb, tcga_den, tcga_prop_records)
}

{#### cBioPortal Patients ####
  # TMB reported by each study
  study_tmb <- function(study) {
    d <- tryCatch(cbp_get(sprintf("/studies/%s/clinical-data", study),
                          list(clinicalDataType = "SAMPLE", attributeId = "TMB_NONSYNONYMOUS")),
                  error = function(e) NULL)
    if (!is.data.frame(d)) {
      message("No TMB available for ", study)
      return(NULL)
    }
    data.frame(id = key(study, d$sampleId), TMB = suppressWarnings(as.numeric(d$value)), stringsAsFactors = FALSE)
  }
  reported_tmb <- do.call(rbind, lapply(sort(unique(cbp_profiled$study)), study_tmb))
  
  # Highest sample per patient
  sample_tmb  <- reported_tmb$TMB[match(key(cbp_profiled$study, cbp_profiled$sampleId), reported_tmb$id)]
  patient_tmb <- tapply(sample_tmb, key(cbp_profiled$study, cbp_profiled$patientId), max_or_na)
  
  cbp_patients <- unique(data.frame(study = cbp_profiled$study, patient_id = cbp_profiled$patientId, stringsAsFactors = FALSE))
  cbp_tmb <- data.frame(source           = "cBioPortal",
                        cohort           = cbp_cohort_label(cbp_patients$study),
                        cbp_patients,
                        TMB              = as.numeric(patient_tmb[key(cbp_patients$study, cbp_patients$patient_id)]),
                        stringsAsFactors = FALSE)
  cbp_tmb <- add_status(cbp_tmb, cbp_den, cbp_records[cbp_records$in_propeller, ])
}

# Observed and Expected Frequencies ---------------------
{#### Expected Mutations ####
  # P(mutated) = 1 - exp(-TMB x coding length), calibrated so that overall observed / expected = 1
  add_expected <- function(patients) {
    for (num in names(numerators)) for (g in genes_of_interest) {
      use      <- patients[[paste0(g, "_prof")]] & !is.na(patients$TMB)
      expected <- ifelse(use, 1 - exp(-patients$TMB * cds_mb[[g]]), NA_real_)
      scale    <- sum(patients[[paste0(g, "_", num)]][use]) / sum(expected[use])
      if (!is.finite(scale) || scale == 0) scale <- NA_real_
      patients[[paste0(g, "_exp_", num)]] <- expected * scale
    }
    patients
  }
  
  tcga_tmb <- add_expected(tcga_tmb)
  cbp_tmb  <- add_expected(cbp_tmb)
  comb_tmb <- rbind(tcga_tmb, cbp_tmb)
}

{#### Observed / Expected by Cohort ####
  # Gamma-Poisson empirical Bayes shrinkage of observed / expected
  eb_shrink <- function(o, e) {
    nll <- function(p) {
      a <- exp(p[1])
      b <- exp(p[2])
      -sum(lgamma(o + a) - lgamma(a) - lfactorial(o) + a * log(b) + o * log(e) - (o + a) * log(e + b))
    }
    fit <- optim(c(0, 0), nll, method = "L-BFGS-B", lower = c(-5, -5), upper = c(8, 8))
    a <- exp(fit$par[1])
    b <- exp(fit$par[2])
    data.frame(OE = (o + a) / (e + b), lo = qgamma(0.025, o + a, e + b), hi = qgamma(0.975, o + a, e + b),
               prior_cv = 1 / sqrt(a))
  }
  
  # Summary of one gene and mutation set
  summarise_gene <- function(patients, g, num) {
    # Keeping cohorts with enough profiled patients
    d   <- patients[patients[[paste0(g, "_prof")]], ]
    n   <- table(d$cohort)
    d   <- d[d$cohort %in% names(n)[n >= min_cohort_patients], ]
    grp <- factor(d$cohort)
    total <- function(x) as.vector(tapply(x, grp, sum))
    
    # Patients per cohort
    mutated    <- d[[paste0(g, "_", num)]]
    expected   <- d[[paste0(g, "_exp_", num)]]
    with_tmb   <- !is.na(expected)
    hyper      <- with_tmb & d$TMB >= hypermut_cut
    n_profiled <- total(rep(1, nrow(d)))
    n_all      <- total(d[[paste0(g, "_all")]])
    n_mis      <- total(d[[paste0(g, "_mis")]])
    n_tmb      <- total(with_tmb)
    n_hyper    <- total(hyper)
    o          <- total(mutated & with_tmb)
    e          <- total(ifelse(with_tmb, expected, 0))
    nonhyper   <- total(mutated & with_tmb & !hyper) / total(with_tmb & !hyper)
    pan_freq   <- sum(o) / sum(n_tmb)
    ok         <- e > 0
    
    # Empirical Bayes estimates
    eb <- data.frame(OE = rep(NA_real_, length(e)), lo = NA_real_, hi = NA_real_, prior_cv = NA_real_)
    if (sum(ok) >= 3) {
      eb[ok, ]    <- eb_shrink(o[ok], e[ok])
      eb$prior_cv <- eb$prior_cv[ok][1]
    }
    
    # Exact Poisson intervals and enrichment tests
    ci <- t(mapply(function(o, e) if (e > 0) poisson.test(o, e)$conf.int[1:2] else c(NA_real_, NA_real_), o, e))
    p  <- mapply(function(o, e) if (e > 0) poisson.test(o, e, alternative = "greater")$p.value else NA_real_, o, e)
    
    # Ranking cohorts
    rank_cohorts <- function(x) {
      use <- n_profiled >= min_rank_n & is.finite(x)
      out <- rep(NA_integer_, length(x))
      out[use] <- rank(-x[use], ties.method = "min")
      out
    }
    
    data.frame(numerator = numerators[[num]], gene = g, cohort = levels(grp), n_profiled = n_profiled,
               n_protein_altering = n_all, protein_altering_pct = round(100 * n_all / n_profiled, 2),
               n_missense = n_mis, missense_pct = round(100 * n_mis / n_profiled, 2),
               n_with_tmb = n_tmb, n_hypermut = n_hyper,
               observed = o, exp_n = round(e, 2), exp_pct = round(100 * e / n_tmb, 2),
               OE = round(o / e, 2), OE_lo = round(ci[, 1], 2), OE_hi = round(ci[, 2], 2),
               
               # TMB-adjusted frequency, with and without shrinkage
               adj_pct = round(100 * pan_freq * eb$OE, 2),
               adj_lo  = round(100 * pan_freq * eb$lo, 2),
               adj_hi  = round(100 * pan_freq * eb$hi, 2),
               eb_prior_cv = round(eb$prior_cv, 3),
               std_pct = ifelse(ok, round(100 * pan_freq * o / e, 2), NA_real_),
               std_lo  = round(100 * pan_freq * ci[, 1], 2),
               std_hi  = round(100 * pan_freq * ci[, 2], 2),
               
               p_enrich = signif(p, 3), fdr = signif(p.adjust(p, "BH"), 3),
               nonhyper_pct = round(100 * nonhyper, 2),
               rank_raw = rank_cohorts(total(mutated) / n_profiled),
               rank_adj = rank_cohorts(eb$OE),
               rank_nonhyper = rank_cohorts(nonhyper),
               low_info = e < low_info_exp,
               stringsAsFactors = FALSE)
  }
  
  # Summary of all genes and mutation sets
  summarise_oe <- function(patients) {
    out <- do.call(rbind, lapply(names(numerators), function(num) {
      do.call(rbind, lapply(genes_of_interest, function(g) summarise_gene(patients, g, num)))
    }))
    out[order(out$numerator, out$gene, out$rank_adj, -out$n_profiled), ]
  }
  
  tcga_oe <- summarise_oe(tcga_tmb)
  cbp_oe  <- summarise_oe(cbp_tmb)
  comb_oe <- summarise_oe(comb_tmb)
}

{#### S9c: TMB-Adjusted Frequency (TCGA) ####
  median_tmb <- tapply(tcga_tmb$TMB, tcga_tmb$cohort, median)
  
  S9c <- with(tcga_oe, data.frame(
    analysis            = ifelse(numerator == "missense_only", "Primary", "Secondary"),
    variant_set         = numerator,
    region              = "beta-propeller",
    gene                = gene,
    cohort              = cohort,
    source              = "TCGA (GDC)",
    n_patients_profiled = n_profiled,
    n_patients_with_TMB = n_with_tmb,
    median_TMB_per_Mb   = round(as.numeric(median_tmb[cohort]), 2),
    n_TMB_10_or_more    = n_hypermut,
    pct_TMB_10_or_more  = round(100 * n_hypermut / n_with_tmb, 1),
    observed            = observed,
    expected            = exp_n,
    obs_exp             = OE,
    obs_exp_lo95        = OE_lo,
    obs_exp_hi95        = OE_hi,
    p_enrichment        = p_enrich,
    FDR                 = fdr,
    pct_mutated         = round(100 * observed / n_with_tmb, 2),
    stringsAsFactors    = FALSE))
  S9c <- S9c[order(S9c$analysis, S9c$gene, -S9c$obs_exp, S9c$cohort), ]
}

# TMB-Adjusted Plots ---------------------
{#### Plot Functions ####
  num_label <- c(all = "protein-altering, β-propeller", mis = "missense only, β-propeller")
  y_label   <- c(all = "β-propeller protein-altering mutation (%)", mis = "β-propeller missense mutation (%)")
  
  tmb_theme <- function(legend = "none") {
    theme_classic() +
      theme(
        plot.title       = element_text(hjust = 0.5, size = 24, face = "bold"),
        axis.text.x      = element_text(size = 18, angle = 45, hjust = 1, face = "bold"),
        axis.title.x     = element_text(size = 22, face = "bold", margin = margin(t = 20)),
        axis.text.y      = element_text(size = 18, face = "bold"),
        axis.title.y     = element_text(size = 22, face = "bold", margin = margin(r = 35)),
        legend.position  = legend,
        legend.text      = element_text(size = 20),
        axis.line.x      = element_line(color = "black"),
        strip.text       = element_text(size = 24, face = "bold"),
        strip.background = element_rect(fill = "lightgrey", color = "black")
      )
  }
  
  # Raw and adjusted frequency of each cohort, optionally limited to the top cohorts
  adjusted_freq <- function(oe, num, top_only) {
    d <- oe[oe$numerator == numerators[[num]] & !is.na(oe$std_pct) & oe$n_profiled >= min_rank_n, ]
    d$frequency_pct <- d$std_pct
    d$raw_pct       <- if (num == "all") d$protein_altering_pct else d$missense_pct
    if (!top_only) return(d)
    
    d <- d[d$raw_pct > 0, ]
    do.call(rbind, lapply(split(d, d$gene), function(x) head(x[order(-x$frequency_pct, -x$n_profiled), ], top_n)))
  }
  
  # Adjusted frequency with 95% confidence intervals
  plot_adjusted <- function(d, title, ylab) {
    d$cohort <- paste(d$cohort, d$gene, sep = "___")
    plot_freq_bars(d, title, "Cohort", ylab) +
      geom_errorbar(aes(ymin = std_lo, ymax = std_hi), width = 0.3, linewidth = 0.6) +
      scale_x_discrete(labels = function(x) sub("___.*$", "", x))
  }
  
  # Raw frequency next to adjusted frequency
  plot_raw_vs_adjusted <- function(d, title, ylab) {
    d$cohort <- paste(d$cohort, d$gene, sep = "___")
    long <- rbind(
      data.frame(d[, c("cohort", "gene", "raw_pct")], type = "Raw", pct = d$raw_pct, lo = NA_real_, hi = NA_real_),
      data.frame(d[, c("cohort", "gene", "raw_pct")], type = "TMB-adjusted", pct = d$std_pct, lo = d$std_lo, hi = d$std_hi))
    
    ggplot(long, aes(x = reorder(cohort, -raw_pct), y = pct, fill = type)) +
      geom_col(position = position_dodge(0.8), width = 0.8) +
      geom_errorbar(aes(ymin = lo, ymax = hi), position = position_dodge(0.8), width = 0.3, na.rm = TRUE) +
      facet_wrap(~gene, ncol = 1, scales = "free", labeller = as_labeller(gene_labels)) +
      scale_fill_manual(values = c("Raw" = "grey70", "TMB-adjusted" = "grey25"), name = NULL) +
      scale_x_discrete(labels = function(x) sub("___.*$", "", x)) +
      tmb_theme("top") +
      labs(title = title, x = "Cohort", y = ylab)
  }
  
  # Adjusted frequency split by the mutation classes observed in each cohort
  adjusted_breakdown <- function(rec, freq) {
    patients <- unique(rec[, c("cohort", "gene", "patient_id", "Variant_Classification")])
    bd <- aggregate(patient_id ~ cohort + gene + Variant_Classification, data = patients, FUN = length)
    bd$share         <- bd$patient_id / ave(bd$patient_id, bd$gene, bd$cohort, FUN = sum)
    bd$frequency_pct <- bd$share * freq$std_pct[match(key(bd$gene, bd$cohort), key(freq$gene, freq$cohort))]
    bd[!is.na(bd$frequency_pct), ]
  }
  
  # TMB of each cohort
  plot_cohort_tmb <- function(patients, title) {
    d <- patients[!is.na(patients$TMB), ]
    n <- table(d$cohort)
    d <- d[d$cohort %in% names(n)[n >= min_cohort_patients], ]
    d$TMB <- pmax(d$TMB, 0.01)
    
    ggplot(d, aes(x = reorder(cohort, -TMB, FUN = median), y = TMB, fill = source)) +
      geom_boxplot(outlier.size = 0.6) +
      geom_hline(yintercept = hypermut_cut, linetype = "dashed") +
      scale_y_log10() +
      scale_fill_manual(values = c(TCGA = "grey80", cBioPortal = "grey45"), name = NULL) +
      tmb_theme(if (length(unique(d$source)) > 1) "top" else "none") +
      labs(title = title, x = "Cohort", y = "TMB (mutations/Mb)")
  }
  
  # All plots for one dataset
  plot_tmb_set <- function(name, oe, patients, rec, top_only = TRUE) {
    # Mutation frequency
    for (num in names(numerators)) {
      freq    <- adjusted_freq(oe, num, top_only)
      mutated <- freq[freq$raw_pct > 0, ]
      title   <- paste0(name, ": TMB-adjusted frequency (", num_label[[num]], ")")
      ylab    <- paste0("TMB-adjusted patients with a\n", y_label[[num]])
      if (!top_only) print(plot_adjusted(freq, title, ylab))
      print(plot_adjusted(mutated, title, ylab))
      print(plot_raw_vs_adjusted(mutated, paste0(name, ": raw vs TMB-adjusted (", num_label[[num]], ")"),
                                 paste0("Patients with a\n", y_label[[num]])))
    }
    
    # Mutation classes
    freq <- adjusted_freq(oe, "all", top_only)
    bd   <- adjusted_breakdown(rec, freq)
    for (g in intersect(genes_of_interest, bd$gene)) {
      print(plot_stacked_mutations(bd, g, "Cohort", paste0("TMB-adjusted patients with a\n", y_label[["all"]])))
    }
    
    # Tumour mutational burden
    cohorts <- if (top_only) freq$cohort else oe$cohort
    print(plot_cohort_tmb(patients[patients$cohort %in% cohorts, ], paste0(name, ": tumour mutational burden by cohort")))
  }
}

{#### Frequency, Breakdown and TMB Plots ####
  prop_tcga <- comb_prop_records[comb_prop_records$source == "TCGA", ]
  prop_cbp  <- comb_prop_records[comb_prop_records$source == "CBIO", ]
  
  plot_tmb_set("TCGA", tcga_oe, tcga_tmb, prop_tcga, top_only = FALSE)
  plot_tmb_set("cBioPortal", cbp_oe, cbp_tmb, prop_cbp)
  plot_tmb_set("Combined", comb_oe, comb_tmb, comb_prop_records)
}

{#### Observed / Expected Forest Plots (TCGA Missense) ####
  plot_oe_forest <- function(g) {
    d <- tcga_oe[tcga_oe$numerator == "missense_only" & tcga_oe$gene == g & tcga_oe$n_profiled >= min_rank_n &
                   is.finite(tcga_oe$OE) & tcga_oe$observed > 0, ]
    d <- d[order(-d$OE, d$cohort), ]
    
    # Mutated / profiled patients beside each cohort
    d$label <- paste0(d$cohort, " (", d$observed, "/", d$n_with_tmb, ")")
    d$label <- factor(d$label, levels = rev(d$label))
    d$OE_lo <- pmax(d$OE_lo, 0.01)
    
    ggplot(d, aes(x = OE, y = label)) +
      geom_vline(xintercept = 1, linetype = "dashed", colour = "grey40") +
      geom_segment(aes(x = OE_lo, xend = OE_hi, yend = label), linewidth = 0.8) +
      geom_point(size = 4, colour = "#107173") +
      scale_x_log10(breaks = c(0.01, 0.1, 1, 10, 100), labels = c("0.01", "0.1", "1", "10", "100")) +
      tmb_theme() +
      theme(axis.text.x = element_text(angle = 0, hjust = 0.5), axis.text.y = element_text(size = 16),
            axis.title.y = element_text(margin = margin(r = 15)), plot.margin = margin(10, 25, 10, 10)) +
      labs(title = gene_labels[[g]], x = "Observed / Expected Patients (95% CI)", y = "TCGA Cohort")
  }
  
  for (g in genes_of_interest) print(plot_oe_forest(g))
}