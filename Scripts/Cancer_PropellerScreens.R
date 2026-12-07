# Packages ----
library(ggplot2)
library(patchwork)
library(httr)
library(jsonlite)
library(TCGAbiolinks)

# Settings ---------------------
# Genes, protein lengths and β-propeller boundaries
genes_of_interest <- c("WDR5", "RBBP5", "WDR82")
entrez_ids        <- c(WDR5 = 11091, RBBP5 = 5929, WDR82 = 80335)
protein_length    <- c(WDR5 = 334, RBBP5 = 538, WDR82 = 313)
prop_start        <- c(WDR5 = 32,  RBBP5 = 1,   WDR82 = 1)
prop_end          <- c(WDR5 = 334, RBBP5 = 331, WDR82 = 313)

# Cohort thresholds
cutoff              <- as.Date("2026-08-01")   # cBioPortal data public on or before this date
min_cohort_patients <- 5                       # Minimum patients profiled per cohort
top_n               <- 10                      # Cohorts shown per gene
consurf_cutoff      <- 8                       # Minimum ConSurf grade 
min_probe_frac      <- 0.02                    # Minimum fraction of patients mutated

# Protein-altering mutation classes
nonsyn <- c("Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation",
            "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
            "Splice_Site", "Translation_Start_Site")

# Mutation sets used for each frequency
variant_sets <- list(all_mutations = nonsyn, missense_only = "Missense_Mutation")
set_title    <- c(all_mutations = "Protein-Altering Mutations", missense_only = "Missense Mutations Only")

# Interacting residues
interface_sets <- list(
  WDR5 = list(
    WDR5_interface    = c(47, 49, 65, 91, 107, 133, 175, 191, 223, 224, 228, 240, 243, 249, 250, 260,
                          261, 263, 266, 288, 289, 305, 321),
    WDR5_interface2           = c(90, 150, 170, 192, 209, 223, 224, 226, 240, 246, 248, 254, 255, 260, 266,
                          289, 290, 292)),
  RBBP5 = list(
    RBBP5          = c(33, 56, 59, 64, 87, 105, 127, 130, 152, 220, 251, 272)),
  WDR82 = list(
    WDR82_SET1        = c(156, 158, 160, 161, 173, 175, 177, 178, 181, 182, 183, 184, 202, 205, 206,
                          207, 223, 224),
    WDR82_ZH2         = c(1, 3, 12, 13, 14, 15, 32, 50, 51, 52, 53, 54, 249, 290, 291, 292, 293, 294,
                          295, 296, 308, 309, 310, 311, 312),
    WDR82_RNAPII_CTD1 = c(57, 58, 59, 60, 62, 63, 64, 92, 97, 98, 99, 100, 101, 102),
    WDR82_RNAPII_CTD2 = c(1, 2, 14, 15, 50, 51, 52, 53, 293, 294, 295, 296, 306, 308),
    WDR82_interface          = c(163, 165, 177, 180, 182, 207))
)

# Short display names for cBioPortal cohorts
cbp_short_names <- c(
  "BRCA_AURORA_2023"                = "AURORA",
  "DIFG_GLASS"                      = "DIFG",
  "UCEC_CPTAC_2020"                 = "UCEC-CPTAC",
  "COAD_CPTAC_2019"                 = "COAD-CPTAC",
  "BRCA_CPTAC_2020"                 = "BRCA-CPTAC",
  "LUAD_CPTAC_2020"                 = "LUAD-CPTAC",
  "CSCC_HGSC_BCM_2014"              = "CSCC-BCM",
  "MEL_IATLAS_RIAZ_NIVOLUMAB_2017"  = "MEL-MSK",
  "SKCM_BROAD_BRAFRESIST_2012"      = "SKCM-BRAFR",
  "SKCM_BROAD"                      = "SKCM-BROAD",
  "SKCM_DFCI_2015"                  = "SKCM-DFCI",
  "SKCM_MSKCC_2014"                 = "SKCM-MSK",
  "MEL_DFCI_2019"                   = "MEL-DFCI",
  "MEL_TSAM_LIANG_2017"             = "MEL-TGEN",
  "PROSTATE_PCBM_SWISS_2019"        = "PRAD-PCBM",
  "COADREAD_CASS_2020"              = "CRC-CAS",
  "COADREAD_DFCI_2016"              = "CRC-DFCI",
  "COADREAD_GENENTECH"              = "CRC-GNE",
  "CRC_SYSUCC_2022"                 = "CRC-SYSUCC",
  "COAD_SILU_2022"                  = "COAD-SILU",
  "SCLC_JHU"                        = "SCLC-JHU",
  "BLCA_DFARBER_MSKCC_2014"         = "BLCA-DFCI",
  "BLCA_IATLAS_IMVIGOR210_2017"     = "BLCA-IMvigor",
  "RCC_IATLAS_IMMOTION150_2018"     = "RCC-IMmotion",
  "BRCA_DFCI_2020"                  = "BRCA-DFCI",
  "BRCA_IGR_2015"                   = "BRCA-IGR",
  "EGC_TMUCIH_2015"                 = "EGC-TMU",
  "BCC_UNIGE_2016"                  = "BCC-UNIGE",
  "NSCLC_TRACERX_2017"              = "TRACERx",
  "CSCC_RANSON_2022"                = "CSCC-UOW",
  "SCLC_CLCGP"                      = "SCLC-CLCGP",
  "DESM_BROAD_2015"                 = "DESM-BROAD",
  "MEL_UCLA_2016"                   = "MEL-UCLA",
  "BRCA_IATLAS_ANDERS_2022"         = "BRCA-UNC"
)

# Shared Functions ---------------------
{#### General Helpers ####
  key       <- function(...) paste(..., sep = "|")
  strip_p   <- function(x) sub("^p\\.", "", x)
  col_or_na <- function(d, col) if (col %in% names(d)) as.character(d[[col]]) else rep(NA_character_, nrow(d))
  
  # Cohort labels
  tcga_label <- function(project) toupper(sub("^TCGA-", "", project))
  cbp_cohort_label <- function(study) {
    label <- toupper(study)
    hit   <- label %in% names(cbp_short_names)
    label[hit] <- unname(cbp_short_names[label[hit]])
    label
  }
  
  # Residue number from a protein change (R181C -> 181)
  aa_pos <- function(aa) {
    m   <- regexpr("[0-9]+", aa)
    out <- rep(NA_integer_, length(aa))
    out[!is.na(m) & m > 0] <- as.integer(regmatches(aa, m))
    out
  }
  
  # Residue number from a MAF, falling back on Protein_position
  maf_aa_pos <- function(hgvsp, protein_position) {
    pos      <- aa_pos(as.character(hgvsp))
    fallback <- suppressWarnings(as.integer(sub("[-/].*", "", as.character(protein_position))))
    ifelse(is.na(pos), fallback, pos)
  }
  
  in_propeller <- function(gene, pos) {
    !is.na(pos) & gene %in% names(prop_start) & pos >= prop_start[gene] & pos <= prop_end[gene]
  }
}

{#### cBioPortal API ####
  cbp_request <- function(request, path, tries = 3) {
    for (i in seq_len(tries)) {
      r <- tryCatch(request(), error = function(e) NULL)
      if (!is.null(r) && !http_error(r)) return(fromJSON(content(r, "text", encoding = "UTF-8")))
      Sys.sleep(2 * i)
    }
    stop("cBioPortal request failed: ", path)
  }
  
  cbp_get <- function(path, query = list()) {
    cbp_request(function() GET(paste0("https://www.cbioportal.org/api", path), query = query,
                               accept_json(), timeout(300)), path)
  }
  
  cbp_post <- function(path, body) {
    cbp_request(function() POST(paste0("https://www.cbioportal.org/api", path), body = toJSON(body, auto_unbox = TRUE),
                                content_type_json(), accept_json(), timeout(300)), path)
  }
}

{#### Mutation Records and Frequencies ####
  record_cols <- c("source", "study", "cohort", "sample_id", "patient_id", "gene", "Variant_Classification",
                   "protein_change", "AA_position", "genomic_id")
  
  # Protein change, or genomic change when there is none
  mutation_id <- function(d) ifelse(!is.na(d$protein_change) & d$protein_change != "", d$protein_change, d$genomic_id)
  
  # Keeping each mutation once per patient
  dedup_records <- function(d) {
    d <- d[!is.na(d$patient_id) & d$patient_id != "", ]
    d[!duplicated(key(d$cohort, d$gene, d$patient_id, d$Variant_Classification, mutation_id(d))), ]
  }
  
  # Patients profiled per cohort and gene (denominator)
  count_profiled <- function(den) {
    counts <- aggregate(patient_id ~ cohort + gene, data = den, FUN = function(x) length(unique(x)))
    names(counts)[3] <- "n_profiled"
    counts
  }
  
  # Percentage of profiled patients carrying a mutation
  patient_freq <- function(rec, den_n, classes = NULL) {
    if (!is.null(classes)) rec <- rec[rec$Variant_Classification %in% classes, ]
    n <- if (nrow(rec)) tapply(rec$patient_id, key(rec$cohort, rec$gene), function(x) length(unique(x))) else integer(0)
    den_n$n_mutated <- as.integer(n[key(den_n$cohort, den_n$gene)])
    den_n$n_mutated[is.na(den_n$n_mutated)] <- 0L
    den_n$frequency_pct <- 100 * den_n$n_mutated / den_n$n_profiled
    den_n
  }
  
  # Frequencies for both mutation sets
  freq_both <- function(rec, den_n) {
    out <- den_n
    for (vs in names(variant_sets)) {
      freq <- patient_freq(rec, den_n, variant_sets[[vs]])
      out[[paste0("n_mutated_", vs)]] <- freq$n_mutated
      out[[paste0("pct_", vs)]]       <- round(freq$frequency_pct, 3)
    }
    out
  }
  
  # Cohorts with the highest mutation frequency for each gene
  top_cohorts <- function(rec, den_n, classes = NULL) {
    freq <- patient_freq(rec, den_n, classes)
    freq <- freq[freq$n_profiled >= min_cohort_patients & freq$n_mutated > 0, ]
    do.call(rbind, lapply(genes_of_interest, function(g) {
      x <- freq[freq$gene == g, ]
      head(x[order(-x$frequency_pct, -x$n_profiled), ], top_n)
    }))
  }
  
  # Flagging the cohorts shown in the top cohort figures
  flag_top_cohorts <- function(freq, rec, den_n) {
    for (vs in names(variant_sets)) {
      top <- top_cohorts(rec, den_n, variant_sets[[vs]])
      freq[[paste0("in_figure_", vs)]] <- key(freq$cohort, freq$gene) %in% key(top$cohort, top$gene)
    }
    freq
  }
  
  # Mutations of each class per 100 patients
  record_breakdown <- function(rec, den_n) {
    counts <- aggregate(patient_id ~ cohort + gene + Variant_Classification, data = rec, FUN = length)
    names(counts)[4] <- "n_mutations"
    counts <- merge(counts, den_n, by = c("cohort", "gene"))
    counts$frequency_pct <- 100 * counts$n_mutations / counts$n_profiled
    counts
  }
  
  # Patients of each class per 100 patients (Multi_Hit = more than one class)
  patient_breakdown <- function(rec, den_n) {
    k     <- key(rec$cohort, rec$gene, rec$patient_id)
    n_cls <- tapply(rec$Variant_Classification, k, function(x) length(unique(x)))
    rec$Variant_Classification[n_cls[k] > 1] <- "Multi_Hit"
    record_breakdown(rec[!duplicated(k), ], den_n)
  }
  
  # Mutation classes summarized across cohorts
  summarise_classes <- function(rec, den_n) {
    bd <- record_breakdown(rec, den_n)
    bd <- bd[bd$n_profiled >= min_cohort_patients, ]
    s  <- do.call(rbind, lapply(split(bd, key(bd$gene, bd$Variant_Classification)), function(x) data.frame(
      gene                   = x$gene[1],
      Variant_Classification = x$Variant_Classification[1],
      n_mutations            = sum(x$n_mutations),
      mean_frequency_pct     = mean(x$frequency_pct),
      median_frequency_pct   = median(x$frequency_pct),
      n_cohorts_present      = sum(x$n_mutations > 0),
      stringsAsFactors       = FALSE)))
    s$pct_of_gene_mutations <- round(100 * s$n_mutations / ave(s$n_mutations, s$gene, FUN = sum), 2)
    rownames(s) <- NULL
    s[order(s$gene, -s$n_mutations), ]
  }
}

{#### Frequency and Breakdown Plots ####
  gene_fill <- c("WDR5" = "#0072B2", "RBBP5" = "#D55E00", "WDR82" = "#009E73")
  gene_labels <- c("WDR5" = "WDR5", "RBBP5" = "RbBP5", "WDR82" = "WDR82")
  
  mutation_colours <- c(
    "Missense_Mutation"       = "#0F7173",
    "In_Frame_Ins"            = "#B36A5E",
    "Splice_Site"             = "#8d9958",
    "Frame_Shift_Del"         = "#861657",
    "Nonsense_Mutation"       = "#9bbfa6",
    "Translation_Start_Site"  = "#809848",
    "Frame_Shift_Ins"         = "#a68294",
    "In_Frame_Del"            = "#96ADC8",
    "Nonstop_Mutation"        = "#f9de92",
    "Multi_Hit"               = "#4D4D4D"
  )
  
  mutation_type_labels <- c(
    "Missense_Mutation"       = "Missense Mutation",
    "In_Frame_Ins"            = "InFrame Insertion",
    "Splice_Site"             = "Splice Site",
    "Frame_Shift_Del"         = "Frameshift Deletion",
    "Nonsense_Mutation"       = "Nonsense Mutation",
    "Translation_Start_Site"  = "Translation Start Site",
    "Frame_Shift_Ins"         = "Frameshift Insertion",
    "In_Frame_Del"            = "InFrame Deletion",
    "Nonstop_Mutation"        = "Nonstop Mutation",
    "Multi_Hit"               = "Multiple Types"
  )
  
  # Mutation frequency per cohort
  plot_freq_bars <- function(data, title, xlab, ylab, y = "frequency_pct") {
    ggplot(data, aes(x = reorder(cohort, -.data[[y]]), y = .data[[y]], fill = gene)) +
      geom_bar(stat = "identity", position = "dodge") +
      facet_wrap(~gene, ncol = 1, scales = "free", labeller = as_labeller(gene_labels)) +
      theme_classic() +
      theme(
        plot.title       = element_text(hjust = 0.5, size = 24, face = "bold"),
        axis.text.x      = element_text(size = 18, angle = 45, hjust = 1, face = "bold"),
        axis.title.x     = element_text(size = 22, face = "bold", margin = margin(t = 20)),
        axis.text.y      = element_text(size = 18, face = "bold"),
        axis.title.y     = element_text(size = 22, face = "bold", margin = margin(r = 35)),
        legend.position  = "none",
        axis.line.x      = element_line(color = "black"),
        strip.text       = element_text(size = 24, face = "bold"),
        strip.background = element_rect(fill = "lightgrey", color = "black")
      ) +
      scale_fill_manual(values = gene_fill) +
      labs(title = title, x = xlab, y = ylab, fill = "Gene")
  }
  
  # Mutation classes per cohort
  plot_stacked_mutations <- function(data, target_gene, xlab, ylab) {
    gene_data <- data[data$gene %in% target_gene, ]
    cohort_totals    <- tapply(gene_data$frequency_pct, gene_data$cohort, sum, na.rm = TRUE)
    gene_data$cohort <- factor(gene_data$cohort, levels = names(sort(cohort_totals, decreasing = TRUE)))
    ggplot(gene_data, aes(x = cohort, y = frequency_pct, fill = Variant_Classification)) +
      geom_bar(stat = "identity", position = "stack", width = 0.8) +
      scale_y_continuous(expand = expansion(mult = 0)) +
      scale_fill_manual(values = mutation_colours, name = "Mutation Types", labels = mutation_type_labels) +
      theme_classic() +
      theme(
        plot.title      = element_text(hjust = 0.5, size = 24, face = "bold"),
        axis.text.x     = element_text(size = 18, angle = 45, hjust = 1, face = "bold"),
        axis.title.x    = element_text(size = 22, face = "bold", margin = margin(t = 20)),
        axis.text.y     = element_text(size = 18, face = "bold"),
        axis.title.y    = element_text(size = 22, face = "bold", margin = margin(r = 20)),
        legend.title    = element_text(size = 20, face = "bold"),
        legend.text     = element_text(size = 18),
        legend.position = "right",
        axis.line.x     = element_line(color = "black")
      ) +
      labs(title = gene_labels[[target_gene]], x = xlab, y = ylab)
  }
  
  # Frequency plots across all cohorts and across mutated cohorts
  plot_frequency_set <- function(rec, den_n, title, xlab, ylab, mutated_only = FALSE) {
    for (vs in names(variant_sets)) {
      freq <- patient_freq(rec, den_n, variant_sets[[vs]])
      freq <- freq[freq$n_profiled >= min_cohort_patients, ]
      main <- paste0(title, " (", set_title[[vs]], ")")
      if (!mutated_only) print(plot_freq_bars(freq, main, xlab, ylab))
      
      # Removing cohorts without mutations
      mutated <- unique(freq$cohort[freq$n_mutated > 0])
      print(plot_freq_bars(freq[freq$cohort %in% mutated, ], main, xlab, ylab))
    }
  }
  
  # Frequency plots of the top cohorts (mutated / profiled patients above each bar)
  plot_top_cohorts <- function(rec, den_n, title, xlab, ylab, label_fun = identity) {
    for (vs in names(variant_sets)) {
      top <- top_cohorts(rec, den_n, variant_sets[[vs]])
      if (!nrow(top)) next
      
      # Ordering cohorts within each gene
      top$cohort <- paste(label_fun(top$cohort), top$gene, sep = "___")
      
      print(plot_freq_bars(top, paste0(title, "\n(", set_title[[vs]], ")"), xlab, ylab) +
              theme(plot.margin = margin(10, 10, 10, 30)) +
              geom_text(aes(label = paste0(n_mutated, "/", n_profiled)), vjust = -0.4, size = 6, fontface = "bold") +
              scale_x_discrete(labels = function(x) sub("___.*$", "", x)) +
              scale_y_continuous(expand = expansion(mult = c(0, 0.15))))
    }
  }
  
  # Mutation class plots for each gene
  plot_breakdown_set <- function(rec, den_n, xlab, ylab, label_fun = identity, top_only = FALSE, by_patient = FALSE) {
    bd <- if (by_patient) patient_breakdown(rec, den_n) else record_breakdown(rec, den_n)
    bd <- bd[bd$n_profiled >= min_cohort_patients, ]
    if (top_only) {
      top <- top_cohorts(rec, den_n)
      bd  <- bd[key(bd$cohort, bd$gene) %in% key(top$cohort, top$gene), ]
    }
    bd$cohort <- label_fun(bd$cohort)
    plots <- lapply(setNames(genes_of_interest, genes_of_interest),
                    function(g) plot_stacked_mutations(bd, g, xlab, ylab))
    for (g in genes_of_interest) print(plots[[g]])
    invisible(plots)
  }
}

# Conserved Residues (ConSurf) ---------------------
{#### Protein Sequences ####
  # WDR5 residues 32 - 334
  AA_WDR5 <- "KPNYALKFTLAGHTKAVSSVKFSPNGEWLASSSADKLIKIWGAYDGKFEKTISGHKLGISDVAWSSDSNLLVSASDDKTLKIWDVSSGKCLKTLKGHSNYVFCCNFNPQSNLIVSGSFDESVRIWDVKTGKCLKTLPAHSDPVSAVHFNRDGSLIVSSSYDGLCRIWDTASGQCLKTLIDDDNPPVSFVKFSPNGKYILAATLDNTLKLWDYSKGKCLKTYTGHKNEKYCIFANFSVTGGKWIVSGSEDNLVYIWNLQTKEIVQKLQGHTDVVISTACHPTENIIASAALENDKTIKLWKSDC"
  
  # RBBP5 residues 1 - 331
  AA_RBBP5 <- "MNLELLESFGQNYPEEADGTLDCISMALTCTFNRWGTLLAVGCNDGRIVIWDFLTRGIAKIISAHIHPVCSLCWSRDGHKLVSASTDNIVSQWDVLSGDCDQRFRFPSPILKVQYHPRDQNKVLVCPMKSAPVMLTLSDSKHVVLPVDDDSDLNVVASFDRRGEYIYTGNAKGKILVLKTDSQDLVASFRVTTGTSNTTAIKSIEFARKGSCFLINTADRIIRVYDGREILTCGRDGEPEPMQKLQDLVNRTPWKKCCFSGDGEYIVAGSARQHALYIWEKSIGNLVKILHGTRGELLLDVAWHPVRPIIASISSGVVSIWAQNQVENWSA"
  
  # WDR82 residues 1 - 313
  AA_WDR82 <- "MKLTDSVLRSFRVAKVFRENSDKINCFDFSPNGETVISSSDDDSIVLYDCQEGKPKRTLYSKKYGVDLIRYTHAANTVVYSSNKIDDTIRYLSLHDNKYIRYFPGHSKRVVALSMSPVDDTFISGSLDKTIRLWDLRSPNCQGLMHLQGKPVCSFDPEGLIFAAGVNSEMVKLYDLRSFDKGPFATFKMQYDRTCEWTGLKFSNDGKLILISTNGSFIRLIDAFKGVVMHTFGGYANSKAVTLEASFTPDSQFIMIGSEDGKIHVWNGESGIKVAVLDGKHTGPITCLQFNPKFMTFASACSNMAFWLPTIDD"
}

{#### Conserved Positions ####
  # Residue found in >= 50% of homologs, with >= 50% alignment coverage (sensitivity analysis)
  identity_conserved <- function(cs, min_pct = 50, min_msa_frac = 0.5) {
    # Most frequent residue and its percentage at each position
    top <- t(vapply(strsplit(as.character(cs$RESIDUE.VARIETY), ","), function(x) {
      x <- trimws(x[!is.na(x)])
      x <- x[nzchar(x)]
      has_percent <- grepl("%", x)
      if (!any(has_percent)) {
        return(if (length(x) == 1) c(toupper(x), "100") else c(NA_character_, NA_character_))
      }
      x   <- x[has_percent]
      res <- toupper(sub("^\\s*([A-Za-z-]+).*$", "\\1", x))
      pct <- as.numeric(regmatches(x, regexpr("[0-9.]+(?=\\s*%)", x, perl = TRUE)))
      c(res[which.max(pct)], as.character(max(pct)))
    }, character(2)))
    conserved <- !is.na(top[, 1]) & as.numeric(top[, 2]) >= min_pct & top[, 1] == cs$SEQ
    
    # Alignment coverage
    if ("MSA.DATA" %in% names(cs)) {
      msa <- do.call(rbind, strsplit(as.character(cs$MSA.DATA), "/"))
      msa_frac  <- as.numeric(msa[, 1]) / as.numeric(msa[, 2])
      conserved <- conserved & (is.na(msa_frac) | msa_frac >= min_msa_frac)
    }
    conserved
  }
  
  # ConSurf grade of each residue (* = insufficient data)
  read_consurf <- function(file, query_seq, query_start) {
    cs <- read.delim(file, comment.char = "#", stringsAsFactors = FALSE)
    
    # Keeping numbered positions
    cs <- cs[!is.na(suppressWarnings(as.integer(cs$POS))), ]
    cs$POS <- as.integer(cs$POS)
    cs$SEQ <- toupper(trimws(cs$SEQ))
    
    # Converting to full-length numbering
    query   <- strsplit(query_seq, "")[[1]]
    offsets <- unique(c(0, query_start - 1))
    matched <- vapply(offsets, function(off) {
      idx <- cs$POS + off - (query_start - 1)
      ok  <- idx >= 1 & idx <= length(query)
      if (any(ok)) mean(cs$SEQ[ok] == query[idx[ok]]) else 0
    }, numeric(1))
    cs$position_full <- as.integer(cs$POS + offsets[which.max(matched)])
    
    # Grades and conserved residues
    cs$score     <- suppressWarnings(as.numeric(col_or_na(cs, "SCORE")))
    cs$grade     <- suppressWarnings(as.integer(gsub("[^0-9]", "", cs$COLOR)))
    cs$scored    <- !is.na(cs$grade) & !grepl("\\*", cs$COLOR)
    cs$conserved <- cs$scored & cs$grade >= consurf_cutoff
    cs$conserved_identity <- cs$scored & identity_conserved(cs)
    
    cs[, c("position_full", "SEQ", "score", "grade", "scored", "conserved", "conserved_identity")]
  }
  
  consurf_dir <- file.path(data_dir, "Consurf_Alignment_Data")
  consurf <- list(
    WDR5  = read_consurf(file.path(consurf_dir, "WDR5_ConSurf", "cleaned_Q498M4_consurf_grades.txt"), AA_WDR5, 32),
    RBBP5 = read_consurf(file.path(consurf_dir, "RbBP5_ConSurf", "cleaned_Q15291_consurf_grades.txt"), AA_RBBP5, 1),
    WDR82 = read_consurf(file.path(consurf_dir, "WDR82_ConSurf", "cleaned_Q8BFQ4_consurf_grades.txt"), AA_WDR82, 1))
  
  conserved_positions <- lapply(consurf, function(x) x$position_full[x$conserved])
}

# COSMIC Mutational Analysis ---------------------
{#### COSMIC Data ####
  cosmic     <- read.delim(file.path(data_dir, "Cosmic_GenomeScreensMutant_Tsv_v104_GRCh38",
                                     "Cosmic_GenomeScreensMutant_v104_GRCh38.tsv.gz"))
  cosmic_cls <- read.delim(file.path(data_dir, "Cosmic_Classification_v104_GRCh38.tsv"), stringsAsFactors = FALSE)
  
  cosmic_genes <- cosmic[cosmic$GENE_SYMBOL %in% genes_of_interest, ]
}

{#### COSMIC Mutational Frequency ####
  # COSMIC mutation descriptions as TCGA variant classifications
  cosmic_to_tcga_vc <- c(
    "missense_variant"                  = "Missense_Mutation",
    "synonymous_variant"                = "Silent",
    "stop_gained"                       = "Nonsense_Mutation",
    "stop_lost"                         = "Nonstop_Mutation",
    "start_lost"                        = "Translation_Start_Site",
    "inframe_deletion"                  = "In_Frame_Del",
    "inframe_insertion"                 = "In_Frame_Ins",
    "frameshift_variant"                = "Frame_Shift_Del",
    "splice_region_variant"             = "Splice_Region",
    "splice_acceptor_variant"           = "Splice_Site",
    "splice_donor_variant"              = "Splice_Site",
    "intron_variant"                    = "Intron",
    "5_prime_UTR_variant"               = "5'UTR",
    "3_prime_UTR_variant"               = "3'UTR",
    "upstream_gene_variant"             = "5'Flank",
    "downstream_gene_variant"           = "3'Flank",
    "coding_sequence_variant"           = "Missense_Mutation",
    "protein_altering_variant"          = "Missense_Mutation",
    "TFBS_ablation"                     = "Targeted_Region",
    "non_coding_transcript_exon_variant"= "RNA",
    "NMD_transcript_variant"            = "RNA"
  )
  
  recoded <- unname(cosmic_to_tcga_vc[cosmic_genes$MUTATION_DESCRIPTION])
  cosmic_genes$Variant_Classification <- ifelse(is.na(recoded), cosmic_genes$MUTATION_DESCRIPTION, recoded)
  
  # Samples per primary site
  cosmic_samples      <- unique(cosmic[, c("COSMIC_SAMPLE_ID", "COSMIC_PHENOTYPE_ID")])
  cosmic_samples$site <- cosmic_cls$PRIMARY_SITE[match(cosmic_samples$COSMIC_PHENOTYPE_ID, cosmic_cls$COSMIC_PHENOTYPE_ID)]
  cosmic_genes$site   <- cosmic_samples$site[match(cosmic_genes$COSMIC_SAMPLE_ID, cosmic_samples$COSMIC_SAMPLE_ID)]
  site_totals         <- tapply(cosmic_samples$COSMIC_SAMPLE_ID, cosmic_samples$site, function(x) length(unique(x)))
  
  # Mutated samples per site, gene and class
  cosmic_any <- transform(cosmic_genes, Variant_Classification = "Any_Mutation")
  cosmic_freq <- aggregate(COSMIC_SAMPLE_ID ~ site + GENE_SYMBOL + Variant_Classification,
                           data = rbind(cosmic_genes, cosmic_any), FUN = function(x) length(unique(x)))
  names(cosmic_freq) <- c("cohort", "gene", "Variant_Classification", "n_samples")
  cosmic_freq$total_samples <- as.integer(site_totals[cosmic_freq$cohort])
  cosmic_freq$frequency     <- cosmic_freq$n_samples / cosmic_freq$total_samples
  cosmic_freq <- cosmic_freq[cosmic_freq$total_samples >= min_cohort_patients, ]
}

# TCGA Mutational Analysis ---------------------
{#### TCGA Data ####
  # Masked somatic mutations for one project
  get_mutation_data <- function(project) {
    query <- GDCquery(project       = project,
                      data.category = "Simple Nucleotide Variation",
                      data.type     = "Masked Somatic Mutation",
                      workflow.type = "Aliquot Ensemble Somatic Variant Merging and Masking")
    GDCdownload(query, method = "api", files.per.chunk = 10, directory = file.path(data_dir, "GDCdata"))
    GDCprepare(query, directory = file.path(data_dir, "GDCdata"))
  }
  
  # Using previously downloaded MAFs when available
  maf_file <- file.path(data_dir, "raw_mafs.rds")
  if (file.exists(maf_file)) {
    tcga_mafs <- readRDS(maf_file)
  } else {
    tcga_projects <- grep("^TCGA", getGDCprojects()$project_id, value = TRUE)
    tcga_mafs     <- lapply(setNames(tcga_projects, tcga_projects), get_mutation_data)
  }
}

{#### TCGA Mutation Records ####
  tcga_long <- do.call(rbind, lapply(names(tcga_mafs), function(p) {
    m <- as.data.frame(tcga_mafs[[p]])
    data.frame(source                 = "TCGA",
               study                  = p,
               cohort                 = p,
               sample_id              = m$Tumor_Sample_Barcode,
               patient_id             = substr(m$Tumor_Sample_Barcode, 1, 12),
               gene                   = m$Hugo_Symbol,
               Variant_Classification = m$Variant_Classification,
               protein_change         = strip_p(m$HGVSp_Short),
               AA_position            = maf_aa_pos(m$HGVSp_Short, m$Protein_position),
               genomic_id             = paste(m$Chromosome, m$Start_Position, m$Reference_Allele,
                                              m$Tumor_Seq_Allele2, sep = ":"),
               stringsAsFactors       = FALSE)
  }))
  rm(tcga_mafs)
  
  # Patients profiled (whole exome, so every patient counts for every gene)
  tcga_patients <- unique(tcga_long[, c("study", "cohort", "patient_id")])
  tcga_den      <- merge(tcga_patients, data.frame(gene = genes_of_interest))
  tcga_den_n    <- count_profiled(tcga_den)
  
  # Protein-altering mutations
  tcga_records <- dedup_records(tcga_long[tcga_long$gene %in% genes_of_interest &
                                            tcga_long$Variant_Classification %in% nonsyn, record_cols])
  tcga_records$in_propeller <- in_propeller(tcga_records$gene, tcga_records$AA_position)
  tcga_prop_records <- tcga_records[tcga_records$in_propeller, ]
}

{#### TCGA Mutational Frequency and Breakdown ####
  tcga_freq          <- freq_both(tcga_records, tcga_den_n)
  tcga_class_summary <- summarise_classes(tcga_records, tcga_den_n)
  
  plot_frequency_set(tcga_records, tcga_den_n,
                     title = "Somatic Mutations Across TCGA Pan-Cancer Cohorts",
                     xlab  = "TCGA Cohort", ylab = "Mutation Frequency (%)")
  
  tcga_breakdown_plots <- plot_breakdown_set(tcga_records, tcga_den_n,
                                             xlab = "TCGA Cohort", ylab = "Mutations per 100 Patients")
  print(tcga_breakdown_plots$WDR5 / tcga_breakdown_plots$RBBP5 / tcga_breakdown_plots$WDR82)
}

{#### TCGA Mutational Frequency and Breakdown - Propeller Region ####
  tcga_prop_freq          <- freq_both(tcga_prop_records, tcga_den_n)
  tcga_prop_class_summary <- summarise_classes(tcga_prop_records, tcga_den_n)
  
  plot_frequency_set(tcga_prop_records, tcga_den_n,
                     title = "Somatic Mutations Across TCGA Pan-Cancer Cohorts",
                     xlab  = "TCGA Cohort", ylab = "Mutation Frequency Across the β-Propeller (%)",
                     mutated_only = TRUE)
  
  plot_breakdown_set(tcga_prop_records, tcga_den_n,
                     xlab = "TCGA Cohort", ylab = "β-Propeller Mutations per 100 Patients")
}


# cBioPortal Mutational Analysis ---------------------
{#### Study Selection ####
  # Screened studies, their samples and mutations, and their gene panels
  screen_dir    <- file.path(data_dir, "cbioportal_screen")
  screen        <- readRDS(file.path(screen_dir, "screen_cache.rds"))
  panel_file    <- file.path(screen_dir, "panel_cache.rds")
  screen_panels <- if (file.exists(panel_file)) readRDS(panel_file) else list()
  selection     <- read.csv(file.path(screen_dir, "cbioportal_study_screen.csv"), stringsAsFactors = FALSE)
  
  # Marking a study as excluded, keeping the first reason given
  exclude <- function(selection, rows, reason) {
    selection$reason[rows & selection$reason == ""] <- reason
    selection
  }
  
  # Studies in cBioPortal/datahub at the cutoff date
  github <- function(path, query = list()) {
    r <- GET(paste0("https://api.github.com/repos/cBioPortal/datahub", path), query = query, timeout(120))
    stop_for_status(r)
    fromJSON(content(r, "text", encoding = "UTF-8"))
  }
  datahub_sha     <- github("/commits", list(until = paste0(cutoff, "T23:59:59Z"), per_page = 1))$sha[1]
  datahub_root    <- github(paste0("/git/trees/", datahub_sha))$tree
  datahub_public  <- github(paste0("/git/trees/", datahub_root$sha[datahub_root$path == "public"]))$tree
  datahub_studies <- datahub_public$path[datahub_public$type == "tree"]
  
  # Studies excluded manually
  cbp_exclude <- list(
    "not patient tumours" = c(
      "pancan_pdmr_2025", "pptc_2019", "sclc_cancercell_gardner_2017",
      "msk_ch_2020", "msk_ch_2023", "msk_ch_ped_2021",
      "normal_skin_melanocytes_2024", "normal_skin_keratinocytes_2024", "normal_skin_fibroblast_2024"),
    "includes benign, borderline or premalignant lesions" = c(
      "schw_ctf_synodos_2025", "nst_nfosi_ntap", "nfib_ctf_biobank_2025", "crc_hta11_htan_2021",
      "liad_inserm_fr_2014", "panet_shanghai_2013", "ptad_msk_2024", "ptad_msk_2026",
      "mng_utoronto_2021", "bfn_duke_nus_2015", "past_dkfz_heidelberg_2013",
      "lgg_ctf_synodos_2025", "brca_jup_msk_2020", "histiocytosis_cobi_msk_2019", "sft_sysucc_2023"),
    "older or duplicate release of a retained study" = c(
      "difg_glass_2019", "mel_iatlas_liu_2019", "mel_iatlas_hugo_ucla_2016", "ccrcc_iatlas_choueiri_2016",
      "aml_ohsu_2018", "prad_su2c_2015", "nsclc_mskcc_2015", "skcm_broad_dfarber"),
    "mixed cancer types" = c(
      "pancan_pcawg_2020", "pediatric_dkfz_2017", "metastatic_solid_tumors_mich_2017", "pog570_bcgsc_2020",
      "pancan_mappyacts_2022", "mixed_pipseq_2017", "pancan_pdx_uthsa_2023", "pancan_hcmi_2025", "pan_pdo_wcm_2026",
      "pan_origimed_2020", "msk_impact_2017", "msk_impact_50k_2026", "msk_met_2021", "msk_chord_2024",
      "msk_access_2021", "msk_ctdna_vte_2024", "tmb_mskcc_2018", "summit_2018", "ntrk_msk_2019",
      "cfdna_msk_2019", "csf_msk_2024", "heme_msk_impact_2022", "makeanimpact_ccr_2023", "mycf_msk_2026",
      "braf_msk_archer_2024", "braf_msk_impact_2024", "mixed_cfdna_msk_2020", "mixed_impact_subset_2022",
      "mixed_kunga_msk_2022", "mixed_msk_tcga_2021", "mixed_selpercatinib_2020",
      "pancan_mimsi_msk_2024", "pancan_ped_mai_msk_2025", "sarcoma_dfci_genie_2026", "ucec_msk_2024"),
    "patients included in a larger retained study" = c(
      "cll_broad_2015", "lcll_broad_2013", "cll_iuopa_2015", "cllsll_icgc_2011", "mbl_icgc", "mbl_broad_2012",
      "lgg_ucsf_2014", "paad_icgc", "chol_nccs_2013", "chol_nus_2012"),
    "meta-analysis re-using other cohorts" = c("prad_p1000", "mixed_allen_2018", "acc_2019", "cscc_ucsf_2021"))
  
  # Applying the exclusions
  selection$reason <- ""
  selection <- exclude(selection, selection$not_patients, "cell lines, xenografts or organoids")
  selection <- exclude(selection, !selection$meets_rule, "fewer than 5 patients sequenced for these genes")
  selection <- exclude(selection, is.na(selection$pmid) | trimws(selection$pmid) == "", "no PubMed ID")
  selection <- exclude(selection, !selection$studyId %in% datahub_studies, paste("not public on", cutoff))
  for (r in names(cbp_exclude)) selection <- exclude(selection, selection$studyId %in% cbp_exclude[[r]], r)
}

{#### Patient Selection ####
  # Samples whose panel covers a gene (no panel = whole exome or genome)
  on_panel <- function(panel, profiled, entrez) {
    exome <- is.na(panel) | toupper(panel) %in% c("", "NA", "WES", "WXS", "WGS", "EXOME")
    has   <- vapply(panel, function(p) !is.na(p) && entrez %in% screen_panels[[p]], logical(1), USE.NAMES = FALSE)
    !(profiled %in% FALSE) & (exome | has)
  }
  
  # Samples of each study, marking TCGA patients
  cbp_samples <- lapply(setNames(nm = selection$studyId[selection$reason == ""]), function(s) {
    d <- screen[[s]]$samples
    for (g in genes_of_interest) d[[g]] <- on_panel(d$panel, d$profiled, entrez_ids[[g]])
    d$study  <- s
    d$reason <- ifelse(grepl("^TCGA-", d$patientId) | grepl("^TCGA-", d$sampleId) |
                         substr(d$patientId, 1, 12) %in% tcga_patients$patient_id, "TCGA patient", "kept")
    d
  })
  
  # Patients listed in a study at the cutoff date
  datahub_patients <- function(study) {
    for (host in c("https://media.githubusercontent.com/media", "https://raw.githubusercontent.com")) {
      r <- GET(sprintf("%s/cBioPortal/datahub/%s/public/%s/data_clinical_sample.txt", host, datahub_sha, study), timeout(120))
      if (!http_error(r)) break
    }
    lines <- strsplit(content(r, "text", encoding = "UTF-8"), "\r?\n")[[1]]
    lines <- strsplit(lines[!grepl("^#", lines) & nzchar(lines)], "\t")
    col   <- match("PATIENT_ID", lines[[1]])
    if (is.na(col) || length(lines) < 2) stop("unreadable file")
    unique(vapply(lines[-1], `[`, "", col))
  }
  
  # Marking patients added after the cutoff date
  for (s in names(cbp_samples)) {
    listed <- tryCatch(datahub_patients(s), error = function(e) NULL)
    late   <- !cbp_samples[[s]]$patientId %in% listed
    if (all(late)) {
      warning(s, ": no matching patient list at the cutoff date, all patients kept")
      next
    }
    cbp_samples[[s]]$reason[late & cbp_samples[[s]]$reason == "kept"] <- "added after the cutoff date"
  }
}

{#### Exome Confirmation ####
  # Large genes left out of targeted panels but mutated in any exome cohort
  probe_genes <- c(TTN = 7273, MUC16 = 94025, OBSCN = 84033, DNAH5 = 1767, DNAH9 = 1770, DNAH11 = 8701, USH2A = 7399,
                   FLG = 2312, HMCN1 = 83872, RYR2 = 6262, RYR3 = 6263, XIRP2 = 129446, NEB = 4703, CSMD1 = 64478,
                   AHNAK2 = 113146)
  
  profiles <- cbp_get("/molecular-profiles", list(projection = "SUMMARY", pageSize = "100000"))
  profiles <- profiles[profiles$molecularAlterationType == "MUTATION_EXTENDED", ]
  
  # Samples mutated in a large gene
  probe_samples <- function(study) {
    m <- cbp_post(paste0("/molecular-profiles/", profiles$molecularProfileId[match(study, profiles$studyId)],
                         "/mutations/fetch?projection=SUMMARY&pageSize=1000000"),
                  list(sampleListId = screen[[study]]$list_used, entrezGeneIds = unname(probe_genes)))
    if (is.data.frame(m)) unique(as.character(m$sampleId)) else character(0)
  }
  
  # Removing small studies and studies not confirmed as exome or genome sequencing
  selection$pct_patients_with_large_gene_mutation <- NA_real_
  for (s in names(cbp_samples)) {
    d <- cbp_samples[[s]]
    d <- d[d$reason == "kept" & rowSums(d[genes_of_interest]) > 0, ]
    n_patients <- length(unique(d$patientId))
    n_probe    <- length(unique(d$patientId[d$sampleId %in% probe_samples(s)]))
    row <- selection$studyId == s
    if (n_patients > 0) selection$pct_patients_with_large_gene_mutation[row] <- round(100 * n_probe / n_patients, 1)
    
    if (n_patients < min_cohort_patients) {
      selection <- exclude(selection, row, "fewer than 5 patients after removing TCGA")
    } else if (n_probe == 0 || n_probe / n_patients < min_probe_frac) {
      selection <- exclude(selection, row, "not confirmed as exome/genome sequencing")
    }
  }
  cbp_samples <- cbp_samples[selection$studyId[selection$reason == ""]]
}

{#### Patient Overlap Between Studies ####
  count_kept <- function(samples) vapply(samples, function(d) length(unique(d$patientId[d$reason == "kept"])), integer(1))
  
  # Removing the study name from patient IDs (sclc_ucologne_2015_S00947 -> S00947)
  bare_id <- function(id, study) {
    id <- as.character(id)
    ifelse(startsWith(tolower(id), paste0(tolower(study), "_")), substring(id, nchar(study) + 2), id)
  }
  
  # Keeping each patient in their largest study (generic IDs such as P1 are not compared)
  seen <- character(0)
  for (s in names(sort(count_kept(cbp_samples), decreasing = TRUE))) {
    d        <- cbp_samples[[s]]
    id       <- bare_id(d$patientId, s)
    specific <- !grepl("^[A-Za-z]{0,3}[-_. ]?[0-9]{1,4}$", id)
    d$reason[d$reason == "kept" & specific & id %in% seen] <- "patient already in a larger study"
    seen <- c(seen, unique(id[d$reason == "kept" & specific]))
    cbp_samples[[s]] <- d
  }
  
  # Removing studies left with too few patients
  n_kept      <- count_kept(cbp_samples)
  selection   <- exclude(selection, selection$studyId %in% names(n_kept)[n_kept < min_cohort_patients],
                         "patients included in a larger retained study")
  cbp_samples <- cbp_samples[n_kept >= min_cohort_patients]
  
  # Final studies and samples
  selection$included <- selection$reason == ""
  selection$n_patients_included <- 0L
  selection$n_patients_included[match(names(cbp_samples), selection$studyId)] <- n_kept[names(cbp_samples)]
  
  cbp_screened <- do.call(rbind, unname(cbp_samples))
  cbp_profiled <- cbp_screened[cbp_screened$reason == "kept", ]
}

{#### cBioPortal Mutation Records ####
  # cBioPortal mutation types as TCGA variant classifications
  norm_vc <- function(x) {
    y   <- gsub("[ _-]+", "_", trimws(as.character(x)))
    is  <- function(pattern) grepl(pattern, y, ignore.case = TRUE)
    out <- as.character(x)
    out[is("^missense")]                                         <- "Missense_Mutation"
    out[is("^(nonsense|stop_?gain)")]                            <- "Nonsense_Mutation"
    out[is("^(nonstop|stop_?lost)")]                             <- "Nonstop_Mutation"
    out[is("^(translation_start|start_?lost)")]                  <- "Translation_Start_Site"
    out[is("^frame_?shift")]                                     <- "Frame_Shift_Del"
    out[is("^frame_?shift.*ins")]                                <- "Frame_Shift_Ins"
    out[is("^in_?frame")]                                        <- "In_Frame_Del"
    out[is("^in_?frame.*ins")]                                   <- "In_Frame_Ins"
    out[is("^(splice_site|splice)$|^splice_(acceptor|donor)")]   <- "Splice_Site"
    out[is("^(silent|synonymous)")]                              <- "Silent"
    out
  }
  
  # Patients profiled for each gene
  cbp_cov <- do.call(rbind, lapply(genes_of_interest, function(g) data.frame(
    study = cbp_profiled$study, sample_id = cbp_profiled$sampleId, patient_id = cbp_profiled$patientId, gene = g,
    stringsAsFactors = FALSE)[cbp_profiled[[g]], ]))
  cbp_den <- unique(cbp_cov[!is.na(cbp_cov$patient_id), c("study", "patient_id", "gene")])
  cbp_den$cohort <- cbp_den$study
  cbp_den_n      <- count_profiled(cbp_den)
  
  # Mutations of every included study
  cbp_long <- do.call(rbind, lapply(names(cbp_samples), function(s) {
    m <- screen[[s]]$mutations
    if (is.null(m) || !nrow(m)) return(NULL)
    
    # Residue from the protein change, falling back on proteinPosStart
    protein_change <- strip_p(col_or_na(m, "proteinChange"))
    fallback <- suppressWarnings(as.integer(col_or_na(m, "proteinPosStart")))
    fallback[!is.na(fallback) & fallback < 1] <- NA
    from_aa  <- grepl("^[A-Z*][0-9]+", protein_change, perl = TRUE)
    
    data.frame(source                 = "CBIO",
               study                  = s,
               cohort                 = s,
               sample_id              = m$sampleId,
               patient_id             = m$patientId,
               gene                   = names(entrez_ids)[match(m$entrezGeneId, entrez_ids)],
               Variant_Classification = norm_vc(col_or_na(m, "mutationType")),
               protein_change         = protein_change,
               AA_position            = ifelse(from_aa, aa_pos(protein_change), fallback),
               genomic_id             = paste(col_or_na(m, "chr"), col_or_na(m, "startPosition"),
                                              col_or_na(m, "referenceAllele"), col_or_na(m, "variantAllele"), sep = ":"),
               stringsAsFactors       = FALSE)
  }))
  
  # Protein-altering mutations in profiled samples
  cbp_long <- cbp_long[key(cbp_long$study, cbp_long$sample_id, cbp_long$gene) %in%
                         key(cbp_cov$study, cbp_cov$sample_id, cbp_cov$gene) &
                         cbp_long$Variant_Classification %in% nonsyn, ]
  cbp_records <- dedup_records(cbp_long)
  cbp_records$in_propeller <- in_propeller(cbp_records$gene, cbp_records$AA_position)
}

{#### cBioPortal Mutational Frequency and Breakdown ####
  cbp_freq          <- flag_top_cohorts(freq_both(cbp_records, cbp_den_n), cbp_records, cbp_den_n)
  cbp_class_summary <- summarise_classes(cbp_records, cbp_den_n)
  
  plot_top_cohorts(cbp_records, cbp_den_n, title = "Top cBioPortal Cohorts",
                   xlab = "Pan-Cancer Cohort", ylab = "Mutation Frequency (%)", label_fun = cbp_cohort_label)
  
  cbp_breakdown_plots <- plot_breakdown_set(cbp_records, cbp_den_n, xlab = "Pan-Cancer Cohort",
                                            ylab = "Mutations per 100 Patients",
                                            label_fun = cbp_cohort_label, top_only = TRUE)
  print(cbp_breakdown_plots$WDR5 / cbp_breakdown_plots$RBBP5 / cbp_breakdown_plots$WDR82)
  
}

# TCGA + cBioPortal Mutational Analysis ---------------------
{#### Combined Mutation Records ####
  comb_tcga <- transform(tcga_records, cohort = tcga_label(study))
  comb_cbp  <- transform(cbp_records, cohort = cbp_cohort_label(study))
  comb_records <- dedup_records(rbind(comb_tcga, comb_cbp))
  comb_prop_records <- comb_records[comb_records$in_propeller, ]
  
  # Patients profiled for each gene
  den_cols <- c("source", "study", "cohort", "patient_id", "gene")
  comb_den <- rbind(transform(tcga_den, source = "TCGA", cohort = tcga_label(study))[, den_cols],
                    transform(cbp_den, source = "CBIO", cohort = cbp_cohort_label(study))[, den_cols])
  comb_den_n <- count_profiled(comb_den)
}

{#### Combined Mutational Frequency and Breakdown - Propeller Region ####
  comb_freq <- flag_top_cohorts(freq_both(comb_prop_records, comb_den_n), comb_prop_records, comb_den_n)
  comb_class_summary <- summarise_classes(comb_prop_records, comb_den_n)
  
  plot_top_cohorts(comb_prop_records, comb_den_n, title = "Top 10 Cohorts by β-Propeller Mutation Frequency",
                   xlab = "Cancer Cohort", ylab = "Patients with a β-Propeller Mutation (%)")
  
  # Mutations per 100 patients
  plot_breakdown_set(comb_prop_records, comb_den_n, xlab = "Cancer Cohort",
                     ylab = "β-Propeller Mutations per 100 Patients", top_only = TRUE)
  
  # Percentage of patients
  plot_breakdown_set(comb_prop_records, comb_den_n, xlab = "Cancer Cohort",
                     ylab = "Patients with a β-Propeller Mutation (%)", top_only = TRUE, by_patient = TRUE)
}

# Enrichment at Conserved Residues ---------------------
{#### Enrichment Functions ####
  # Exact binomial test; rate ratio = mutations per conserved residue / mutations per other residue
  enrichment_binomial <- function(x, n, k, total) {
    odds <- function(p) p / (1 - p)
    test <- binom.test(x, n, k / total)
    ratio <- odds(c(x / n, test$conf.int)) / odds(k / total)
    data.frame(rate_ratio = ratio[1], rr_low = ratio[2], rr_high = ratio[3], p = test$p.value)
  }
  
  # Fisher's exact test, counting each mutated residue once; rate ratio = odds ratio
  enrichment_fisher <- function(x, n, k, total) {
    test <- fisher.test(matrix(c(x, n - x, k - x, (total - k) - (n - x)), 2))
    data.frame(rate_ratio = unname(test$estimate), rr_low = test$conf.int[1], rr_high = test$conf.int[2], p = test$p.value)
  }
  
  # Missense mutations at conserved residues compared with the share of conserved residues
  run_enrichment <- function(analysis, region = "propeller", definition = consurf_cutoff, unit = "patients") {
    out <- do.call(rbind, lapply(genes_of_interest, function(g) {
      # Residues scored by ConSurf
      cs <- consurf[[g]][consurf[[g]]$scored, ]
      if (region == "propeller") cs <- cs[in_propeller(g, cs$position_full), ]
      conserved <- cs$position_full[if (definition == "identity50") cs$conserved_identity else cs$grade >= definition]
      
      # Missense mutations at those residues
      pos <- comb_records$AA_position[comb_records$gene == g & comb_records$Variant_Classification == "Missense_Mutation"]
      pos <- pos[pos %in% cs$position_full]
      if (unit == "positions") pos <- unique(pos)
      
      x     <- sum(pos %in% conserved)
      n     <- length(pos)
      k     <- length(conserved)
      total <- nrow(cs)
      test  <- if (unit == "positions") enrichment_fisher(x, n, k, total) else enrichment_binomial(x, n, k, total)
      
      data.frame(analysis = analysis, gene = g, region = region, definition = as.character(definition), unit = unit,
                 conserved_residues = k, scored_residues = total, conserved_mutations = x, total_mutations = n,
                 observed_pct = 100 * x / n, expected_pct = 100 * k / total, fold = (x / n) / (k / total),
                 test, stringsAsFactors = FALSE)
    }))
    out$q <- p.adjust(out$p, "BH")
    out
  }
}

{#### Enrichment Tests ####
  conserved_enrichment <- rbind(
    run_enrichment("Main: propeller, grade >= 8"),
    run_enrichment("Full protein, grade >= 8", region = "protein"),
    run_enrichment("Propeller, grade 9", definition = 9),
    run_enrichment("Propeller, grade >= 7", definition = 7),
    run_enrichment("Propeller, original rule (top residue >= 50%)", definition = "identity50"),
    run_enrichment("Propeller, grade >= 8, each residue once (odds ratio)", unit = "positions"))
  
  # Rounding
  cols <- c("observed_pct", "expected_pct", "fold", "rate_ratio", "rr_low", "rr_high")
  conserved_enrichment[cols] <- lapply(conserved_enrichment[cols], round, 2)
  conserved_enrichment[c("p", "q")] <- lapply(conserved_enrichment[c("p", "q")], signif, 3)
}