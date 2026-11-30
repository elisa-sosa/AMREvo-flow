# Pure figure construction, shared by the renderer and synthetic tests.
cohort_figures <- function(rows, thresholds) {
  numeric_fields <- c("timepoint", "ont_bases", "ont_n50", "ont_mean_q", "completeness",
                      "contamination", "assembly_n50", "assembly_contigs", "illumina_survival_pct")
  for (field in numeric_fields) {
    if (!field %in% names(rows)) rows[[field]] <- rep(NA_character_, nrow(rows))
    rows[[field]] <- suppressWarnings(as.numeric(gsub(",", "", rows[[field]], fixed = TRUE)))
  }
  for (field in c("illumina_qc", "ont_qc", "assembly_qc", "assembly_qc_override", "illumina_metric_flag",
                  "species", "sequence_type", "retried_previous_failure")) {
    if (!field %in% names(rows)) rows[[field]] <- rep("", nrow(rows))
    rows[[field]][is.na(rows[[field]])] <- ""
  }
  if ("active" %in% names(rows)) rows <- rows[rows$active == "true", , drop = FALSE]
  theme_set(theme_light(base_size = 11))

  counts_plot <- function(labels, title, fill = "#4E79A7") {
    labels <- labels[!is.na(labels) & nzchar(labels)]
    if (!length(labels)) return(empty_plot(title))
    counts <- as.data.frame(table(labels), stringsAsFactors = FALSE)
    names(counts) <- c("label", "n")
    counts$label <- reorder(counts$label, counts$n)
    ggplot(counts, aes(label, n)) + geom_col(fill = fill) +
      geom_text(aes(label = n), hjust = -0.15, size = 3) + coord_flip(clip = "off") +
      scale_y_continuous(expand = expansion(mult = c(0, .15))) +
      labs(title = title, x = NULL, y = "Samples")
  }
  hist_plot <- function(field, title, cuts = numeric()) {
    values <- rows[[field]][is.finite(rows[[field]])]
    if (!length(values)) return(empty_plot(title))
    plot <- ggplot(data.frame(value = values), aes(value)) +
      geom_histogram(bins = min(30L, max(5L, length(values) %/% 5L)),
                     fill = "#4E79A7", colour = "white") +
      labs(title = title, x = NULL, y = "Samples")
    if (length(cuts)) plot <- plot + geom_vline(xintercept = cuts, colour = "#E15759", linetype = 2)
    plot
  }

  operational <- rows$status[!rows$status %in% c("COMPLETED", "NON_ECOLI_COMPLETE", "PROVISIONAL_SWEEP_COMPLETE")]
  operational <- c(operational, rep("RETRIED_PREVIOUS_FAILURE", sum(rows$retried_previous_failure == "true")))
  figures <- list(
    pipeline_status = counts_plot(rows$status, "Samples by current pipeline status"),
    availability = counts_plot(paste(rows$material, rows$availability, sep = ": "), "Approved read availability", "#499894"),
    pending_blocked_failed_retried_skipped = counts_plot(operational, "Pending, blocked, failed, retried and reused samples", "#F28E2B")
  )
  qc_status <- c(sprintf("Illumina: %s", rows$illumina_qc[nzchar(rows$illumina_qc)]),
                 sprintf("ONT: %s", rows$ont_qc[nzchar(rows$ont_qc)]),
                 sprintf("Assembly: %s", rows$assembly_qc[nzchar(rows$assembly_qc)]))
  figures$qc_distributions_failures <- wrap_plots(
    hist_plot("ont_bases", "ONT total bases", thresholds$ont_bases),
    hist_plot("ont_n50", "ONT read N50 (bp)", thresholds$ont_n50),
    hist_plot("ont_mean_q", "ONT mean Q-score", thresholds$ont_q),
    hist_plot("illumina_survival_pct", "Illumina paired survival (%)", c(90, 95)),
    counts_plot(qc_status, "QC outcomes"),
    counts_plot(rows$illumina_metric_flag, "Illumina informational flags"), ncol = 3
  ) + plot_annotation(subtitle = "Illumina survival flags are informational; facility acceptance controls eligibility")
  assembly <- rows[is.finite(rows$completeness) & is.finite(rows$contamination), , drop = FALSE]
  figures$assembly_quality <- if (nrow(assembly)) {
    ggplot(assembly, aes(completeness, contamination, colour = assembly_qc)) +
      geom_point(alpha = .7) +
      geom_vline(xintercept = c(thresholds$min_completeness, thresholds$pass_completeness), linetype = 2, colour = "grey50") +
      geom_hline(yintercept = c(thresholds$pass_contamination, thresholds$max_contamination), linetype = 2, colour = "grey50") +
      labs(title = "Hybrid assembly quality", x = "CheckM2 completeness (%)", y = "CheckM2 contamination (%)", colour = "QC")
  } else empty_plot("Hybrid assembly quality")
  figures$assembly_contiguity <- wrap_plots(hist_plot("assembly_n50", "Assembly N50 (bp)"),
                                           hist_plot("assembly_contigs", "Assembly contig count"), ncol = 2)
  figures$species_st_summary <- counts_plot(
    paste(rows$species[nzchar(rows$species)], ifelse(nzchar(rows$sequence_type[nzchar(rows$species)]),
          paste0("ST", rows$sequence_type[nzchar(rows$species)]), "ST unavailable"), sep = " | "),
    "GTDB species and Achtman sequence types", "#B07AA1")

  # Restrict ST figures to classified E. coli with hybrid QC. Reused completed
  # samples remain present because Python includes their published metrics.
  isolates <- rows[rows$material == "isolate", , drop = FALSE]
  st_rows <- isolates[isolates$species == "Escherichia coli" & isolates$availability == "BOTH" &
                       (isolates$assembly_qc %in% c("PASS", "WARN") |
                          (isolates$assembly_qc == "FAIL" & isolates$assembly_qc_override == "true")) &
                       grepl("^[0-9]+$", isolates$sequence_type), , drop = FALSE]
  st_rows$st <- sprintf("ST%s", st_rows$sequence_type)
  st_levels <- sprintf("ST%s", sort(unique(as.numeric(st_rows$sequence_type))))
  colours <- st_colours(st_levels)
  figures$figure6_hybrid_st_frequencies <- counts_plot(st_rows$st, "Figure 6. Hybrid assembly Achtman-ST frequencies", "#499894")

  patients <- sort(unique(isolates$patient_id))
  timepoints <- sort(unique(isolates$timepoint[is.finite(isolates$timepoint)]))
  if (!length(patients) || !length(timepoints)) {
    figures$figure7_longitudinal_st_composition <- empty_plot("Figure 7. Longitudinal Achtman-ST composition")
  } else {
    # Select the first ten by sample_id, then stack by ST. A caption makes
    # capping explicit; all isolates remain in the table and Figure 6.
    valid <- st_rows[is.finite(st_rows$timepoint), , drop = FALSE]
    valid <- valid %>% arrange(patient_id, timepoint, sample_id) %>%
      group_by(patient_id, timepoint) %>% slice_head(n = 10) %>% ungroup()
    counts <- valid %>% count(patient_id, timepoint, st, name = "n") %>%
      mutate(st = factor(st, levels = st_levels)) %>%
      arrange(patient_id, timepoint, st) %>% group_by(patient_id, timepoint) %>%
      mutate(ymax = cumsum(n), ymin = ymax - n) %>% ungroup()
    background <- expand_grid(patient_id = patients, timepoint = timepoints)
    background$patient_id <- factor(background$patient_id, levels = patients)
    counts$patient_id <- factor(counts$patient_id, levels = patients)
    overflow <- st_rows %>% count(patient_id, timepoint) %>% filter(n > 10)
    figures$figure7_longitudinal_st_composition <- ggplot() +
      geom_rect(data = background, aes(xmin = timepoint - .45, xmax = timepoint + .45),
                ymin = 0, ymax = 10, fill = "#F2F2F2", colour = "white", linewidth = .2) +
      geom_rect(data = counts, aes(xmin = timepoint - .45, xmax = timepoint + .45,
                                  ymin = ymin, ymax = ymax, fill = st), colour = "white", linewidth = .2) +
      geom_text(data = filter(counts, n >= 2), aes(timepoint, (ymin + ymax) / 2, label = n),
                colour = "white", fontface = "bold", size = 3) +
      facet_wrap(~patient_id, ncol = 1, drop = FALSE) +
      scale_fill_manual(values = colours, drop = FALSE, name = "Achtman ST") +
      scale_x_continuous(breaks = timepoints, labels = paste0("TP", timepoints),
                         limits = range(timepoints) + c(-.5, .5), expand = c(0, 0)) +
      scale_y_continuous(limits = c(0, 10), breaks = c(0, 5, 10), expand = c(0, 0)) +
      labs(title = "Figure 7. Longitudinal isolate sequencing: Achtman-ST composition",
           subtitle = "One row per patient; up to ten eligible hybrid isolates per timepoint",
           x = "Weeks after transplantation", y = "Sequenced isolates",
           caption = paste0("Grey: no displayed hybrid ST (does not infer sampling status). ",
                            nrow(overflow), " patient/timepoint groups capped at 10, ordered by sample_id.")) +
      theme(panel.grid = element_blank(), strip.text = element_text(face = "bold"))
  }
  attr(figures, "patients") <- length(patients)
  attr(figures, "timepoints") <- length(timepoints)
  figures
}
