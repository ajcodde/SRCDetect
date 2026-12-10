library(dplyr)
library(tidyr)
library(purrr)
library(torch)
library(SCRuB)

load("scrub_inputs.RData")

scrub_runs <- lapply(robot_plates, function(plate_name) {
  sub_df      <- wtw_raw %>% filter(md_DNA_PCR == plate_name)
  well_ids    <- toupper(trimws(sub_df$md_wellID))
  clean_wells <- sub("^([A-P])0*([1-9][0-9]*)$", "\\1\\2", well_ids)
  
  count_mat <- as.matrix(sub_df[, taxon_cols, drop = FALSE])
  storage.mode(count_mat) <- "numeric"
  count_mat[is.na(count_mat)] <- 0
  rownames(count_mat) <- sub_df$sampleID
  
  scrub_meta <- data.frame(
    is_control  = sub_df$md_type == "1_ntc",
    sample_type = sub_df$md_type,
    sample_well = clean_wells,
    row.names   = sub_df$sampleID,
    stringsAsFactors = FALSE
  )
  
  non_empty     <- rowSums(count_mat) > 0
  count_mat_ne  <- count_mat[non_empty, , drop = FALSE]
  scrub_meta_ne <- scrub_meta[non_empty, , drop = FALSE]
  
  scr_out <- SCRuB::SCRuB(
    count_mat_ne,
    scrub_meta_ne,
    dist_threshold = 1.5
  )
  
  decontam <- scr_out$decontaminated_samples
  
  # Evaluate across BOTH 2_sink and 1_ntc wells to match robot_runs
  eval_df <- sub_df %>%
    mutate(wellID = well_ids) %>%
    filter(md_type %in% c("2_sink", "1_ntc"))
  
  eval_spiked <- intersect(spiked_taxa, colnames(count_mat))
  
  expand_grid(taxon_id = eval_spiked, sampleID = eval_df$sampleID) %>%
    left_join(eval_df %>% select(sampleID, wellID, md_type), by = "sampleID") %>%
    rowwise() %>%
    mutate(
      plate         = plate_name,
      obs_reads     = count_mat[sampleID, taxon_id],
      clean_reads   = if (sampleID %in% rownames(decontam)) decontam[sampleID, taxon_id] else 0,
      removed_reads = obs_reads - clean_reads,
      frac_removed  = ifelse(obs_reads > 0, removed_reads / obs_reads, 0)
    ) %>%
    ungroup()
})

scrub_eval_df <- bind_rows(scrub_runs)
save(scrub_runs, scrub_eval_df, file = "scrub_outputs.RData")
print("Updated scrub_outputs.RData successfully!")