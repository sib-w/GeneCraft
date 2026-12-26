# =============================================================================
# optimize_sequence.R
# =============================================================================

optimize_sequence <- function(inp_seq,
                              organism,
                              site_seqs = character(0),
                              desired_CAI = 0.80,
                              desired_GC = NULL,
                              mode = c("best", "weighted"),
                              seed = NULL,
                              org_table = org_list){
  mode <- match.arg(mode)
  if (!is.null(seed)) set.seed(seed)
  if (!is.null(desired_GC) && desired_GC > 1) desired_GC <- desired_GC / 100  # allow both 55 and 0.55
  sequence <- toupper(gsub("\\s+", "", inp_seq))
  

  organism <- unique(as.character(organism))
  if (length(organism) == 0 || any(is.na(organism))) {
    stop("Please supply at least one organism name.")
  }
  if (is.null(org_table)) stop("Organism table (org_list) is not available.")
  
  idx <- match(organism, org_table$organism_name)
  if (anyNA(idx)) {
    stop("No matching organism found in org_list$organism_name for: ",
         paste0("'", organism[is.na(idx)], "'", collapse = ", "))
  }
  
  results <- lapply(idx, function(i) {
    optimize_for_organism(
      sequence       = sequence,
      taxid          = org_table$taxid[i],
      organism_label = org_table$organism_label[i],
      site_seqs      = site_seqs,
      desired_CAI    = desired_CAI,
      desired_GC     = desired_GC,
      mode           = mode
    )
  })
  names(results) <- organism
  
  if (length(results) == 1) results[[1]] else results
}



# Core optimizer 

optimize_for_organism <- function(sequence, taxid, organism_label, site_seqs,
                                  desired_CAI, desired_GC, mode) {
  
  codon_table   <- kazusa_get_codon_table(taxid)
  codon_weights <- build_codon_weights(codon_table)
  
  get_weight <- function(codon) codon_weights$weight[match(codon, codon_weights$codon)]
  
  gc_fraction <- function(codon_vec) {
    vapply(strsplit(codon_vec, ""), function(b) mean(b %in% c("G", "C")), numeric(1))
  }
  
  get_synonymous_choice <- function(codon) {
    aa <- codon_weights$amino_acid[match(codon, codon_weights$codon)]
    opts <- codon_weights[codon_weights$amino_acid == aa, ]
    
    if (!is.null(desired_GC)) {
      gc_fit <- exp(-abs(gc_fraction(opts$codon) - desired_GC) / 0.5)
      opts$score <- opts$weight * gc_fit
    } else {
      opts$score <- opts$weight
    }
    opts$score[is.na(opts$score)] <- 0  # treat missing Kazusa frequency data as zero adaptiveness
    
    if (all(opts$score <= 0)) return(codon)  # no informative alternative - leave codon unchanged
    
    if (mode == "best") {
      opts$codon[which.max(opts$score)]
    } else {
      sample(opts$codon, 1, prob = opts$score)
    }
  }
  
  calc_CAI <- function(codon_vec) {
    w <- get_weight(codon_vec)
    w[is.na(w)] <- 1e-6
    w <- pmax(w, 1e-6)
    exp(mean(log(w)))
  }
  
  calc_GC <- function(seq) {
    b <- strsplit(seq, "")[[1]]
    mean(b %in% c("G", "C")) * 100
  }
  
  
  # Set aside a trailing stop codon (server.R guarantees one is present; this
  # just keeps the function safe if it is ever called without one).
  last_codon <- substr(sequence, nchar(sequence) - 2, nchar(sequence))
  has_stop   <- last_codon %in% c("TAA", "TAG", "TGA")
  if (has_stop) {
    body_seq   <- substr(sequence, 1, nchar(sequence) - 3)
    stop_codon <- last_codon
  } else {
    body_seq   <- sequence
    stop_codon <- ""
  }
  
  
  # Locate protected restriction-site blocks
  found  <- find_protected_blocks(body_seq, site_seqs)
  blocks <- found$blocks
  
  codon_start_pos <- seq(1, nchar(body_seq), 3)
  is_protected <- vapply(codon_start_pos, function(p) {
    any(p >= blocks$block_start & p <= blocks$block_end)
  }, logical(1))
  changeable_idx <- which(!is_protected)
  
  codons <- substring(body_seq, codon_start_pos, codon_start_pos + 2)
  
  
  # Initial statistics
  input_CAI <- calc_CAI(codons)
  input_GC  <- calc_GC(sequence)
  current_CAI <- input_CAI
  
  
  # Greedy optimization toward desired_CAI, worst-adapted codons first,
  # skipping any codon inside a protected restriction site
  n_changed <- 0
  repeat {
    if (current_CAI >= desired_CAI) break
    if (length(changeable_idx) == 0) break
    
    weights_now <- get_weight(codons[changeable_idx])
    order_local <- changeable_idx[order(weights_now)]  # worst-adapted first
    
    improved <- FALSE
    
    for (i in order_local) {
      old_codon <- codons[i]
      new_codon <- get_synonymous_choice(old_codon)
      if (new_codon == old_codon) next
      
      codons[i] <- new_codon
      new_CAI <- calc_CAI(codons)
      
      if (new_CAI > current_CAI) {
        current_CAI <- new_CAI
        n_changed <- n_changed + 1
        improved <- TRUE
        break
      } else {
        codons[i] <- old_codon
      }
    }
    
    if (!improved) break
  }
  
  if (current_CAI < desired_CAI) {
    warning(sprintf(
      "[%s] Reached CAI = %.3f, could not get to the requested %.3f (no further beneficial, unprotected swaps available).",
      organism_label, current_CAI, desired_CAI
    ))
  }
  
  optimized_sequence <- paste0(paste(codons, collapse = ""), stop_codon)
  
  # protein sequence must be unchanged
  same_protein <- identical(
    as.character(Biostrings::translate(Biostrings::DNAString(optimized_sequence))),
    as.character(Biostrings::translate(Biostrings::DNAString(sequence)))
  )
  if (!same_protein) stop("Internal error: optimization changed the protein sequence - aborting.")
  
  
  # Output
  list(
    organism            = organism_label,
    taxid               = taxid,
    optimized_sequence  = optimized_sequence,
    n_codons_changed    = n_changed,
    protected_blocks    = blocks,
    input_CAI           = input_CAI,
    optimized_CAI       = current_CAI,
    input_GC            = input_GC,
    optimized_GC        = calc_GC(optimized_sequence),
    codon_weight_table  = codon_weights
  )
}