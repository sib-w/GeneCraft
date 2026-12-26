# =============================================================================
# PCA / Overlapping Assembly Primer Design Function
# =============================================================================

#  NN thermodynamics (SantaLucia 1998) 

NN_PARAMS <- list(
  AA = c(dH = -7.9,  dS = -22.2),
  AT = c(dH = -7.2,  dS = -20.4),
  TA = c(dH = -7.2,  dS = -21.3),
  CA = c(dH = -8.5,  dS = -22.7),
  GT = c(dH = -8.4,  dS = -22.4),
  CT = c(dH = -7.8,  dS = -21.0),
  GA = c(dH = -8.2,  dS = -22.2),
  CG = c(dH = -10.6, dS = -27.2),
  GC = c(dH = -9.8,  dS = -24.4),
  GG = c(dH = -8.0,  dS = -19.9)
)
INIT_AT <- c(dH =  2.3, dS =  4.1)
INIT_GC <- c(dH =  0.1, dS = -2.8)

strrev <- function(s) paste(rev(strsplit(s, "")[[1]]), collapse = "")

reverse_complement <- function(seq) {
  strrev(chartr("ACGT", "TGCA", toupper(seq)))
}

gc_pct <- function(seq) {
  seq <- toupper(seq)
  round(nchar(gsub("[^GC]", "", seq)) / nchar(seq) * 100, 1)
}

# =============================================================================
# openPrimeR-derived QC metrics
#   Source: mattheiter/openPrimeR (https://github.com/mattheiter/openPrimeR)
# =============================================================================



gc_clamp <- function(seq, window = 5) {
  seq <- toupper(seq)
  n   <- nchar(seq)
  k   <- min(window, n)
  tail_bases <- strsplit(substr(seq, n - k + 1, n), "")[[1]]
  if (!tail_bases[k] %in% c("G", "C")) return(0L)
  run <- 0L
  for (i in k:1) {
    if (tail_bases[i] %in% c("G", "C")) run <- run + 1L else break
  }
  run
}

#' GC ratio
#' Fraction (0-1) of G/C bases across the full primer (mirrors
#' compute.gc.ratio() in openPrimeR's R/con_gc_ratio.R).
gc_ratio <- function(seq) {
  seq <- toupper(seq)
  nchar(gsub("[^GC]", "", seq)) / nchar(seq)
}

# Self-complementarity

self_complementarity <- function(seq, Na_mM = 50) {
  s  <- toupper(seq)
  n  <- nchar(s)
  rc <- reverse_complement(s)
  
  best_score <- 0L; best_run <- 0L; best_run_seq <- ""
  for (shift in -(n - 1):(n - 1)) {
    s_start <- max(1, 1 - shift); s_end <- min(n, n - shift)
    if (s_start > s_end) next
    run <- 0L; maxrun <- 0L; matches <- 0L
    run_start <- s_start; best_local_start <- s_start
    for (i in s_start:s_end) {
      j <- i + shift
      if (substr(s, i, i) == substr(rc, j, j)) {
        if (run == 0L) run_start <- i
        run <- run + 1L; matches <- matches + 1L
        if (run > maxrun) { maxrun <- run; best_local_start <- run_start }
      } else run <- 0L
    }
    if (matches > best_score) best_score <- matches
    if (maxrun > best_run) { best_run <- maxrun; best_run_seq <- substr(s, best_local_start, best_local_start + maxrun - 1) }
  }
  
  # Approximate dG of the longest complementary run using NN stacking params
  dG <- 0
  if (best_run >= 2) {
    for (i in seq_len(nchar(best_run_seq) - 1)) {
      d <- substr(best_run_seq, i, i + 1)
      if (!d %in% names(NN_PARAMS)) d <- chartr("ACGT", "TGCA", strrev(d))
      if (d %in% names(NN_PARAMS)) {
        dH <- NN_PARAMS[[d]]["dH"]; dS <- NN_PARAMS[[d]]["dS"]
        dG <- dG + (dH - (37 + 273.15) * dS / 1000)
      }
    }
  }
  list(max_run = best_run, score = best_score, dG = round(as.numeric(dG), 2))
}

calc_tm_nn <- function(seq, Na_mM = 50, primer_nM = 250) {
  seq <- toupper(seq)
  n   <- nchar(seq)
  if (n < 4) return(NA_real_)
  R <- 1.987
  
  dH <- 0; dS <- 0
  for (i in seq_len(n - 1)) {
    d <- substr(seq, i, i + 1)
    if (!d %in% names(NN_PARAMS)) d <- chartr("ACGT", "TGCA", strrev(d))
    if (d %in% names(NN_PARAMS)) {
      dH <- dH + NN_PARAMS[[d]]["dH"]
      dS <- dS + NN_PARAMS[[d]]["dS"]
    }
  }
  for (b in c(substr(seq, 1, 1), substr(seq, n, n))) {
    if (b %in% c("G","C")) { dH <- dH + INIT_GC["dH"]; dS <- dS + INIT_GC["dS"] }
    else                   { dH <- dH + INIT_AT["dH"]; dS <- dS + INIT_AT["dS"] }
  }
  
  dH_cal <- dH * 1000
  CT     <- primer_nM * 1e-9
  Tm_K   <- dH_cal / (dS + R * log(CT / 4))
  
  gc_frac <- nchar(gsub("[^GC]", "", seq)) / n
  Tm_K_s  <- 1 / (1/Tm_K +
                    (4.29 * gc_frac - 3.95) * 1e-5 * log(Na_mM / 1000) +
                    9.40e-6 * (log(Na_mM / 1000))^2)
  round(Tm_K_s - 273.15, 1)
}

### Reverse Complement Function 
revFun <- function(x) reverse_complement(x)

### Slide a fixed-length window to minimise |Tm - target|

find_best_window <- function(seq, center, win_len, slide_window, target_tm,
                             Na_mM, primer_nM,
                             hard_min = 1, hard_max = NULL) {
  seq_len  <- nchar(seq)
  if (is.null(hard_max)) hard_max <- seq_len
  best_pos  <- center
  best_diff <- Inf
  
  for (delta in seq(-slide_window, slide_window)) {
    s <- center + delta
    e <- s + win_len - 1
    if (s < hard_min || e > hard_max) next
    tm   <- calc_tm_nn(substr(seq, s, e), Na_mM, primer_nM)
    diff <- abs(tm - target_tm)
    if (diff < best_diff) { best_diff <- diff; best_pos <- s }
  }
  end <- best_pos + win_len - 1
  list(start = best_pos, end = end,
       tm    = calc_tm_nn(substr(seq, best_pos, end), Na_mM, primer_nM),
       diff  = best_diff)
}

### Outer primer design function - works
find_best_outer <- function(seq, from_end, target_tm,
                            primer_len, slide_window, len_range = 10,
                            Na_mM, primer_nM) {
  seq_len   <- nchar(seq)
  best_seq  <- NULL
  best_tm   <- NULL
  best_diff <- Inf
  
  for (plen in seq(max(15, primer_len - len_range), primer_len + len_range)) {
    if (from_end == "start") {
      cand <- substr(seq, 1, plen)
    } else {
      cand <- substr(revFun(seq), 1, plen)
    }
    tm   <- calc_tm_nn(cand, Na_mM, primer_nM)
    if (abs(tm - target_tm) < best_diff) {
      best_diff <- abs(tm - target_tm)
      best_seq  <- cand
      best_tm   <- tm
    }
    
  }
  list(seq = best_seq, tm = best_tm, diff = best_diff)
  
}

### Inner primer design function

find_best_inner <- function(seq, target_tm, primer_len, overlap_len,
                            Na_mM, primer_nM, results = list()) {
  seq_len <- nchar(seq)
  
  # Base case: what's left is too short to need another primer + overlap search
  if (seq_len <= primer_len) {
    results[[length(results) + 1]] <- list(
      primer      = seq,
      overlap_seq = NA,
      tm          = NA
    )
    return(results)
  }
  
  # Find the best overlap window near the end of the current primer
  best_window <- find_best_window(
    seq          = seq,
    center       = primer_len,     # search near the primer's 3' end, not its midpoint
    win_len      = overlap_len,
    slide_window = 10,
    target_tm    = target_tm,
    Na_mM        = Na_mM,
    primer_nM    = primer_nM,
    hard_max     = seq_len
  )
  if (best_window$end >= seq_len) {
    results[[length(results) + 1]] <- list(
      primer      = seq,
      overlap_seq = NA,
      tm          = NA
    )
    return(results)
  }
  
  primer      <- substr(seq, 1, best_window$end)
  overlap_seq <- substr(seq, best_window$start, best_window$end)
  
  results[[length(results) + 1]] <- list(
    primer      = primer,
    overlap_seq = overlap_seq,
    tm          = best_window$tm
  )
  
  remaining_seq <- substr(seq, best_window$start, seq_len)
  
  # Base case: after slicing off this primer, nothing meaningful is left
  if (nchar(remaining_seq) <= primer_len) {
    results[[length(results) + 1]] <- list(
      primer      = remaining_seq,
      overlap_seq = NA,
      tm          = NA
    )
    return(results)
  }
  
  # Recurse on the remainder, carrying the accumulated results forward
  find_best_inner(
    seq          = remaining_seq,
    target_tm    = target_tm,
    primer_len   = primer_len,
    overlap_len  = overlap_len,
    Na_mM        = Na_mM,
    primer_nM    = primer_nM,
    results      = results
  )
}

### Main pca primer design function 

design_pca_primers <- function(sequence,
                               primer_len       = 60,
                               inner_target_tm  = 68,
                               outer_target_tm  = 68,
                               overlap_len      = 20,
                               slide_window     = 15,
                               len_range        = 10,
                               min_unique       = 15,
                               Na_mM            = 50,
                               primer_nM        = 250,
                               gc_clamp_range   = c(min = 1, max = 3),
                               gc_ratio_range   = c(min = 0.40, max = 0.60),
                               self_compl_max_run = 5) {
  
  seq     <- toupper(trimws(sequence))
  seq_len <- nchar(seq)
  
  # Validation 
  if (!grepl("^[ACGT]+$", seq))
    stop("Sequence contains non-ACGT characters.")
  if (overlap_len < 15 || overlap_len > 30)
    stop("overlap_len must be 15-30 nt.")
  if (primer_len < overlap_len + min_unique)
    stop(sprintf("primer_len (%d) must be >= overlap_len + min_unique = %d",
                 primer_len, overlap_len + min_unique))
  if (seq_len < primer_len * 2 + overlap_len)
    stop(sprintf("Sequence too short (%d nt). Need >= %d nt.",
                 seq_len, primer_len * 2 + overlap_len))
  
  unique_len <- primer_len - overlap_len
  
  # openPrimeR-style QC evaluation 
  qc_check <- function(name, primer_seq) {
    clamp <- gc_clamp(primer_seq)
    ratio <- gc_ratio(primer_seq)
    sc    <- self_complementarity(primer_seq)
    msgs  <- character(0)
    if (clamp < gc_clamp_range["min"] || clamp > gc_clamp_range["max"])
      msgs <- c(msgs, sprintf("%s: GC clamp=%d (want %d-%d 3' terminal G/C).",
                              name, clamp, gc_clamp_range["min"], gc_clamp_range["max"]))
    if (ratio < gc_ratio_range["min"] || ratio > gc_ratio_range["max"])
      msgs <- c(msgs, sprintf("%s: GC ratio=%.2f (want %.2f-%.2f).",
                              name, ratio, gc_ratio_range["min"], gc_ratio_range["max"]))
    if (sc$max_run > self_compl_max_run)
      msgs <- c(msgs, sprintf("%s: self-complementary run=%d bp (dG~%.1f kcal/mol), max allowed=%d. Possible self-dimer/hairpin.",
                              name, sc$max_run, sc$dG, self_compl_max_run))
    list(clamp = clamp, ratio = ratio, self_run = sc$max_run,
         self_score = sc$score, self_dG = sc$dG, warnings = msgs)
  }
  
  # Inner primers, via find_best_inner 
 
  inner_steps <- find_best_inner(
    seq = seq, target_tm = inner_target_tm,
    primer_len = primer_len, overlap_len = overlap_len,
    Na_mM = Na_mM, primer_nM = primer_nM
  )
  
  mark_display <- function(raw_seq, incoming_ov, outgoing_ov, is_forward) {
    len_in  <- if (!is.null(incoming_ov)) nchar(incoming_ov) else 0
    len_out <- if (!is.null(outgoing_ov)) nchar(outgoing_ov) else 0
    mid_start <- len_in + 1
    mid_end   <- nchar(raw_seq) - len_out
    middle    <- substr(raw_seq, mid_start, mid_end)
    
    if (is_forward) {
      head_part <- if (len_in  > 0) tolower(substr(raw_seq, 1, len_in)) else ""
      tail_part <- if (len_out > 0) tolower(substr(raw_seq, mid_end + 1, nchar(raw_seq))) else ""
      list(seq = raw_seq,
           display = paste0(head_part, toupper(middle), tail_part))
    } else {
      # revcomp each PURE-UPPERCASE piece separately (revFun can't handle mixed case),
      # then reassemble -- order flips: outgoing (was tail) -> now head; incoming (was head) -> now tail
      rc_out <- if (len_out > 0) revFun(outgoing_ov) else ""
      rc_mid <- revFun(middle)
      rc_in  <- if (len_in  > 0) revFun(incoming_ov) else ""
      full   <- paste0(rc_out, rc_mid, rc_in)
      list(seq = full,
           display = paste0(tolower(rc_out), toupper(rc_mid), tolower(rc_in)))
    }
  }
  
  inner_list   <- list()
  warnings_vec <- character(0)
  
  for (k in seq_along(inner_steps)) {
    step        <- inner_steps[[k]]
    is_forward  <- (k %% 2 == 1)         # odd = F (top strand), even = R (revcomp)
    incoming_ov <- if (k > 1 && !is.na(inner_steps[[k - 1]]$overlap_seq))
      inner_steps[[k - 1]]$overlap_seq else NULL
    outgoing_ov <- if (!is.na(step$overlap_seq)) step$overlap_seq else NULL
    
    built <- mark_display(step$primer, incoming_ov, outgoing_ov, is_forward)
    full_seq <- built$seq
    display  <- built$display
    
    ov_tm <- unname(step$tm)   # Tm of this oligo's OUTGOING junction (NA for the final leftover)
    if (!is.na(ov_tm) && abs(ov_tm - inner_target_tm) > 5)
      warnings_vec <- c(warnings_vec,
                        sprintf("Inner_%d: outgoing junction Tm=%.1f°C (%.1f°C from target). Try changing inner_target_tm or overlap_len.",
                                k, ov_tm, abs(ov_tm - inner_target_tm)))
    
    name <- sprintf("Inner_%d", k)
    dir  <- if (is_forward) "F" else "R"
    qc   <- qc_check(name, full_seq)
    warnings_vec <- c(warnings_vec, qc$warnings)
    
    inner_list[[length(inner_list) + 1]] <- list(
      name = name, dir = dir,
      seq = full_seq, display = display,
      len = nchar(full_seq), gc = gc_pct(full_seq), tm = ov_tm,
      gc_clamp = qc$clamp, gc_ratio = qc$ratio,
      self_run = qc$self_run, self_score = qc$self_score, self_dG = qc$self_dG
    )
  }
  
  if (length(inner_list) == 0)
    message("No inner primers generated. Returning outer primers only.")
  
  #  Outer primers, via find_best_outer
  of_best <- find_best_outer(seq, "start", outer_target_tm,
                             primer_len, slide_window = 0,   # F must start at pos 1
                             len_range, Na_mM, primer_nM)
  or_best <- find_best_outer(seq, "end", outer_target_tm,
                             primer_len, slide_window,
                             len_range, Na_mM, primer_nM)
  
  of_tm <- unname(of_best$tm); of_diff <- unname(of_best$diff)
  or_tm <- unname(or_best$tm); or_diff <- unname(or_best$diff)
  
  if (of_diff > 5)
    warnings_vec <- c(warnings_vec,
                      sprintf("Outer_F Tm=%.1f°C (%.1f°C from target %.1f°C). Sequence GC content at 5' end limits Tm adjustment.",
                              of_tm, of_diff, outer_target_tm))
  if (or_diff > 5)
    warnings_vec <- c(warnings_vec,
                      sprintf("Outer_R Tm=%.1f°C (%.1f°C from target %.1f°C). Sequence GC content at 3' end limits Tm adjustment.",
                              or_tm, or_diff, outer_target_tm))
  
  of_qc <- qc_check("Outer_F", of_best$seq)
  or_qc <- qc_check("Outer_R", or_best$seq)
  warnings_vec <- c(warnings_vec, of_qc$warnings, or_qc$warnings)
  
  outer_list <- list(
    list(name="Outer_F", dir="F",
         seq=of_best$seq, display=toupper(of_best$seq),
         len=nchar(of_best$seq), gc=gc_pct(of_best$seq), tm=of_tm,
         gc_clamp = of_qc$clamp, gc_ratio = of_qc$ratio,
         self_run = of_qc$self_run, self_score = of_qc$self_score, self_dG = of_qc$self_dG),
    list(name="Outer_R", dir="R",
         seq=or_best$seq, display=toupper(or_best$seq),
         len=nchar(or_best$seq), gc=gc_pct(or_best$seq), tm=or_tm,
         gc_clamp = or_qc$clamp, gc_ratio = or_qc$ratio,
         self_run = or_qc$self_run, self_score = or_qc$self_score, self_dG = or_qc$self_dG)
  )
  
  # Tm summary stats 
  inner_tms <- unname(sapply(inner_list, `[[`, "tm"))
  inner_tms <- inner_tms[!is.na(inner_tms)]
  outer_tms <- unname(sapply(outer_list, `[[`, "tm"))
  

  SEP <- paste0("  ", strrep("-", 112))
  
  cat("\n")
  cat("+==============================================================================================+\n")
  cat("|   PCA / Overlapping Assembly Primer Design  ·  v5 (find_best_inner chain / find_best_outer) |\n")
  cat("+==============================================================================================+\n")
  cat(sprintf("  Sequence      : %d nt  |  GC: %.1f%%\n", seq_len, gc_pct(seq)))
  cat(sprintf("  Primer length : %d nt  |  Overlap : %d nt  |  Unique per inner primer: %d nt\n",
              primer_len, overlap_len, unique_len))
  cat(sprintf("  Inner target Tm: %.1f°C  |  Outer target Tm: %.1f°C\n",
              inner_target_tm, outer_target_tm))
  cat(sprintf("  Junction slide : ±10 nt (fixed in find_best_inner)  |  Outer length sweep: ±%d nt\n",
              len_range))
  cat(sprintf("  [Na+]: %d mM  |  Primer conc: %d nM\n", Na_mM, primer_nM))
  cat(sprintf("  Tm model: Nearest-Neighbor (SantaLucia 1998)\n"))
  cat(sprintf("  QC targets (openPrimeR-style): GC clamp %d-%d nt | GC ratio %.0f-%.0f%% | max self-complementary run %d bp\n",
              gc_clamp_range["min"], gc_clamp_range["max"],
              gc_ratio_range["min"]*100, gc_ratio_range["max"]*100, self_compl_max_run))
  cat(sprintf("  Sequence key:  lowercase = overlap region(s)  |  UPPERCASE = unique region\n"))
  cat(sprintf("  Strand pattern: Inner primers alternate F/R (top/bottom strand) along the chain\n\n"))
  
  print_section <- function(title, rows) {
    cat(sprintf("  > %s\n", title))
    cat(SEP, "\n")
    cat(sprintf("  %-14s %-3s %6s %6s %8s %7s %8s   %s\n",
                "Primer", "Dir", "Len", "GC%", "Tm(°C)", "Clamp", "SelfRun",
                "Sequence  [lowercase=overlap | UPPERCASE=unique]"))
    cat(SEP, "\n")
    for (r in rows) {
      tm_str <- if (is.na(r$tm)) "   n/a " else sprintf("%7.1f°C", r$tm)
      cat(sprintf("  %-14s %-3s %6d %5.1f%% %s %7d %8d   %s\n",
                  r$name, r$dir, r$len, r$gc, tm_str, r$gc_clamp, r$self_run, r$display))
    }
    cat(SEP, "\n\n")
  }
  
  if (length(inner_list) > 0) {
    print_section("INNER (Overlapping) Primers  -  alternating F/R chain, Tm = outgoing junction", inner_list)
    if (length(inner_tms) > 0)
      cat(sprintf("  Inner Tm summary:  mean=%.1f°C  SD=%.2f°C  range=%.1f-%.1f°C\n\n",
                  mean(inner_tms), sd(inner_tms), min(inner_tms), max(inner_tms)))
  }
  
  print_section("OUTER (Traditional PCR) Primers  -  Tm calculated on full primer", outer_list)
  cat(sprintf("  Outer Tm summary:  Outer_F=%.1f°C  Outer_R=%.1f°C  diff=%.1f°C\n\n",
              outer_tms[1], outer_tms[2], abs(outer_tms[1] - outer_tms[2])))
  
  if (length(warnings_vec) > 0) {
    cat("  !  PARAMETER WARNINGS\n")
    cat("  ", strrep("-", 78), "\n", sep="")
    for (w in unique(warnings_vec)) cat("  !  ", w, "\n", sep="")
    cat("\n")
  }
  
  
  all_rows <- c(inner_list, outer_list)
  out_df <- do.call(rbind, lapply(all_rows, function(r)
    data.frame(Primer         = r$name,
               Direction      = r$dir,
               Length         = r$len,
               GC_pct         = r$gc,
               Tm_C           = r$tm,
               GC_clamp       = r$gc_clamp,
               GC_ratio       = round(r$gc_ratio, 3),
               SelfCompl_Run  = r$self_run,
               SelfCompl_Score= r$self_score,
               SelfCompl_dG   = r$self_dG,
               Sequence       = r$seq,
               Display        = r$display,
               stringsAsFactors = FALSE)))
  rownames(out_df) <- NULL
  invisible(out_df)
}

