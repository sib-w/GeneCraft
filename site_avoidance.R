### RE site avoidance

re_site_library <- c(
  EcoRI   = "GAATTC",
  BamHI   = "GGATCC",
  HindIII = "AAGCTT",
  XhoI    = "CTCGAG",
  NdeI    = "CATATG",
  XbaI    = "TCTAGA",
  SalI    = "GTCGAC",
  PstI    = "CTGCAG",
  SpeI    = "ACTAGT",
  KpnI    = "GGTACC",
  SacI    = "GAGCTC",
  NcoI    = "CCATGG",
  NotI    = "GCGGCCGC",
  BglII   = "AGATCT"
)

# Find every occurrence of one RE site in a DNA sequence, both strands
find_re_sites <- function(dna_seq, site_seq) {
  s    <- Biostrings::DNAString(toupper(dna_seq))
  site <- Biostrings::DNAString(toupper(site_seq))
  
  fwd <- Biostrings::matchPattern(site, s, fixed = FALSE)
  rev <- Biostrings::matchPattern(Biostrings::reverseComplement(site), s, fixed = FALSE)
  
  data.frame(
    start  = c(BiocGenerics::start(fwd), BiocGenerics::start(rev)),
    end    = c(BiocGenerics::end(fwd),   BiocGenerics::end(rev)),
    strand = c(rep("+", length(fwd)), rep("-", length(rev)))
  )
}

# Scan a sequence against a whole library of sites; return only hits found
scan_re_library <- function(dna_seq, sites = re_site_library) {
  hits <- lapply(names(sites), function(nm) {
    df <- find_re_sites(dna_seq, sites[[nm]])
    if (nrow(df) > 0) { df$enzyme <- nm; df$site <- sites[[nm]] }
    df
  })
  hits <- hits[sapply(hits, nrow) > 0]
  if (length(hits) == 0) return(data.frame())
  do.call(rbind, hits)
}


# Finds protected blocks to avoid during optimization

find_protected_blocks <- function(dna_seq, site_seqs) {
  all_hits <- do.call(rbind, lapply(site_seqs, function(s) {
    h <- find_re_sites(dna_seq, s)
    if (nrow(h) > 0) h$site <- s
    h
  }))
  
  if (is.null(all_hits) || nrow(all_hits) == 0) {
    return(list(blocks = data.frame(block_start = integer(0), block_end = integer(0)),
                hits = all_hits))
  }
  
  # expand each hit outward to whole-codon boundaries
  # (1-based; codon k covers positions (3k-2):(3k))
  block_start <- (ceiling(all_hits$start / 3) - 1) * 3 + 1
  block_end   <- (floor((all_hits$end - 1) / 3) + 1) * 3
  
  blocks <- data.frame(block_start, block_end)
  blocks <- blocks[order(blocks$block_start), , drop = FALSE]
  
  # merge overlapping/adjacent blocks into single protected stretches
  merged <- blocks[1, , drop = FALSE]
  if (nrow(blocks) > 1) {
    for (i in 2:nrow(blocks)) {
      last <- nrow(merged)
      if (blocks$block_start[i] <= merged$block_end[last] + 1) {
        merged$block_end[last] <- max(merged$block_end[last], blocks$block_end[i])
      } else {
        merged <- rbind(merged, blocks[i, ])
      }
    }
  }
  rownames(merged) <- NULL
  list(blocks = merged, hits = all_hits)
}

