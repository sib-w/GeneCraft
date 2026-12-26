################################################################################
# Function to create weight table through taxid and info inside Kazusa website

kazusa_get_codon_table <- function(taxid) {
  url <- sprintf(
    "https://www.kazusa.or.jp/codon/cgi-bin/showcodon.cgi?species=%s&aa=1&style=N",
    taxid
  )
  resp <- httr::GET(url, httr::timeout(20))
  httr::stop_for_status(resp)
  txt <- httr::content(resp, as = "text", encoding = "UTF-8")
  m <- stringr::str_match_all(
    txt,
    "([ATGCU]{3})\\s+([A-Z*])\\s+([0-9.]+)\\s+([0-9.]+)\\s*\\(\\s*([0-9]+)\\s*\\)"
  )[[1]]
  
  if (nrow(m) == 0) {
    stop("No codon table could be parsed - species id may be invalid, or the ",
         "page format changed. URL tried: ", url)
  }
  
  out <- data.frame(
    codon         = gsub("U", "T", m[, 2]),   # keeps in DNA alphabet
    amino_acid    = m[, 3],
    fraction      = as.numeric(m[, 4]),       # Kazusa's own RSCU-like fraction
    freq_per_1000 = as.numeric(m[, 5]),
    count         = as.integer(m[, 6]),
    stringsAsFactors = FALSE
  )
  out[!duplicated(out$codon), ]
}

# Calculates the weight of codons from the codon table 
build_codon_weights <- function(codon_table) {
  codon_table <- codon_table[codon_table$amino_acid != "*", ]  # drop stop codons
  split_tab <- split(codon_table, codon_table$amino_acid)
  
  out <- do.call(rbind, lapply(split_tab, function(df) {
    df$weight <- df$freq_per_1000 / max(df$freq_per_1000)
    df[order(-df$weight), ]
  }))
  rownames(out) <- NULL
  out
}


