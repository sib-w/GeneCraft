# =============================================================================
# multi_organism_outputs.R
#   align_seqs()     - codon-aware alignment of input + optimized sequence(s)
#   plot_alignment() - alignment graph
#   build_tree() / plot_tree() - dendrogram (only used when >= 2 organisms)
# =============================================================================

# Always work with a list of per-organism results
as_result_list <- function(res) {
  if ("optimized_sequence" %in% names(res)) list(res) else res
}

clean_seq <- function(x) toupper(gsub("\\s+", "", x))


# Codon-aware alignment (shared by graph and tree)
align_seqs <- function(inp_seq, res) {
  res  <- as_result_list(res)
  seqs <- c(Input = clean_seq(inp_seq),
            setNames(vapply(res, function(r) r$optimized_sequence, ""),
                     vapply(res, function(r) r$organism, "")))
  names(seqs) <- make.unique(names(seqs))
  
  dna <- Biostrings::DNAStringSet(seqs)
  tryCatch(
    DECIPHER::AlignTranslation(dna, type = "DNAStringSet", verbose = FALSE),
    error = function(e) DECIPHER::AlignSeqs(dna, verbose = FALSE)  # e.g. partial CDS
  )
}


# 2. Alignment graph
plot_alignment <- function(aligned) {
  chars <- strsplit(toupper(as.character(aligned)), "")
  m     <- do.call(rbind, chars)                       # rows = sequences
  
  # codons where at least one sequence differs from the others
  diff_pos       <- which(apply(m, 2, function(x) length(unique(x)) > 1))
  changed_codons <- unique(ceiling(diff_pos / 3))
  band <- data.frame(position = which(ceiling(seq_len(ncol(m)) / 3) %in% changed_codons))
  
  df <- data.frame(
    sequence   = factor(rep(names(chars), lengths(chars)), levels = rev(names(chars))),
    position   = unlist(lapply(chars, seq_along)),
    nucleotide = unlist(chars)
  )
  
  nt_colors <- c(A = "#009E73", T = "#D55E00", G = "#E69F00", C = "#0072B2", "-" = "#bdc3c7")
  
  p <- ggplot(df, aes(position, sequence, fill = nucleotide)) +
    geom_rect(data = band, aes(xmin = position - 0.5, xmax = position + 0.5,
                               ymin = -Inf, ymax = Inf),
              fill = "#ffe082", alpha = 0.5, inherit.aes = FALSE) +
    geom_tile(color = "white", linewidth = 0.3, width = 0.9, height = 0.7) +
    scale_fill_manual(values = nt_colors, name = "Nucleotide") +
    scale_x_continuous(expand = c(0.005, 0)) +
    labs(title    = "Input vs Optimized - Codon-Aware DNA Alignment",
         subtitle = paste0(length(changed_codons), " codon(s) differ  |  highlighted in yellow"),
         x = "Nucleotide Position", y = NULL) +
    theme_minimal(base_size = 12) +
    theme(panel.grid = element_blank(), legend.position = "top",
          plot.title = element_text(face = "bold"))
  
  # letters only when the sequence is short enough to read them
  if (ncol(m) <= 300) {
    p <- p + geom_text(aes(label = nucleotide), size = 2.8, fontface = "bold", color = "white")
  }
  p
}

# Plot width in pixels (so long sequences can scroll horizontally)
alignment_width <- function(aligned) min(max(700, 11 * nchar(aligned)[1]), 3000)


# 3. Dendrogram 
# Distance matrix (Jukes-Cantor) -> neighbour-joining tree rooted on the input.
build_tree <- function(aligned) {
  p <- DECIPHER::DistanceMatrix(aligned, type = "matrix", verbose = FALSE)   # raw fraction of differing sites
  d <- -0.75 * log(1 - (4 / 3) * pmin(p, 0.74))                              # Jukes-Cantor correction
  tree <- ape::nj(as.dist(d))
  tree$edge.length <- pmax(tree$edge.length, 0)        # NJ can give tiny negatives
  ape::root(tree, outgroup = "Input", resolve.root = TRUE)
}

plot_tree <- function(tree) {
  meta <- data.frame(label = tree$tip.label,
                     type  = ifelse(tree$tip.label == "Input", "Input", "Optimized"))
  
  max_depth <- max(ape::node.depth.edgelength(tree))
  if (!is.finite(max_depth) || max_depth == 0) max_depth <- 1
  
  ggtree(tree, linewidth = 0.8) %<+% meta +
    geom_tippoint(aes(color = type), size = 4) +
    geom_tiplab(aes(color = type), fontface = "bold", hjust = -0.15) +
    geom_treescale() +
    scale_color_manual(values = c(Input = "#E69F00", Optimized = "#0072B2"), name = NULL) +
    theme_tree2() +
    theme(legend.position = "bottom") +
    xlim(0, max_depth * 1.5) +
    labs(title    = "Evolutionary distance: Input vs Optimized sequences",
         subtitle = "Neighbour-joining tree, Jukes-Cantor distance (substitutions per site)")
}