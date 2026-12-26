# =============================================================================
# global.R - shared setup for the Codon Optimization & Primer Design Toolkit
# =============================================================================

library(shiny)
library(DT)
library(Biostrings)
library(httr)
library(stringr)
library(ggplot2)     # alignment + tree plots
library(DECIPHER)    # codon-aware alignment, distance matrix (Bioconductor)
library(ape)         # neighbour-joining tree, rooting
library(ggtree)      # tree plotting
source("kazusa_access.R")
source("site_avoidance.R")
source("optimize_sequence.R")
source("primer_design.R")
source("multi_organism_outputs.R")
source("home_page.R")
source("tutorial_page.R")

ORG_CACHE_PATH <- "kazusa_organisms.rds"
organisms_available <- file.exists(ORG_CACHE_PATH)
org_list <- if (organisms_available) readRDS(ORG_CACHE_PATH) else NULL

# Small download button used for every table / plot / report (needed by ui.R and server.R)
dl_btn <- function(id, label) downloadButton(id, label, class = "btn-sm btn-dl")
