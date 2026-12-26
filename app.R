# =============================================================================
# Codon Optimization & Primer Design Toolkit
# Packages used: shiny, DT, Biostrings, httr, stringr
# =============================================================================

source("global.R", local = TRUE)
source("ui.R", local = TRUE)
source("server.R", local = TRUE)

shinyApp(ui = ui, server = server)
