# =============================================================================
# home_page.R - landing page (sourced from global.R, used by ui.R)
# =============================================================================

# Edit these two strings when the manuscript details are final.
genecraft_citation <- "Authors. GeneCraft: an integrated toolkit for codon optimization and overlapping primer design. Journal, Year. (Manuscript in preparation.)"

home_tab <- function() {
  tabPanel("Home",
           div(class = "doc-page",
               
               h2("GeneCraft"),
               p(class = "doc-subtitle",
                 "A toolkit for codon optimization and overlapping primer design in de novo gene synthesis"),
               
               p("Synthetic biology relies on precise, programmable gene design to engineer biological",
                 "systems for research and therapeutic purposes. De novo gene synthesis, particularly",
                 "PCR-based assembly from overlapping oligonucleotides, allows rapid construction of",
                 "synthetic genes with features optimized for expression."),
               p("GeneCraft is a modular R Shiny application that integrates codon optimization and primer",
                 "design and brings these two tasks into a single interface for efficient and accurate",
                 "gene assembly."),
               p("A step-by-step guide with a worked example is provided on the ",
                 actionLink("go_tutorial", "Tutorial"), " page."),
               
               fluidRow(
                 column(6,
                        div(class = "module-box",
                            h4("Codon Optimization"),
                            p("Adapts a coding sequence to one or more host organisms by raising its codon",
                              "adaptation index (CAI) toward a target value. Restriction sites can be protected,",
                              "two codon selection modes are available, and results include an alignment,",
                              "protein check and, for multiple hosts, a dendrogram."),
                            actionButton("go_opt", "Open Codon Optimization", class = "btn-primary btn-sm")
                        )
                 ),
                 column(6,
                        div(class = "module-box",
                            h4("Primer Design"),
                            p("Designs a chain of overlapping inner primers and a pair of outer primers for",
                              "PCR-based gene assembly. Inner and outer melting temperatures are set separately,",
                              "and each primer is reported with GC clamp, GC ratio and self-complementarity",
                              "checks."),
                            actionButton("go_pd", "Open Primer Design", class = "btn-primary btn-sm")
                        )
                 )
               ),
               
               h3("Data sources and methods"),
               tags$ul(
                 tags$li(strong("Codon usage: "), "Kazusa Codon Usage Database (Holcomb et al., 2019), queried",
                         "live by NCBI taxonomy ID."),
                 tags$li(strong("Codon adaptation index: "), "Sharp and Li (1987); codon weights are relative to",
                         "the most frequent synonymous codon."),
                 tags$li(strong("Melting temperature: "), "nearest-neighbor thermodynamics, corrected for primer",
                         "and monovalent salt concentration."),
                 tags$li(strong("Primer QC: "), "GC clamp, GC ratio and self-complementarity following the",
                         "openPrimeR metrics (Kreer et al., 2020)."),
                 tags$li(strong("Divergence: "), "Jukes-Cantor distances from a codon-aware alignment, shown as",
                         "a neighbor-joining tree.")
               ),
               
               h3("Citation"),
               div(class = "citation-box", genecraft_citation)
           )
  )
}