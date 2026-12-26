# =============================================================================
# UI - GeneCraft: Codon Optimization & Primer Design Toolkit
# =============================================================================

ui <- fluidPage(
  
  tags$head(tags$style(HTML("
    body { background-color: #f7f8fa; color: #2c3e50; }
    .app-header { display: flex; align-items: center; gap: 28px; padding: 14px 0;
                  border-bottom: 2px solid #1565C0; margin-bottom: 22px; }
    .app-header img { height: 66px; }
    .app-title { font-size: 22px; font-weight: 600; color: #2C4A63; }

    .nav-pills > li > a { color: #2C4A63; font-weight: 500; border-radius: 4px; }
    .nav-pills > li.active > a, .nav-pills > li.active > a:hover,
    .nav-pills > li.active > a:focus { background-color: #1565C0; color: #fff; }

    .input-panel, .results-box { background: #fff; border: 1px solid #dde3ea;
                                 border-radius: 6px; box-shadow: none; }
    .results-box { padding: 4px 22px 26px 22px; margin-top: 20px; }
    .seq-box textarea { font-family: 'Courier New', monospace; font-size: 13px; }
    .field-label { display: flex; align-items: center; gap: 6px; margin-bottom: 4px; font-weight: 600; font-size: 13.5px; }
    .help-btn { border-radius: 50%; width: 20px; height: 20px; padding: 0; line-height: 18px;
                font-size: 11px; font-weight: bold; }
    .seq-cell { font-family: monospace; word-break: break-all; white-space: normal; font-size: 12px; }
    h4 { color: #2C4A63; border-bottom: 1px solid #e3e8ee; padding-bottom: 6px; margin-top: 28px; }

    .btn-primary { background-color: #1565C0; border-color: #1565C0; }
    .btn-primary:hover, .btn-primary:focus { background-color: #0D47A1; border-color: #0D47A1; }
    .btn-run { display: block; margin: 12px auto 0 auto; }
    .btn-dl { background: #fff; color: #1565C0; border: 1px solid #1565C0; margin-top: 8px; }
    .btn-dl:hover, .btn-dl:focus { background: #e8f0fb; color: #0D47A1; }

    .param-box { border: 1px solid #dde3ea; border-radius: 6px; padding: 10px 16px 0 16px; margin-bottom: 14px; background: #fff; }
    .param-title { font-weight: 600; color: #2C4A63; margin-bottom: 8px; }
    .qc-box { border: 1px solid #cfc6e6; background: #f3effa; border-radius: 6px; padding: 10px 16px 4px 16px; }
    .qc-box > summary { cursor: pointer; font-weight: 600; color: #4b3a7a; margin-bottom: 8px; }
    .qc-box:not([open]) > summary { margin-bottom: 0; }
    .qc-box:not([open]) { padding-bottom: 10px; }
    .doc-page { max-width: 880px; font-family: Georgia, 'Times New Roman', serif;
                font-size: 15.5px; line-height: 1.65; color: #2c3e50; padding: 4px 8px 40px 8px; }
    .doc-page h2 { font-size: 28px; font-weight: 600; color: #2C4A63; margin: 6px 0 4px 0; }
    .doc-page h3 { font-size: 20px; font-weight: 600; color: #2C4A63; margin-top: 34px;
                   padding-bottom: 5px; border-bottom: 1px solid #dde3ea; }
    .doc-page h4 { font-size: 16px; font-weight: 600; color: #2C4A63; margin-top: 22px;
                   border-bottom: none; padding-bottom: 0; }
    .doc-page p, .doc-page li { text-align: left; }
    .doc-subtitle { font-size: 17px; font-style: italic; color: #5b6b7b; margin-bottom: 22px; }
    .doc-page a { color: #1565C0; }
    .module-box { border: 1px solid #dde3ea; border-radius: 6px; background: #fff;
                  padding: 6px 18px 16px 18px; height: 100%; }
    .module-box h4 { margin-top: 12px; }
    .doc-table { width: 100%; border-collapse: collapse; margin: 12px 0 18px 0;
                 font-family: -apple-system, 'Segoe UI', Helvetica, Arial, sans-serif; font-size: 13.5px; line-height: 1.45; }
    .doc-table th { text-align: left; padding: 7px 10px; background: #eef2f7; color: #2C4A63;
                    border-top: 1.5px solid #2C4A63; border-bottom: 1px solid #2C4A63; }
    .doc-table td { padding: 7px 10px; border-bottom: 1px solid #e3e8ee; vertical-align: top; }
    .doc-table tr:last-child td { border-bottom: 1.5px solid #2C4A63; }
    .toc { background: #fff; border: 1px solid #dde3ea; border-radius: 6px; padding: 10px 20px 2px 20px;
           display: inline-block; min-width: 300px; margin-bottom: 6px; }
    .equation { text-align: center; font-style: italic; margin: 10px 0; }
    .citation-box { border-left: 3px solid #1565C0; background: #fff; padding: 10px 16px; font-size: 14px; }
    .refs li { font-size: 14px; line-height: 1.5; margin-bottom: 4px; }
  "))),
  
  div(class = "app-header",
      img(src = "genecraft_logo.png", alt = "GeneCraft"),
      div(class = "app-title", "Codon Optimization & Primer Design Toolkit")
  ),
  
  navlistPanel(
    id = "main_nav", well = FALSE, widths = c(2, 10), selected = "Home",
    
    # TAB 0 - Home
    home_tab(),
    
    # ------------------------------------------------------------------
    # TAB 1 - Codon Optimization
    # ------------------------------------------------------------------
    tabPanel("Codon Optimization",
             
             wellPanel(class = "input-panel",
                       
                       if (!organisms_available) {
                         div(style = "color:#a94442; background:#f2dede; border:1px solid #ebccd1;
                           padding:10px; border-radius:4px; margin-bottom:12px;",
                             strong("kazusa_organisms.rds not found."), br(),
                             "Place the organism lookup file in the app folder and restart.")
                       },
                       
                       div(class = "seq-box",
                           textAreaInput("opt_sequence", "DNA sequence (CDS, length must be a multiple of 3)",
                                         rows = 5, width = "100%", placeholder = "ATGAAACTGATTGGC...TAA")
                       ),
                       
                       fluidRow(
                         column(6,
                                div(class = "field-label",
                                    span("Target organism(s)"),
                                    actionButton("organism_help", "?", class = "btn-default btn-xs help-btn")),
                                selectizeInput("opt_organism", NULL, choices = NULL,
                                               multiple = TRUE,
                                               options = list(placeholder = "Start typing an organism name...",
                                                              maxOptions = 50000,
                                                              plugins = list("remove_button")),
                                               width = "100%")
                         ),
                         column(6,
                                checkboxGroupInput("opt_sites", "Restriction sites to avoid (optional)",
                                                   choices = names(re_site_library), inline = TRUE),
                                textInput("opt_sites_custom", "Custom site(s), comma-separated",
                                          placeholder = "e.g. GAATTC, GGTCTC", width = "100%")
                         )
                       ),
                       
                       fluidRow(
                         column(3, numericInput("opt_cai", "Target CAI", value = 0.80,
                                                min = 0.1, max = 1, step = 0.01, width = "100%")),
                         column(3, numericInput("opt_gc", "Target GC % (optional)", value = NA,
                                                min = 0, max = 100, step = 1, width = "100%")),
                         column(3, selectInput("opt_mode", "Codon selection mode",
                                               choices = c("Best codon" = "best",
                                                           "Weighted (frequency-proportional)" = "weighted"),
                                               width = "100%")),
                         column(3, numericInput("opt_seed", "Random seed (optional)", value = NA,
                                                min = 1, step = 1, width = "100%"))
                       ),
                       
                       actionButton("run_optimize", "Optimize sequence",
                                    class = "btn-primary btn-run", width = "240px")
             ),
             
             conditionalPanel(condition = "input.run_optimize > 0",
                              div(class = "results-box",
                                  
                                  h4("Optimization summary"),
                                  DTOutput("opt_summary"),
                                  dl_btn("opt_download_summary", "Download table (CSV)"),
                                  
                                  h4("Input vs. optimized sequence"),
                                  helpText("Highlighted stretches are protected restriction sites left unchanged."),
                                  DTOutput("opt_combined_table"),
                                  dl_btn("opt_download_table", "Download table (CSV)"),
                                  dl_btn("opt_download_fasta", "Download sequences (FASTA)"),
                                  
                                  h4("Alignment"),
                                  helpText("Input vs. optimized sequence(s). Yellow columns mark codons that differ."),
                                  div(style = "overflow-x:auto;", plotOutput("opt_alignment", width = "auto", height = "auto")),
                                  dl_btn("opt_download_alignment", "Download figure (PNG)"),
                                  
                                  uiOutput("opt_tree_ui"),   # dendrogram - only when 2+ organisms are chosen
                                  
                                  h4("Translation"),
                                  strong("Input protein:"), verbatimTextOutput("opt_input_aa"),
                                  strong("Optimized protein:"), verbatimTextOutput("opt_optimized_aa"),
                                  dl_btn("opt_download_aa", "Download proteins (FASTA)"),
                                  
                                  h4("Codon usage weight table"),
                                  DTOutput("opt_codon_table"),
                                  dl_btn("opt_download_codon", "Download table (CSV)"),
                                  
                                  h4("Protected restriction sites"),
                                  tableOutput("opt_protected_table"),
                                  dl_btn("opt_download_protected", "Download table (CSV)")
                              )
             )
    ),
    
    # ------------------------------------------------------------------
    # TAB 2 - Primer Design
    # ------------------------------------------------------------------
    tabPanel("Primer Design",
             
             wellPanel(class = "input-panel",
                       
                       div(class = "seq-box",
                           textAreaInput("pd_sequence", "Target DNA sequence (5' \u2192 3')",
                                         rows = 5, width = "100%", placeholder = "ATGGTGAGCAAGGGCGAG...")
                       ),
                       
                       div(class = "param-box",
                           div(class = "param-title", "Design parameters"),
                           fluidRow(
                             column(3, numericInput("pd_primer_len", "Primer length (nt)",
                                                    value = 60, min = 20, step = 1, width = "100%")),
                             column(3,
                                    div(class = "field-label",
                                        span("Inner target Tm (\u00b0C)"),
                                        actionButton("tm_help", "?", class = "btn-default btn-xs help-btn")),
                                    numericInput("pd_inner_tm", NULL, value = 68, step = 0.5, width = "100%")
                             ),
                             column(3, numericInput("pd_outer_tm", "Outer target Tm (\u00b0C)",
                                                    value = 68, step = 0.5, width = "100%")),
                             column(3, numericInput("pd_overlap_len", "Overlap length (nt)",
                                                    value = 20, min = 15, max = 30, step = 1, width = "100%"))
                           ),
                           fluidRow(
                             column(3, numericInput("pd_na", "[Na+] (mM)",
                                                    value = 50, min = 1, step = 1, width = "100%")),
                             column(3, numericInput("pd_primer_conc", "Primer conc. (nM)",
                                                    value = 250, min = 1, step = 1, width = "100%")),
                             column(3, numericInput("pd_slide_window", "Junction slide window (\u00b1nt)",
                                                    value = 15, min = 0, step = 1, width = "100%")),
                             column(3, numericInput("pd_len_range", "Outer length sweep (\u00b1nt)",
                                                    value = 10, min = 0, step = 1, width = "100%"))
                           ),
                           fluidRow(
                             column(3, numericInput("pd_min_unique", "Minimum unique length (nt)",
                                                    value = 15, min = 1, step = 1, width = "100%"))
                           )
                       ),
                       
                       # QC thresholds: collapsed by default, opens on click
                       tags$details(class = "qc-box", open = NA,
                                    tags$summary("QC thresholds"),
                                    helpText("Primers outside these limits are flagged in the design report. They do not change how primers are chosen."),
                                    fluidRow(
                                      column(3, numericInput("pd_gc_clamp_min", "GC clamp min (nt)",
                                                             value = 1, min = 0, step = 1, width = "100%")),
                                      column(3, numericInput("pd_gc_clamp_max", "GC clamp max (nt)",
                                                             value = 3, min = 0, step = 1, width = "100%")),
                                      column(3, numericInput("pd_gc_ratio_min", "GC ratio min (0-1)",
                                                             value = 0.40, min = 0, max = 1, step = 0.01, width = "100%")),
                                      column(3, numericInput("pd_gc_ratio_max", "GC ratio max (0-1)",
                                                             value = 0.60, min = 0, max = 1, step = 0.01, width = "100%"))
                                    ),
                                    fluidRow(
                                      column(3, numericInput("pd_self_compl", "Max self-complementary run (bp)",
                                                             value = 5, min = 1, step = 1, width = "100%"))
                                    )
                       ),
                       
                       actionButton("run_design", "Design primers",
                                    class = "btn-primary btn-run", width = "240px")
             ),
             
             conditionalPanel(condition = "input.run_design > 0",
                              div(class = "results-box",
                                  
                                  uiOutput("pd_summary"),
                                  
                                  h4("Primers"),
                                  helpText("Highlighted stretches denote the overlap region shared between adjacent inner primers."),
                                  DTOutput("pd_table"),
                                  dl_btn("pd_download", "Download table (CSV)"),
                                  
                                  h4("Design report"),
                                  verbatimTextOutput("pd_report"),
                                  dl_btn("pd_download_report", "Download report (TXT)")
                              )
             )
    ),
    
    # ------------------------------------------------------------------
    # TAB 3 - Tutorial
    # ------------------------------------------------------------------
    tutorial_tab()
  )
)