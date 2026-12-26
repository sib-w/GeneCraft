# =============================================================================
# Server - Codon Optimization & Primer Design Toolkit
# =============================================================================

# wrap protected (restriction-site) block ranges in <mark> tags
# so they render highlighted inside a DT table (escape = FALSE column).
highlight_blocks_html <- function(seq, blocks) {
  if (is.null(blocks) || nrow(blocks) == 0) return(seq)
  
  chars <- strsplit(seq, "")[[1]]
  n <- length(chars)
  is_hi <- rep(FALSE, n)
  for (i in seq_len(nrow(blocks))) {
    rng <- blocks$block_start[i]:blocks$block_end[i]
    rng <- rng[rng >= 1 & rng <= n]
    is_hi[rng] <- TRUE
  }
  
  out <- character(0)
  i <- 1
  while (i <= n) {
    j <- i
    while (j <= n && is_hi[j] == is_hi[i]) j <- j + 1
    chunk <- paste(chars[i:(j - 1)], collapse = "")
    if (is_hi[i]) {
      out <- c(out, sprintf('<mark style="background:#ffe082;">%s</mark>', chunk))
    } else {
      out <- c(out, chunk)
    }
    i <- j
  }
  paste(out, collapse = "")
}

#  convert a mixed-case primer "Display" string (lowercase =
# overlap region, UPPERCASE = unique region) into HTML with the overlap
# highlighted, for rendering inside a DT table (escape = FALSE column).
highlight_overlap_html <- function(display) {
  chars <- strsplit(display, "")[[1]]
  n <- length(chars)
  is_lower <- grepl("[a-z]", chars)
  
  out <- character(0)
  i <- 1
  while (i <= n) {
    j <- i
    while (j <= n && is_lower[j] == is_lower[i]) j <- j + 1
    chunk <- paste(toupper(chars[i:(j - 1)]), collapse = "")
    if (is_lower[i]) {
      out <- c(out, sprintf('<mark style="background:#bbdefb;">%s</mark>', chunk))
    } else {
      out <- c(out, chunk)
    }
    i <- j
  }
  paste(out, collapse = "")
}

# Sequence checks for the codon optimizer 


# CSV download handler for any function that returns a data.frame
csv_dl <- function(prefix, data_fn) {
  downloadHandler(
    filename = function() paste0(prefix, "_", Sys.Date(), ".csv"),
    content  = function(file) write.csv(data_fn(), file, row.names = FALSE)
  )
}

server <- function(input, output, session) {
  
  if (organisms_available) {
    updateSelectizeInput(
      session, "opt_organism",
      choices = sort(unique(org_list$organism_name)),
      server = TRUE
    )
  }
  
  # Navigation links on the Home page
  observeEvent(input$go_opt,      updateNavlistPanel(session, "main_nav", selected = "Codon Optimization"))
  observeEvent(input$go_pd,       updateNavlistPanel(session, "main_nav", selected = "Primer Design"))
  observeEvent(input$go_tutorial, updateNavlistPanel(session, "main_nav", selected = "Tutorial"))
  
  observeEvent(input$organism_help, {
    showModal(modalDialog(
      title = "Kazusa Codon Usage Database",
      "Codon usage tables and organism taxonomic IDs are retrieved live from the ",
      "Kazusa Codon Usage Database for the organism selected below.",
      tags$p(tags$a(href = "https://www.kazusa.or.jp/codon/", target = "_blank",
                    "https://www.kazusa.or.jp/codon/")),
      easyClose = TRUE
    ))
  })
  
  observeEvent(input$tm_help, {
    showModal(modalDialog(
      title = "Tm and primer QC metrics",
      "Melting temperature is estimated with nearest-neighbor thermodynamics ",
      "(SantaLucia, 1998). GC clamp, GC ratio, and self-complementarity checks ",
      "follow the constraint definitions used by openPrimeR.",
      tags$p(tags$a(href = "https://github.com/mattheiter/openPrimeR", target = "_blank",
                    "https://github.com/mattheiter/openPrimeR")),
      easyClose = TRUE
    ))
  })
  
  # ---------------------------------------------------------------------
  # TAB 1 - Codon Optimization
  # ---------------------------------------------------------------------
  opt_result <- eventReactive(input$run_optimize, ignoreInit = TRUE, {
    validate(
      need(organisms_available, "Organism list not available - see the message above."),
      need(length(input$opt_organism) > 0, "Please select at least one organism.")
    )
    
    seq_clean <- toupper(gsub("\\s+", "", input$opt_sequence))
    
    
    site_seqs <- unname(re_site_library[input$opt_sites])
    custom_sites <- trimws(strsplit(input$opt_sites_custom, ",")[[1]])
    custom_sites <- toupper(custom_sites[nchar(custom_sites) > 0])
    site_seqs <- unique(c(site_seqs, custom_sites))
    
    gc_val   <- if (is.na(input$opt_gc)) NULL else input$opt_gc
    seed_val <- if (is.na(input$opt_seed)) NULL else input$opt_seed
    
    res <- tryCatch(
      optimize_sequence(
        inp_seq     = seq_clean,
        organism    = input$opt_organism,
        site_seqs   = site_seqs,
        desired_CAI = input$opt_cai,
        desired_GC  = gc_val,
        mode        = input$opt_mode,
        seed        = seed_val
      ),
      error = function(e) {
        validate(need(FALSE, paste("Optimization failed:", conditionMessage(e))))
      }
    )
    # Always return: the input once + a list with one result per organism
    list(input_sequence = seq_clean, results = as_result_list(res))
  })
  
  # One codon-aware alignment, shared by the alignment graph and the dendrogram
  opt_aligned <- reactive({
    r <- opt_result()
    align_seqs(r$input_sequence, r$results)
  })
  
  # ---- Summary: one row per organism
  opt_summary_df <- reactive({
    res <- opt_result()$results
    data.frame(
      Organism           = vapply(res, function(x) x$organism, ""),
      TaxID              = vapply(res, function(x) as.character(x$taxid), ""),
      `Codons changed`   = vapply(res, function(x) as.numeric(x$n_codons_changed), 0),
      `Input CAI`        = round(vapply(res, function(x) x$input_CAI, 0), 4),
      `Optimized CAI`    = round(vapply(res, function(x) x$optimized_CAI, 0), 4),
      `Input GC (%)`     = round(vapply(res, function(x) x$input_GC, 0), 2),
      `Optimized GC (%)` = round(vapply(res, function(x) x$optimized_GC, 0), 2),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  })
  output$opt_summary <- renderDT(
    datatable(opt_summary_df(), rownames = FALSE, options = list(dom = "t", scrollX = TRUE))
  )
  output$opt_download_summary <- csv_dl("optimization_summary", opt_summary_df)
  
  # Input sequence once, then one row per organism.
  # CAI is organism-specific, so the Input row lists its CAI once per organism.
  opt_table_df <- function(r, html = FALSE) {
    res    <- r$results
    blocks <- res[[1]]$protected_blocks        # protected sites depend only on the input, same for all
    fmt    <- if (html) function(s) highlight_blocks_html(s, blocks) else identity
    data.frame(
      Type     = c("Input", vapply(res, function(x) x$organism, "")),
      Sequence = c(fmt(r$input_sequence), vapply(res, function(x) fmt(x$optimized_sequence), "")),
      CAI      = c(paste(vapply(res, function(x) sprintf("%s: %.3f", x$organism, x$input_CAI), ""),
                         collapse = "; "),
                   round(vapply(res, function(x) x$optimized_CAI, 0), 3)),
      `GC (%)` = round(c(res[[1]]$input_GC, vapply(res, function(x) x$optimized_GC, 0)), 2),
      check.names = FALSE, stringsAsFactors = FALSE
    )
  }
  
  output$opt_combined_table <- renderDT({
    datatable(
      opt_table_df(opt_result(), html = TRUE), escape = FALSE, rownames = FALSE,
      options = list(
        dom = "t", ordering = FALSE, scrollX = TRUE,
        columnDefs = list(list(targets = 1, className = "seq-cell"))
      )
    )
  })
  output$opt_download_table <- csv_dl("optimized_sequences_table", function() opt_table_df(opt_result()))
  
  output$opt_download_fasta <- downloadHandler(
    filename = function() paste0("optimized_sequences_", Sys.Date(), ".fasta"),
    content = function(file) {
      lines <- unlist(lapply(opt_result()$results, function(res) {
        c(paste0(">optimized|", res$organism, "|CAI=", round(res$optimized_CAI, 3)),
          res$optimized_sequence)
      }))
      writeLines(lines, file)
    }
  )
  
  # Alignment graph (wide plots scroll horizontally in the UI)
  output$opt_alignment <- renderPlot(
    plot_alignment(opt_aligned()),
    width  = function() { a <- opt_aligned(); alignment_width(a) },
    height = function() 120 + 45 * length(opt_aligned())
  )
  output$opt_download_alignment <- downloadHandler(
    filename = function() paste0("alignment_", Sys.Date(), ".png"),
    content = function(file) {
      a <- opt_aligned()
      ggsave(file, plot_alignment(a), width = alignment_width(a) / 96,
             height = (120 + 45 * length(a)) / 96, dpi = 300, limitsize = FALSE)
    }
  )
  
  # Dendrogram - only when more than one organism was chosen
  output$opt_tree_ui <- renderUI({
    if (length(opt_result()$results) > 1) {
      tagList(h4("Divergence from the Input "),
              plotOutput("opt_tree", height = "350px"),
              dl_btn("opt_download_tree", "Download figure (PNG)"))
    }
  })
  output$opt_tree <- renderPlot(plot_tree(build_tree(opt_aligned())))
  output$opt_download_tree <- downloadHandler(
    filename = function() paste0("dendrogram_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot_tree(build_tree(opt_aligned())), width = 7, height = 4.5, dpi = 300)
    }
  )
  
  # Translation (the protein is identical for every organism, so use the first result)
  opt_aa <- reactive({
    r <- opt_result()
    c(Input     = as.character(Biostrings::translate(Biostrings::DNAString(r$input_sequence))),
      Optimized = as.character(Biostrings::translate(Biostrings::DNAString(r$results[[1]]$optimized_sequence))))
  })
  output$opt_input_aa     <- renderText(opt_aa()[["Input"]])
  output$opt_optimized_aa <- renderText(opt_aa()[["Optimized"]])
  output$opt_download_aa  <- downloadHandler(
    filename = function() paste0("proteins_", Sys.Date(), ".fasta"),
    content = function(file) {
      aa <- opt_aa()
      writeLines(c(">input_protein", aa[["Input"]], ">optimized_protein", aa[["Optimized"]]), file)
    }
  )
  
  # Codon usage weight table (all organisms)
  opt_codon_df <- reactive({
    r <- opt_result()
    do.call(rbind, lapply(r$results, function(res) {
      cbind(Organism = res$organism, res$codon_weight_table)
    }))
  })
  output$opt_codon_table    <- renderDT(datatable(opt_codon_df(), options = list(pageLength = 15), rownames = FALSE))
  output$opt_download_codon <- csv_dl("codon_usage_weights", opt_codon_df)
  
  # Protected restriction sites
  opt_protected_df <- reactive(opt_result()$results[[1]]$protected_blocks)
  output$opt_protected_table <- renderTable({
    blocks <- opt_protected_df()
    if (nrow(blocks) == 0) {
      data.frame(Message = "No restriction sites were protected in this sequence.")
    } else {
      blocks
    }
  })
  output$opt_download_protected <- csv_dl("protected_sites", opt_protected_df)
  
  # ---------------------------------------------------------------------
  # TAB 2 - Primer Design
  # ---------------------------------------------------------------------
  pd_reactive <- eventReactive(input$run_design, ignoreInit = TRUE, {
    validate(
      need(nchar(gsub("\\s+", "", input$pd_sequence)) > 0, "Please enter a target DNA sequence.")
    )
    seq_clean <- toupper(gsub("\\s+", "", input$pd_sequence))
    validate(
      need(grepl("^[ACGT]+$", seq_clean), "Sequence must contain only A, C, G, T bases.")
    )
    
    console_out <- character(0)
    df <- tryCatch({
      console_out <<- capture.output(
        result <- design_pca_primers(
          sequence            = seq_clean,
          primer_len          = input$pd_primer_len,
          inner_target_tm     = input$pd_inner_tm,
          outer_target_tm     = input$pd_outer_tm,
          overlap_len         = input$pd_overlap_len,
          slide_window        = input$pd_slide_window,
          len_range           = input$pd_len_range,
          min_unique          = input$pd_min_unique,
          Na_mM               = input$pd_na,
          primer_nM           = input$pd_primer_conc,
          gc_clamp_range      = c(min = input$pd_gc_clamp_min, max = input$pd_gc_clamp_max),
          gc_ratio_range      = c(min = input$pd_gc_ratio_min, max = input$pd_gc_ratio_max),
          self_compl_max_run  = input$pd_self_compl
        )
      )
      result
    }, error = function(e) {
      validate(need(FALSE, paste("Primer design failed:", conditionMessage(e))))
    })
    
    list(df = df, report = paste(console_out, collapse = "\n"))
  })
  
  output$pd_summary <- renderUI({
    r <- pd_reactive()
    tags$p(tags$b("Primers generated: "), nrow(r$df))
  })
  
  output$pd_table <- renderDT({
    df <- pd_reactive()$df
    df$Display <- vapply(df$Display, highlight_overlap_html, character(1))
    
    show_cols <- c("Primer", "Direction", "Length", "GC_pct", "Tm_C",
                   "GC_clamp", "GC_ratio", "SelfCompl_Run", "SelfCompl_dG", "Display")
    
    datatable(
      df[, show_cols], escape = FALSE, rownames = FALSE,
      options = list(
        dom = "t", ordering = FALSE, scrollX = TRUE,
        columnDefs = list(list(targets = which(show_cols == "Display") - 1, className = "seq-cell"))
      )
    )
  })
  
  output$pd_download <- csv_dl("primer_design_table", function() {
    df <- pd_reactive()$df
    df[, setdiff(names(df), "Display")]
  })
  
  output$pd_report <- renderText({
    pd_reactive()$report
  })
  output$pd_download_report <- downloadHandler(
    filename = function() paste0("primer_design_report_", Sys.Date(), ".txt"),
    content  = function(file) writeLines(pd_reactive()$report, file)
  )
}