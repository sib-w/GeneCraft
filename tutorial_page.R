# =============================================================================
# tutorial_page.R - tutorial (sourced from global.R, used by ui.R)
# =============================================================================

# Helper: two- or three-column description table from a list of character vectors
doc_table <- function(header, rows) {
  tags$table(class = "doc-table",
    tags$thead(tags$tr(lapply(header, tags$th))),
    tags$tbody(lapply(rows, function(r) {
      tags$tr(
        tags$td(strong(r[1])),
        lapply(r[-1], tags$td)
      )
    }))
  )
}

tutorial_tab <- function() {
  tabPanel("Tutorial",
    div(class = "doc-page",

      h2("Tutorial"),
      p(class = "doc-subtitle",
        "How to use GeneCraft to optimize a coding sequence and design primers for its assembly"),

      div(class = "toc",
        strong("Contents"),
        tags$ol(
          tags$li(tags$a(href = "#tut-overview", "Overview")),
          tags$li(tags$a(href = "#tut-codon", "Codon optimization")),
          tags$li(tags$a(href = "#tut-primer", "Primer design")),
          tags$li(tags$a(href = "#tut-example", "Worked example: human insulin")),
          tags$li(tags$a(href = "#tut-trouble", "Messages and troubleshooting")),
          tags$li(tags$a(href = "#tut-refs", "References"))
        )
      ),

      # ---------------------------------------------------------------- 1
      h3(id = "tut-overview", "1. Overview"),
      p("GeneCraft contains two modules that can be used independently or in sequence. The",
        "codon optimization module adapts a coding sequence (CDS) to a host organism. The primer",
        "design module splits a DNA sequence into overlapping oligonucleotides for PCR-based",
        "assembly. An internet connection is required for codon optimization because codon usage",
        "tables are retrieved from the Kazusa database each time an optimization is run."),

      # ---------------------------------------------------------------- 2
      h3(id = "tut-codon", "2. Codon optimization"),

      h4("2.1 Procedure"),
      tags$ol(
        tags$li("Paste the coding sequence into the DNA sequence box. Whitespace and line breaks",
                "are ignored and lowercase letters are converted to uppercase. The length must be",
                "a multiple of 3."),
        tags$li("Select one or more host organisms. Type part of a name to search the list. Each",
                "organism is optimized separately and shown side by side."),
        tags$li("Optionally select restriction sites to protect, or enter custom sites separated by",
                "commas."),
        tags$li("Set the target CAI, and optionally a target GC content and a codon selection mode."),
        tags$li("Click ", strong("Optimize sequence"), ". Results appear below the input panel.")
      ),

      h4("2.2 Input parameters"),
      doc_table(
        c("Parameter", "Description", "Default"),
        list(
          c("DNA sequence", "Coding sequence in the 5\u2032 to 3\u2032 direction. A trailing stop codon is kept in place and is not altered.", "None"),
          c("Target organism(s)", "One or more hosts. Codon usage is taken from the Kazusa database using the organism\u2019s taxonomy ID.", "None"),
          c("Restriction sites to avoid", "Sites from the built-in library of 14 enzymes (EcoRI, BamHI, HindIII, XhoI, NdeI, XbaI, SalI, PstI, SpeI, KpnI, SacI, NcoI, NotI, BglII). Both strands are searched.", "None"),
          c("Custom site(s)", "Additional recognition sequences, comma-separated (for example GAATTC, GGTCTC).", "None"),
          c("Target CAI", "Optimization stops once the CAI of the sequence reaches this value (0.1 to 1).", "0.80"),
          c("Target GC %", "Optional. Biases the choice of synonymous codons toward this GC content. It is a preference, not a hard constraint.", "Not set"),
          c("Codon selection mode", "Best codon or Weighted. See section 2.3.", "Best codon"),
          c("Random seed", "Optional integer that makes weighted-mode results reproducible.", "Not set")
        )
      ),

      h4("2.3 How the optimization works"),
      p("For each amino acid, the weight of a codon is its frequency divided by the highest",
        "frequency among its synonymous codons. The CAI of a sequence is the geometric mean of",
        "the weights of its codons."),
      p(class = "equation", HTML("w<sub>i</sub> = f<sub>i</sub> / f<sub>max</sub>, &nbsp;&nbsp; CAI = (&prod; w<sub>i</sub>)<sup>1/L</sup>")),
      p("Codons are replaced starting with the least adapted ones. A replacement is kept only if it",
        "raises the CAI, and the process ends when the target CAI is reached or no further",
        "beneficial replacement is available. In the latter case a warning reports the CAI that",
        "was reached. Two modes are available:"),
      tags$ul(
        tags$li(strong("Best codon: "), "always selects the synonymous codon with the highest score.",
                "It is fast, but can concentrate usage on a few codons and may deplete the",
                "corresponding tRNAs."),
        tags$li(strong("Weighted: "), "samples a synonymous codon with probability proportional to its",
                "score, which spreads usage across codons. Results vary between runs unless a",
                "random seed is set.")
      ),
      p("Protected sites are expanded to whole-codon boundaries, overlapping sites are merged, and",
        "the codons inside them are left unchanged. After optimization the protein translations of",
        "the input and optimized sequences are compared, and the run is aborted if they differ."),

      h4("2.4 Outputs"),
      doc_table(
        c("Output", "Content"),
        list(
          c("Optimization summary", "For each organism: taxonomy ID, number of codons changed, input and optimized CAI, input and optimized GC content."),
          c("Input vs. optimized sequence", "The input and every optimized sequence with CAI and GC %. Protected sites are highlighted."),
          c("Alignment", "Codon-aware alignment of the input and optimized sequences. Yellow columns mark codons that differ."),
          c("Evolutionary distance", "Neighbor-joining dendrogram of the input and optimized sequences. Shown only when two or more organisms are selected."),
          c("Translation", "Input and optimized protein sequences, which should be identical."),
          c("Codon usage weight table", "Frequencies and weights used for every selected organism."),
          c("Protected restriction sites", "Positions of the blocks that were left unchanged.")
        )
      ),
      p("Every table can be downloaded as CSV, sequences and proteins as FASTA, and figures as PNG."),

      # ---------------------------------------------------------------- 3
      h3(id = "tut-primer", "3. Primer design"),

      h4("3.1 Procedure"),
      tags$ol(
        tags$li("Paste the target DNA sequence (A, C, G and T only). This is typically the optimized",
                "sequence from the previous module."),
        tags$li("Set the primer length, overlap length and the inner and outer target melting",
                "temperatures."),
        tags$li("Adjust the reaction conditions ([Na\u207a] and primer concentration) and the QC",
                "thresholds if needed."),
        tags$li("Click ", strong("Design primers"), " and review the table and design report.")
      ),

      h4("3.2 Input parameters"),
      doc_table(
        c("Parameter", "Description", "Default"),
        list(
          c("Primer length (nt)", "Target length of each inner primer.", "60"),
          c("Inner target Tm (\u00b0C)", "Melting temperature aimed for in the overlaps between adjacent inner primers.", "68"),
          c("Outer target Tm (\u00b0C)", "Melting temperature aimed for in the two outer primers.", "68"),
          c("Overlap length (nt)", "Length of the region shared by adjacent inner primers (15 to 30).", "20"),
          c("Junction slide window (\u00b1nt)", "Range over which an overlap position can be shifted to match the target Tm.", "15"),
          c("Outer length sweep (\u00b1nt)", "Range of lengths tested for the outer primers.", "10"),
          c("Minimum unique length (nt)", "Minimum number of nucleotides in a primer that are not part of an overlap.", "15"),
          c("[Na\u207a] (mM)", "Monovalent salt concentration used for Tm calculation.", "50"),
          c("Primer conc. (nM)", "Primer concentration used for Tm calculation.", "250"),
          c("GC clamp min / max (nt)", "Accepted length of the run of consecutive G or C bases at the 3\u2032 end (counted within the last five nucleotides).", "1 / 3"),
          c("GC ratio min / max", "Accepted GC fraction of each primer.", "0.40 / 0.60"),
          c("Max self-complementary run (bp)", "Longest accepted stretch of self-complementarity.", "5")
        )
      ),

      h4("3.3 How the primers are designed"),
      p("Inner primers form a chain along the target sequence. Starting from the 5\u2032 end, the",
        "algorithm places an overlap near the 3\u2032 end of the current primer, choosing the window",
        "whose Tm is closest to the inner target, and then repeats on the remaining sequence",
        "until the whole sequence is covered. Even-numbered primers are reported as reverse",
        "complements, so that the set alternates between forward and reverse strands. Outer",
        "primers are conventional forward and reverse primers at the two ends of the sequence;",
        "their length is swept over the chosen range and the length whose Tm is closest to the",
        "outer target is kept."),
      p("Melting temperatures are calculated with nearest-neighbor thermodynamics, corrected for the",
        "salt and primer concentrations entered. The target sequence must be at least",
        "2 \u00d7 primer length + overlap length nt long."),

      h4("3.4 Reading the results"),
      tags$ul(
        tags$li("The table lists each primer with its direction, length, GC %, Tm, GC clamp, GC ratio",
                "and self-complementarity values."),
        tags$li("In the sequence column, highlighted stretches are the overlap regions shared with",
                "the adjacent inner primer."),
        tags$li("The design report repeats the results as text and lists a warning for every primer",
                "that falls outside the chosen GC clamp, GC ratio or self-complementarity limits.",
                "Flagged primers can be fixed by changing the primer length, overlap length or",
                "target Tm and running the design again."),
        tags$li("The table can be downloaded as CSV and the report as a text file.")
      ),

      # ---------------------------------------------------------------- 4
      h3(id = "tut-example", "4. Worked example: human insulin"),
      p("This example reproduces the case study from the manuscript. The coding sequence of human",
        "insulin (",
        tags$a(href = "https://www.ncbi.nlm.nih.gov/CCDS/CcdsBrowse.cgi?REQUEST=CCDS&DATA=CCDS7729.1",
               target = "_blank", "CCDS7729.1"),
        "; protein ",
        tags$a(href = "https://www.ncbi.nlm.nih.gov/protein/NP_000198.1",
               target = "_blank", "NP_000198.1"),
        ") was optimized for three hosts."),
      tags$ol(
        tags$li("In Codon Optimization, paste the CCDS7729.1 sequence."),
        tags$li("Select ", em("Escherichia coli B"), ", ", em("Caenorhabditis elegans"), " and ",
                em("Spodoptera frugiperda"), "."),
        tags$li("Set the target CAI to 0.80, the target GC % to 60, and the mode to Weighted."),
        tags$li("Click Optimize sequence.")
      ),
      p("The summary table reported in the manuscript is reproduced below. Because weighted mode",
        "samples codons, exact values depend on the random seed."),
      doc_table(
        c("Organism", "TaxID", "Codons changed", "Input CAI", "Optimized CAI", "Input GC (%)", "Optimized GC (%)"),
        list(
          c("Escherichia coli B", "413997", "37", "0.4806", "0.7902", "65.24", "64.17"),
          c("Spodoptera frugiperda", "7108", "31", "0.6678", "0.8007", "65.24", "65.78"),
          c("Caenorhabditis elegans", "6239", "61", "0.4828", "0.8009", "65.24", "41.18")
        )
      ),
      p("To test site protection, enter a short recognition sequence that occurs in the input, for",
        "example at nucleotide positions 13\u201318, in the custom site box and run the optimization",
        "again. The corresponding codons are highlighted in the output table and listed under",
        "Protected restriction sites."),
      p("The ", em("S. frugiperda"), " sequence was then copied into Primer Design with primer length",
        "60 nt, overlap length 20 nt, inner and outer target Tm of 68\u00b0C, and all other values at",
        "their defaults. The resulting inner and outer primers, with their QC values, are listed in",
        "the primer table."),

      # ---------------------------------------------------------------- 5
      h3(id = "tut-trouble", "5. Messages and troubleshooting"),
      doc_table(
        c("Message", "Cause and remedy"),
        list(
          c("kazusa_organisms.rds not found", "The organism lookup file is missing from the app folder. Place it there and restart the app."),
          c("Please select at least one organism.", "Choose a host in the Target organism(s) field before running."),
          c("Reached CAI = \u2026, could not get to the requested \u2026", "No further beneficial unprotected replacement exists. Lower the target CAI, remove some protected sites, or change the GC target."),
          c("No codon table could be parsed", "The Kazusa page could not be retrieved or has changed format. Check the connection and try again."),
          c("Sequence must contain only A, C, G, T bases.", "Remove ambiguity codes, numbers and non-DNA characters from the primer design input."),
          c("primer_len must be >= overlap_len + min_unique", "Increase the primer length, or reduce the overlap or minimum unique length."),
          c("overlap_len must be 15-30 nt.", "Set the overlap length within the accepted range."),
          c("Sequence too short", "The sequence must be at least 2 \u00d7 primer length + overlap length nt. Use a shorter primer length or a longer sequence.")
        )
      ),
      p("Not every organism is under translational selection. Before relying on CAI-based",
        "optimization for a host, check that its codon usage shows distinct bias between the whole",
        "genome and highly expressed genes (Puigb\u00f2 et al., 2007)."),

      # ---------------------------------------------------------------- 6
      h3(id = "tut-refs", "6. References"),
      tags$ol(class = "refs",
        tags$li("Holcomb DD, et al. The Kazusa codon usage database, CoCoPUTs, and the value of up-to-date codon usage statistics. Infect Genet Evol. 2019;73:266\u2013268."),
        tags$li("Sharp PM, Li WH. The codon adaptation index \u2013 a measure of directional synonymous codon usage bias, and its potential applications. Nucleic Acids Res. 1987;15(3):1281\u20131295."),
        tags$li("Kreer C, et al. openPrimeR for multiplex amplification of highly diverse templates. J Immunol Methods. 2020;480:112752."),
        tags$li("Allawi HT, SantaLucia J. Nearest-neighbor thermodynamics of internal A\u00b7C mismatches in DNA: sequence dependence and pH effects. Biochemistry. 1998;37(26):9435\u20139444."),
        tags$li("Puigb\u00f2 P, Guzm\u00e1n E, Romeu A, Garcia-Vallv\u00e9 S. OPTIMIZER: a web server for optimizing the codon usage of DNA sequences. Nucleic Acids Res. 2007;35(suppl_2):W126\u2013W131."),
        tags$li("Sequeira AF, et al. Development of a gene synthesis platform for the efficient large scale production of small genes encoding animal toxins. BMC Biotechnol. 2016;16:86.")
      )
    )
  )
}
