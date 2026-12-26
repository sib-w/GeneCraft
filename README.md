# GeneCraft

A toolkit for codon optimization and overlapping primer design in de novo gene synthesis.
GeneCraft is a modular R Shiny application that integrates codon optimization and primer
design in a single interface.

## Run with Docker

```bash
docker build -t genecraft .
docker run --rm -p 3838:3838 genecraft
```

Then open http://localhost:3838 in a browser. An internet connection is required because
codon usage tables are retrieved from the Kazusa database.

## Run in R

Install the dependencies (shiny, DT, httr, stringr, ggplot2, ape, Biostrings, DECIPHER,
ggtree) and run:

```r
shiny::runApp()
```

## Citation

Authors. GeneCraft: an integrated toolkit for codon optimization and overlapping primer
design. Journal, Year. (Manuscript in preparation.)
