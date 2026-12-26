FROM rocker/r-ver:4.4.2

# System libraries needed by the R packages (httr, ggtree, ggplot2, DECIPHER, etc.)
RUN apt-get update && apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev libssl-dev libxml2-dev \
    libfontconfig1-dev libfreetype6-dev libharfbuzz-dev libfribidi-dev \
    libpng-dev libtiff5-dev libjpeg-dev libicu-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*

# CRAN packages
RUN R -e "install.packages(c('shiny','DT','httr','stringr','ggplot2','ape','BiocManager'))"

# Bioconductor packages
RUN R -e "BiocManager::install(c('Biostrings','DECIPHER','ggtree'), ask = FALSE, update = FALSE)"

# Fail the build early if any package did not install
RUN R -e "for (p in c('shiny','DT','Biostrings','httr','stringr','ggplot2','DECIPHER','ape','ggtree')) library(p, character.only = TRUE)"

WORKDIR /app
COPY . /app

EXPOSE 3838
CMD ["R", "-e", "shiny::runApp('/app', host = '0.0.0.0', port = 3838)"]
