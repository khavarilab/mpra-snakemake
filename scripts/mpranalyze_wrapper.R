
if (!interactive()) {
  dir.create(snakemake@params$out_dir, recursive = T)
  readr::write_rds(snakemake, file.path(snakemake@params$out_dir, "snakemake.rds"))
  log <- file(snakemake@log[[1]], open="wt")
  sink(log, type = "message")
  sink(log, type = "output")
} else {
  setwd(here::here(".test"))
  snakemake <- readr::read_rds("results/mpranalyze/full/snakemake.rds")
}

if (! "MPRAnalyze" %in% installed.packages()) {
	devtools::install_github("robinmeyers/MPRAnalyze", ref = "random-effects")
}

library(MPRAnalyze)
library(magrittr)
library(tidyverse)

source("lib/run_mpranalyze.R")


############ Parameters ###########

out_dir <- snakemake@params$out_dir
cores <- snakemake@threads

output <- snakemake@output$results
count_mat_csv <- snakemake@input$counts

analysis_config <- snakemake@config$mpranalyze[[snakemake@wildcards$analysis]]

sample_csv <- analysis_config$sample_csv
element_csv <- analysis_config$element_csv
group <- analysis_config$element_group
element_variables <- analysis_config$element_variables
sample_id <- analysis_config$sample_id
sample_variables <- analysis_config$sample_variables
variable_levels <- analysis_config$variable_levels

min_barcodes <- analysis_config$min_barcodes

dna_design <- as.formula(analysis_config$dna_design)
rna_design <- as.formula(analysis_config$rna_design)
reduced_design <- as.formula(analysis_config$reduced_design)
if ("random_effects" %in% names(analysis_config)) {
	random_effects <- analysis_config$random_effects	
} else {
	random_effects <- NULL
}


force_nested <- analysis_config$force_nested

#################################

dir.create(out_dir, recursive = T)

count_mat <- read_csv(count_mat_csv)
sample_metadata <- read_csv(sample_csv)
element_metadata <- read_csv(element_csv)

mpra_results <- run_mpranalyze(
	count_mat = count_mat,
	sample_metadata = sample_metadata,
	element_metadata = element_metadata,
	out_dir = out_dir,
	dna_design = dna_design,
	rna_design = rna_design,
	reduced_design = reduced_design,
	random_effects = random_effects,
	group = group,
	element_variables = element_variables,
	sample_id = sample_id,
	sample_variables = sample_variables,
	variable_levels = variable_levels,
	min_barcodes = min_barcodes,
	force_nested = force_nested,
	cores = cores
	)

write_csv(mpra_results, output)








