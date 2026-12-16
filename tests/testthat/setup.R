# Run from the repo root as Rscript -e 'testthat::test_dir("tests/testthat")'; test_dir() sets the
# working directory to tests/testthat, which is what repo_root below is derived from
library(testthat)
suppressPackageStartupMessages({
  library(data.table)
  library(htmltools)
})

# Absolute paths from the repo root, two levels above tests/testthat
repo_root = dirname(dirname(getwd()))
# The builtin panel helpers take the gene-lists directory itself (--gene-lists-dir),
# not the assets root, so tests share one path rather than recomputing it
gene_lists_root = file.path(repo_root, "assets", "gene_lists")
source(file.path(repo_root, "R/utils.R"))
source(file.path(repo_root, "R/references.R"))
source(file.path(repo_root, "R/parse_smallvariants.R"))
source(file.path(repo_root, "R/parse_severus.R"))
source(file.path(repo_root, "R/parse_padfoot.R"))
source(file.path(repo_root, "R/parse_ascat.R"))
# The breakend circos is drawn client-side now, so R/circos_bnd.R only selects and
# serialises data — no circlize, nothing to skip. R/circos.R needs circlize for the
# genome-wide plot, so it is not sourced here: test-circos.R sources it itself, behind
# skip_if_not_installed("circlize").
source(file.path(repo_root, "R/sections.R"))
# Every section module, in parse order (register_section() runs at source time, hence
# after R/sections.R); same helper as the setup chunk of templates/per_sample.qmd
for (f in section_files(file.path(repo_root, "R/sections"))) source(f)
source(file.path(repo_root, "R/key_findings.R"))
source(file.path(repo_root, "R/hmf.R"))
source(file.path(repo_root, "R/pileup.R"))
source(file.path(repo_root, "R/sv_view.R"))
source(file.path(repo_root, "R/genome_zoom.R"))
source(file.path(repo_root, "R/circos_bnd.R"))
