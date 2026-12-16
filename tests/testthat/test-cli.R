# The CLI contract the pipeline depends on: `render_report.R --version` prints the bare
# version and nothing else, so Nextflow can use it directly in an `eval` version topic.
# It must answer without the R package stack, which is what makes it cheap per task.

render_report = file.path(repo_root, "bin", "render_report.R")

# Render work dirs (`._render_*`, unique per run) left in the directory the script ran from;
# dot-prefixed, hence all.files. Every abort below happens before one is created
render_work_dirs = function() list.files(getwd(), pattern = "^\\._render", all.files = TRUE,
                                         include.dirs = TRUE)

# An option line of the --help output (optparse prints "\t--flag=FLAG"). A plain substring
# test would let --embed-full-table stand in for --embed, and --pileup-mods for --pileup
has_flag = function(out, flag) any(grepl(paste0("^\\s*", flag, "(=|$)"), out))

test_that("--version prints the bare VERSION and exits 0", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--version"),
                                 stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), NULL)
  expect_equal(out, readLines(file.path(repo_root, "VERSION"), warn = FALSE)[1])
})

test_that("VERSION agrees with the conda recipe", {
  # The container workflow refuses to build when the git tag disagrees with VERSION;
  # this catches the other half, a recipe left behind by a release.
  version = readLines(file.path(repo_root, "VERSION"), warn = FALSE)[1]
  recipe  = readLines(file.path(repo_root, "recipe", "meta.yaml"), warn = FALSE)
  set_ver = grep('^\\{%\\s*set version', recipe, value = TRUE)
  expect_length(set_ver, 1)
  expect_equal(sub('.*"([^"]+)".*', "\\1", set_ver), version)
})

test_that("--help lists the flags the pipeline passes", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"),
                                 stdout = TRUE, stderr = TRUE))
  help = paste(out, collapse = "\n")
  for (flag in c("--sample-dir", "--sample-id", "--sex", "--reference",
                 "--gene-panel", "--gene-lists-dir", "--output", "--embed", "--run-mode",
                 "--fasta", "--tumour-bam", "--normal-bam", "--pileup", "--pileup-window",
                 "--pileup-max-reads", "--pileup-max-variants", "--pileup-max-mb", "--pileup-mods",
                 "--sv-views", "--sv-view-window", "--sv-view-max-reads", "--sv-view-max-mb",
                 "--title", "--png-quantise")) {
    expect_true(has_flag(out, flag), info = flag)
  }
  # The help names both accepted --embed values
  expect_true(grepl("slim | full", help, fixed = TRUE))
})

test_that("--embed rejects anything but slim or full, before any rendering", {
  d = tempfile("sample")
  dir.create(d)
  out = suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", "--embed", "bogus"),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--embed must be 'slim' or 'full'", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("--pileup-mods rejects anything but auto, none or a list of 5mC, 5hmC, 6mA, before any rendering", {
  d = tempfile("sample")
  dir.create(d)
  out = suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", "--pileup-mods", "bogus"),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--pileup-mods must be auto, none or a list of 5mC, 5hmC, 6mA", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
  # The values it accepts, in any case and order, as the codes build_pileups() reads
  expect_equal(pileup_mods_parse("AUTO"), "auto")
  expect_equal(pileup_mods_parse(" none "), "none")
  expect_equal(pileup_mods_parse("6ma,5MC"), c("m", "a"))
  expect_equal(pileup_mods_parse("5hmC"), "h")
  expect_null(pileup_mods_parse("5mC,auto"))
  expect_null(pileup_mods_parse(","))
})

test_that("--embed-full-table is documented and rejects anything but yes or no", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"),
                                 stdout = TRUE, stderr = TRUE))
  help = paste(out, collapse = "\n")
  expect_true(has_flag(out, "--embed-full-table"))
  expect_true(grepl("yes | no", help, fixed = TRUE))

  d = tempfile("sample")
  dir.create(d)
  out = suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", "--embed-full-table", "maybe"),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--embed-full-table must be 'yes' or 'no'", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("--png-quantise is documented and rejects anything but yes or no, before any rendering", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"),
                                 stdout = TRUE, stderr = TRUE))
  expect_true(has_flag(out, "--png-quantise"))

  d = tempfile("sample")
  dir.create(d)
  out = suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", "--png-quantise", "maybe"),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--png-quantise must be 'yes' or 'no'", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("--embed-full-table-max-mb is documented with its default and rejects a non-positive size", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"),
                                 stdout = TRUE, stderr = TRUE))
  help = paste(out, collapse = " ")
  expect_true(has_flag(out, "--embed-full-table-max-mb"))
  expect_true(grepl("(default: 5)", gsub("\\s+", " ", help), fixed = TRUE))

  d = tempfile("sample")
  dir.create(d)
  for (bad in c("0", "lots")) {
    out = suppressWarnings(system2("Rscript",
      c(render_report, "--sample-dir", d, "--sex", "male", "--embed-full-table-max-mb", bad),
      stdout = TRUE, stderr = TRUE))
    expect_equal(attr(out, "status"), 1L)
    expect_true(any(grepl("--embed-full-table-max-mb must be a number above 0", out, fixed = TRUE)))
  }
  expect_length(render_work_dirs(), 0)
})

test_that("--run-mode rejects anything but paired or tumour_only, before any rendering", {
  d = tempfile("sample")
  dir.create(d)
  out = suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", "--run-mode", "matched"),
    stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--run-mode must be 'paired' or 'tumour_only'", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("every R source file parses", {
  # bin/render_report.R is sourced by no unit test -- the helpers it calls are tested
  # directly -- so a syntax error in it survives a fully green suite and only surfaces at
  # render time. A v1.5.0 release candidate shipped exactly that: a top-level `if (...)`
  # with `else` on the following line, which R rejects.
  files = c(render_report,
            list.files(file.path(repo_root, "R"), pattern = "[.]R$",
                       recursive = TRUE, full.names = TRUE))
  expect_gt(length(files), 1)
  for (f in files) {
    expect_no_error(parse(f))
  }
})

test_that("--purity-spread-warn is documented with the report's default and validated", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"), stdout = TRUE, stderr = TRUE))
  help = paste(out, collapse = " ")
  expect_true(has_flag(out, "--purity-spread-warn"))
  expect_true(grepl(paste0("(default: ", PURITY_SPREAD_WARN, ")"), help, fixed = TRUE))
  d = tempfile("sample")
  dir.create(d)
  for (bad in c("abc", "0", "-0.1")) {
    out = suppressWarnings(system2("Rscript",
      c(render_report, "--sample-dir", d, "--sex", "male", "--purity-spread-warn", shQuote(bad)),
      stdout = TRUE, stderr = TRUE))
    expect_equal(attr(out, "status"), 1L, info = bad)
    expect_true(any(grepl("--purity-spread-warn must be a positive number", out, fixed = TRUE)), info = bad)
  }
  expect_length(render_work_dirs(), 0)
})

test_that("the --hmf-* flags are documented and validated before any rendering", {
  out = suppressWarnings(system2("Rscript", c(render_report, "--help"), stdout = TRUE, stderr = TRUE))
  help = paste(out, collapse = "\n")
  for (flag in c("--hmf-driver-panel", "--hmf-ensembl-data-dir", "--hmf-known-fusions",
                 "--hmf-hotspots", "--hmf-actionable-bed"))
    expect_true(has_flag(out, flag), info = flag)

  fx = file.path(repo_root, "tests", "fixtures", "hmf")
  d = tempfile("sample"); dir.create(d)
  run = function(...) suppressWarnings(system2("Rscript",
    c(render_report, "--sample-dir", d, "--sex", "male", ...), stdout = TRUE, stderr = TRUE))
  # A resource without the panel
  out = run("--hmf-known-fusions", file.path(fx, "known_fusion_data.38.csv"))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("needs --hmf-driver-panel", out, fixed = TRUE)))
  # The panel without the Ensembl cache
  out = run("--hmf-driver-panel", file.path(fx, "DriverGenePanel.38.tsv"))
  expect_true(any(grepl("needs --hmf-ensembl-data-dir", out, fixed = TRUE)))
  # A file that is not a driver panel
  out = run("--hmf-driver-panel", file.path(fx, "known_fusion_data.38.csv"),
            "--hmf-ensembl-data-dir", file.path(fx, "ensembl_data"))
  expect_true(any(grepl("does not look like an HMF DriverGenePanel", out, fixed = TRUE)))
  # A missing path
  out = run("--hmf-driver-panel", file.path(fx, "DriverGenePanel.38.tsv"),
            "--hmf-ensembl-data-dir", file.path(fx, "ensembl_data"), "--hmf-hotspots", tempfile())
  expect_true(any(grepl("--hmf-hotspots not found", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("HMF resources declaring another build than the report's abort before rendering", {
  fx = file.path(repo_root, "tests", "fixtures", "hmf")
  ens = tempfile("ensembl"); dir.create(ens)
  file.copy(list.files(file.path(fx, "ensembl_data"), full.names = TRUE), ens)
  writeLines("t2t", file.path(ens, "REFERENCE"))
  d = tempfile("sample"); dir.create(d)
  out = suppressWarnings(system2("Rscript", c(render_report, "--sample-dir", d, "--sex", "male",
    "--reference", "hg38", "--hmf-driver-panel", file.path(fx, "DriverGenePanel.38.tsv"),
    "--hmf-ensembl-data-dir", ens), stdout = TRUE, stderr = TRUE))
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("HMF resources: the HMF resources are on 't2t' and the report on 'hg38'", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

# An all-valid command line on an empty sample dir would go on to render (slow, and not a
# unit test). An unresolvable --gene-panel is the last abort before the render, so a run that
# stops on it has passed every check before it -- the way the cases below show a value is
# *accepted* without rendering anything.
run_cli = function(...) suppressWarnings(system2("Rscript",
  c(render_report, ...), stdout = TRUE, stderr = TRUE))
no_such_panel = c("--gene-panel", "no_such_panel_xyz")

test_that("--sex accepts male/female and XY/XX/M/F in any case, and rejects anything else", {
  d = tempfile("sample"); dir.create(d)
  for (bad in c("bogus", "unknown", "")) {
    out = run_cli("--sample-dir", d, "--sex", shQuote(bad))
    expect_equal(attr(out, "status"), 1L, info = bad)
    expect_true(any(grepl("--sex must be male or female", out, fixed = TRUE)), info = bad)
  }
  for (ok in c("male", "Female", "XY", "xx", "M", "f")) {
    out = run_cli("--sample-dir", d, "--sex", ok, no_such_panel)
    expect_equal(attr(out, "status"), 1L, info = ok)
    expect_false(any(grepl("--sex must be", out, fixed = TRUE)), info = ok)
    expect_true(any(grepl("--gene-panel not found", out, fixed = TRUE)), info = ok)
  }
  expect_length(render_work_dirs(), 0)
})

test_that("--reference is normalised and validated before anything is located", {
  d = tempfile("sample"); dir.create(d)
  for (bad in c("hg19", "grch37", "bogus")) {
    out = run_cli("--sample-dir", d, "--sex", "male", "--reference", bad)
    expect_equal(attr(out, "status"), 1L, info = bad)
    expect_true(any(grepl("--reference must be auto, t2t or hg38", out, fixed = TRUE)), info = bad)
    # Rejected before output discovery starts
    expect_false(any(grepl("Locating outputs", out, fixed = TRUE)), info = bad)
  }
  for (ok in c("GRCh38", "HG38", "CHM13", "T2T")) {
    out = run_cli("--sample-dir", d, "--sex", "male", "--reference", ok, no_such_panel)
    expect_equal(attr(out, "status"), 1L, info = ok)
    expect_false(any(grepl("--reference must be", out, fixed = TRUE)), info = ok)
    expect_true(any(grepl("--gene-panel not found", out, fixed = TRUE)), info = ok)
  }
  # "AUTO" reaches auto-detection rather than being taken for a reference name
  out = run_cli("--sample-dir", d, "--sex", "male", "--reference", "AUTO", no_such_panel)
  expect_true(any(grepl("Auto-detected reference", out, fixed = TRUE)))
  expect_true(any(grepl("--gene-panel not found", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("--output creates a missing directory up front, and aborts early when it cannot", {
  d = tempfile("sample"); dir.create(d)
  # A missing, nested directory is created before the render would start
  out_dir = file.path(tempfile("outdir"), "nested")
  out = run_cli("--sample-dir", d, "--sex", "male", "--output", file.path(out_dir, "r.html"),
                no_such_panel)
  expect_true(dir.exists(out_dir))
  expect_true(any(grepl("--gene-panel not found", out, fixed = TRUE)))
  # A directory that cannot be created (a regular file is in the way)
  blocker = tempfile("file"); file.create(blocker)
  args = c("--sample-dir", d, "--sex", "male", "--output", file.path(blocker, "r.html"))
  out = run_cli(args)
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("cannot create the output directory", out, fixed = TRUE)))
  expect_false(any(grepl("Locating outputs", out, fixed = TRUE)))
  # Errors go to stderr, not stdout
  out = suppressWarnings(system2("Rscript", c(render_report, args), stdout = TRUE, stderr = FALSE))
  expect_equal(attr(out, "status"), 1L)
  expect_false(any(grepl("ERROR", out, fixed = TRUE)))
  expect_length(render_work_dirs(), 0)
})

test_that("--sv-views and its caps are validated before any rendering", {
  d = tempfile("cli_"); dir.create(d)
  run = function(...) suppressWarnings(system2("Rscript", c(render_report, "--sample-dir", d, "--sex", "male", ...),
                                               stdout = TRUE, stderr = TRUE))
  out = run("--sv-views", "bogus")
  expect_equal(attr(out, "status"), 1L)
  expect_true(any(grepl("--sv-views must be one of auto, none, all", out, fixed = TRUE)))
  out = run("--sv-view-window", "5")
  expect_true(any(grepl("--sv-view-window must be a whole number between 200 and 50000", out, fixed = TRUE)))
  # an accepted value gets as far as the last abort before the render
  out = run("--sv-views", "none", "--gene-panel", "no_such_panel_xyz")
  expect_false(any(grepl("--sv-views must", out, fixed = TRUE)))
  expect_true(any(grepl("no_such_panel_xyz", out, fixed = TRUE)))
})
