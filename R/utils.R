suppressPackageStartupMessages({
  library(data.table)
})

# Type-stable: fread() may read CHROM as integer and ifelse() on all-NA returns logical
ensure_chr_prefix = function(x) {
  x   = as.character(x)
  out = as.character(ifelse(startsWith(x, "chr"), x, paste0("chr", x)))
  out[is.na(x)] = NA_character_
  out
}

# Several keys in one pass over the Extra column: returns a named list of character vectors (NA where the key is absent). One split per row rather than one per row per key, which is what keeps the text path tractable with a dozen keys
extract_extra_keys = function(extra_vec, keys) {
  extra_vec = as.character(extra_vec)
  n = length(extra_vec)
  out = setNames(rep(list(rep(NA_character_, n)), length(keys)), keys)
  if (n == 0 || length(keys) == 0) return(out)

  pairs = strsplit(extra_vec, ";", fixed = TRUE)
  lens  = lengths(pairs)
  flat  = unlist(pairs, use.names = FALSE)
  row   = rep.int(seq_len(n), lens)
  eq    = regexpr("=", flat, fixed = TRUE)
  has   = eq > 0
  key   = substr(flat[has], 1L, eq[has] - 1L)
  val   = substr(flat[has], eq[has] + 1L, nchar(flat[has]))
  row   = row[has]
  for (k in keys) {
    hit = which(key == k)
    if (length(hit)) out[[k]][row[hit]] = val[hit]
  }
  out
}

# ---- Gene panels: plain lists (they round-trip through Quarto execute_params) of name, path, reference, has_coords, has_scopes, genes/genes_snv/genes_sv and, when has_coords, parallel chrom/start/end/interval_gene ----
#
# An optional `applies_to` column scopes each gene to one table ("snv" | "sv" | blank for
# both). `genes` stays the union; `genes_snv` and `genes_sv` are what the two tables match
# on, and the interval vectors hold the SV-scoped rows only — which is what scopes the
# whole coordinate path (panel_intervals, sv_panel_hits, bnd_panel_genes, the JS payload)
# without any of them knowing the column exists.

# Canonical reference names; a coordinate panel declares one and it is checked against the render
normalise_reference_name = function(x) {
  if (is.null(x) || length(x) != 1 || is.na(x) || !nzchar(trimws(x))) return(NA_character_)
  x = tolower(trimws(x))
  if (x %in% c("t2t", "chm13", "chm13v2", "chm13v2.0", "t2t-chm13", "t2t-chm13v2",
               "t2t-chm13v2.0")) return("t2t")
  if (x %in% c("hg38", "grch38", "hg38-noalt")) return("hg38")
  x
}

# Reference suffix of a builtin panel filename; list(name, reference), reference NA if unsuffixed
.split_panel_filename = function(path) {
  stem  = tools::file_path_sans_ext(basename(path))
  parts = strsplit(stem, ".", fixed = TRUE)[[1]]
  if (length(parts) >= 2) {
    ref = normalise_reference_name(parts[length(parts)])
    if (!is.na(ref) && ref %in% c("t2t", "hg38"))
      return(list(name = paste(parts[-length(parts)], collapse = "."), reference = ref))
  }
  list(name = stem, reference = NA_character_)
}

# Read the leading "#" comment block of a panel TSV (may declare "# reference: hg38")
.panel_header = function(path) {
  lines = readLines(path, warn = FALSE)
  n_comment = 0L
  declared  = NA_character_
  for (ln in lines) {
    if (!startsWith(ln, "#")) break
    n_comment = n_comment + 1L
    m = regmatches(ln, regexpr("^#\\s*reference\\s*:\\s*\\S+", ln))
    if (length(m) > 0) declared = sub("^#\\s*reference\\s*:\\s*", "", m)
  }
  list(n_comment = n_comment, reference = declared)
}

# Normalise the optional `applies_to` column to "both" | "snv" | "sv", one per row of the
# panel. Blank (or NA) is "both", so a column of mostly-empty cells reads the way it looks.
# An unrecognised value is an error rather than a silent default: the whole point of
# resolve_gene_panel()'s strictness is that a typo must not quietly change what is filtered.
.panel_scope = function(col, genes, path) {
  v = tolower(trimws(as.character(col)))
  v[is.na(v)] = ""
  out = rep(NA_character_, length(v))
  out[v %in% c("", "both", "all")]       = "both"
  out[v %in% c("snv", "small", "snv/indel", "smallvariant", "smallvariants")] = "snv"
  out[v %in% c("sv", "structural")]      = "sv"
  if (anyNA(out)) {
    bad = which(is.na(out))
    stop("Gene panel ", path, " has unrecognised applies_to value(s): ",
         paste(sprintf("'%s' (%s)", v[bad], genes[bad])[seq_len(min(5, length(bad)))],
               collapse = ", "),
         if (length(bad) > 5) paste0(" (and ", length(bad) - 5L, " more)") else "",
         ". Use 'snv', 'sv', or leave blank for both.")
  }
  out
}

# Normalise the optional `role` column to "oncogene" | "tsg" | "both" | "", one per row.
# Blank/NA is "" (no role declared). Like applies_to, an unrecognised value is an error.
.panel_role = function(col, genes, path) {
  v = tolower(trimws(as.character(col)))
  v[is.na(v)] = ""
  v = gsub("[[:space:]_-]+", " ", v)
  out = rep(NA_character_, length(v))
  out[v %in% c("", "na", "none")]                                        = ""
  out[v %in% c("og", "oncogene", "onc")]                                 = "oncogene"
  out[v %in% c("tsg", "tumour suppressor", "tumor suppressor",
               "tumour suppressor gene", "tumor suppressor gene")]       = "tsg"
  out[v %in% c("both", "og/tsg", "tsg/og", "og / tsg", "tsg / og",
               "oncogene/tsg", "tsg/oncogene")]                          = "both"
  if (anyNA(out)) {
    bad = which(is.na(out))
    stop("Gene panel ", path, " has unrecognised role value(s): ",
         paste(sprintf("'%s' (%s)", v[bad], genes[bad])[seq_len(min(5, length(bad)))],
               collapse = ", "),
         if (length(bad) > 5) paste0(" (and ", length(bad) - 5L, " more)") else "",
         ". Use 'OG'/'oncogene', 'TSG'/'tumour suppressor', 'both' ('OG/TSG'), or leave blank.")
  }
  out
}

# Load a gene panel TSV: `gene` column required; chrom/start/end all-or-nothing; a coordinate panel declaring another reference errors, one declaring none loads as ""
#
# Fields added in v2 (all additive — a panel without these columns loads as before):
#   has_roles, role_gene / role   parallel vectors over genes with a NON-EMPTY role, one entry
#                                 per gene (first non-empty role wins); empty when no `role`
#                                 column. role ∈ "oncogene" | "tsg" | "both". See panel_roles().
#   all_chrom / all_start / all_end / all_gene
#                                 every row with valid coordinates REGARDLESS of applies_to
#                                 (the interval vectors above stay SV-scoped); empty for a
#                                 symbol-only panel. See panel_gene_intervals(panel, "all").
# Empty vectors come back as NULL / list() after the Quarto execute_params YAML round trip,
# so consumers must unlist() every vector field.
load_gene_panel = function(path, reference = NULL) {
  if (!file.exists(path)) stop("Gene panel file not found: ", path)

  hdr = .panel_header(path)
  dt = tryCatch(
    fread(path, header = TRUE, sep = "\t", fill = TRUE, skip = hdr$n_comment),
    error = function(e) fread(path, header = FALSE, sep = "\t", fill = TRUE,
                              skip = hdr$n_comment)
  )
  if (nrow(dt) == 0 && ncol(dt) == 0) stop("Gene panel file is empty: ", path)

  # copy(): setnames() rewrites the names vector in place
  orig_names = copy(names(dt))
  setnames(dt, tolower(names(dt)))
  setnames(dt, old = c("chr", "chromosome"), new = c("chrom", "chrom"), skip_absent = TRUE)

  if ("gene" %in% names(dt)) {
    genes = as.character(dt[["gene"]])
  } else if (ncol(dt) == 1) {
    # Headerless one-column list: fread consumed the first symbol as the column name, put it back
    genes = c(orig_names[1], as.character(dt[[1]]))
  } else {
    genes = as.character(dt[[1]])
  }
  genes = trimws(genes)
  keep  = nzchar(genes) & !is.na(genes) & genes != "-"

  # Which table each gene filters. Absent column, or a blank cell, means both — so every
  # panel written before this column existed is unaffected.
  scope = if ("applies_to" %in% names(dt))
            .panel_scope(dt[["applies_to"]], genes, path) else rep("both", length(genes))
  snv_rows = keep & scope %in% c("both", "snv")
  sv_rows  = keep & scope %in% c("both", "sv")

  coord_cols = c("chrom", "start", "end")
  present    = intersect(coord_cols, names(dt))
  if (length(present) > 0 && length(present) < 3) {
    stop("Gene panel ", path, " carries coordinate column(s) ",
         paste(present, collapse = ", "), " but not all of ",
         paste(coord_cols, collapse = ", "),
         ". Supply all three, or none for symbol-only matching.")
  }
  # A panel whose every row is `snv`-scoped has nothing to match SVs on, coordinate
  # columns or not, so it is not in coordinate mode.
  has_coords = length(present) == 3 && any(sv_rows)

  # A `reference` column is an alternative to the "# reference:" comment line.
  declared = hdr$reference
  if (is.na(declared) && "reference" %in% names(dt)) {
    vals = unique(trimws(as.character(dt[["reference"]])))
    vals = vals[nzchar(vals) & !is.na(vals)]
    if (length(vals) > 1)
      stop("Gene panel ", path, " declares more than one reference: ",
           paste(vals, collapse = ", "))
    if (length(vals) == 1) declared = vals
  }
  declared_norm = normalise_reference_name(declared)
  want          = normalise_reference_name(reference)

  # Only coordinate panels are reference-specific; a symbol-only panel is agnostic.
  if (has_coords && !is.na(declared_norm) && !is.na(want) && declared_norm != want) {
    stop("Gene panel ", path, " declares reference '", declared_norm,
         "' but the report is being rendered against '", want,
         "'. Panel coordinates are only valid for the reference they were built on.")
  }

  out = list(
    name       = .split_panel_filename(path)$name,
    path       = path,
    reference  = if (is.na(declared_norm)) "" else declared_norm,
    has_coords = has_coords,
    has_scopes = "applies_to" %in% names(dt),
    # The union, kept so every reader predating the scope column still sees one gene set
    genes      = unique(genes[keep]),
    genes_snv  = unique(genes[snv_rows]),
    genes_sv   = unique(genes[sv_rows])
  )

  if (has_coords) {
    # nzchar() on the *raw* column, before ensure_chr_prefix(): that turns "" into "chr",
    # which is nzchar, so prefixing first would let a blank chromosome through
    chrom_raw = trimws(as.character(dt[["chrom"]]))
    start = suppressWarnings(as.integer(dt[["start"]]))
    end   = suppressWarnings(as.integer(dt[["end"]]))
    # Only rows that can match an SV need coordinates; an `snv` row is matched on its
    # symbol alone and may leave them blank.
    bad   = sv_rows & (is.na(chrom_raw) | !nzchar(chrom_raw) | is.na(start) | is.na(end))
    if (any(bad))
      stop("Gene panel ", path, " has missing or non-numeric coordinates for: ",
           paste(utils::head(genes[bad], 5), collapse = ", "),
           if (sum(bad) > 5) paste0(" (and ", sum(bad) - 5L, " more)") else "",
           ". Only rows with applies_to = 'snv' may leave them blank.")
    # Intervals are the SV-scoped rows only, which is what scopes every coordinate
    # consumer — panel_intervals(), sv_panel_hits(), bnd_panel_genes(), the JS payload
    out$chrom = ensure_chr_prefix(chrom_raw[sv_rows])
    out$start = start[sv_rows]
    out$end   = end[sv_rows]
    # `genes` is deduplicated; the interval vectors are not (one symbol can carry several loci)
    out$interval_gene = genes[sv_rows]
  }

  # Every row with usable coordinates, whatever its applies_to — for consumers that place
  # genes on the genome rather than match SVs (gene-level copy number, overview). Invalid
  # rows are skipped here; only SV-scoped rows are required to carry coordinates (above).
  out$all_chrom = character(0)
  out$all_start = integer(0)
  out$all_end   = integer(0)
  out$all_gene  = character(0)
  if (length(present) == 3) {
    chrom_raw = trimws(as.character(dt[["chrom"]]))
    start = suppressWarnings(as.integer(dt[["start"]]))
    end   = suppressWarnings(as.integer(dt[["end"]]))
    ok = keep & !is.na(chrom_raw) & nzchar(chrom_raw) & !is.na(start) & !is.na(end)
    out$all_chrom = ensure_chr_prefix(chrom_raw[ok])
    out$all_start = start[ok]
    out$all_end   = end[ok]
    out$all_gene  = genes[ok]
  }

  # Optional per-gene role (oncogene / tsg / both); only genes with a declared role are listed
  out$has_roles = "role" %in% names(dt)
  out$role_gene = character(0)
  out$role      = character(0)
  if (out$has_roles) {
    role = .panel_role(dt[["role"]], genes, path)
    has  = keep & nzchar(role)
    rg   = genes[has]
    first = !duplicated(rg)
    out$role_gene = rg[first]
    out$role      = role[has][first]
  }

  out
}

# Panel intervals as a keyed data.table, or NULL for a symbol-only panel. Genes upper-cased, as every JS consumer compares them
panel_intervals = function(panel) {
  if (is.null(panel) || !isTRUE(panel$has_coords)) return(NULL)
  dt = data.table(gene  = toupper(as.character(panel$interval_gene)),
                  chrom = as.character(panel$chrom),
                  start = as.integer(panel$start),
                  end   = as.integer(panel$end))
  setkey(dt, chrom, start, end)
  dt
}

# Panel gene intervals as an (unkeyed) data.table(chrom, start, end, gene); zero rows when the
# panel carries none. scope "sv" = the SV-scoped intervals panel_intervals() uses (only when
# has_coords); "all" = every row with valid coordinates regardless of applies_to. unlist()
# throughout: the panel may have come through the execute_params YAML round trip.
panel_gene_intervals = function(panel, scope = c("sv", "all")) {
  scope = match.arg(scope)
  empty = data.table(chrom = character(), start = integer(), end = integer(),
                     gene = character())
  if (is.null(panel)) return(empty)
  f = if (scope == "sv") {
    if (!isTRUE(as.logical(unlist(panel$has_coords)))) return(empty)
    c("chrom", "start", "end", "interval_gene")
  } else c("all_chrom", "all_start", "all_end", "all_gene")
  v = lapply(f, function(k) unlist(panel[[k]], use.names = FALSE))
  if (length(v[[1]]) == 0) return(empty)
  data.table(chrom = as.character(v[[1]]), start = as.integer(v[[2]]),
             end = as.integer(v[[3]]), gene = as.character(v[[4]]))
}

# Declared roles of a panel as data.table(gene, role), zero rows when it declares none
panel_roles = function(panel) {
  g = as.character(unlist(panel$role_gene, use.names = FALSE))
  r = as.character(unlist(panel$role, use.names = FALSE))
  if (length(g) == 0 || length(g) != length(r))
    return(data.table(gene = character(), role = character()))
  data.table(gene = g, role = r)
}

# One role per gene over `panels` (a list of panel lists; non-lists are skipped):
# data.table(gene (upper), role). Panels that disagree (oncogene in one, tsg in another) give
# "both", which applies no tier adjustment in the key findings. Shared by the key findings
# (kf_gene_roles()) and the table columns (table_gene_roles()), so both read one rule
gene_roles = function(panels) {
  empty = data.table(gene = character(), role = character())
  r = rbindlist(c(list(empty), lapply(panels, function(p) if (is.list(p)) panel_roles(p))))
  if (nrow(r) == 0) return(empty)
  r = r[nzchar(role) & !is.na(role)]
  r[, gene := toupper(gene)]
  r[, .(role = if (uniqueN(role) == 1) role[1] else "both"), by = gene]
}

# Role code ("oncogene" | "tsg" | "both") of each gene in a gene_roles() table; "" when none
role_of = function(genes, roles) {
  out = roles$role[match(toupper(genes), roles$gene)]
  out[is.na(out)] = ""
  out
}

# How a role code reads wherever a role is printed (overview, variant tables)
ROLE_LABELS = c(oncogene = "oncogene", tsg = "TSG", both = "oncogene/TSG")

# Display label per role code; NA, "" and an unknown code read "". Vectorised, unnamed
role_label = function(x) {
  out = unname(ROLE_LABELS[as.character(x)])
  out[is.na(out)] = ""
  out
}

# Is this the gene list built from --hmf-driver-panel? bin/render_report.R sets `hmf = TRUE`
# on it, and the flag survives the execute_params YAML round trip
is_hmf_panel = function(p) is.list(p) && isTRUE(as.logical(unlist(p$hmf)))

# Roles for the table columns (small-variant `role`, window.GENE_ROLES): the curated lists
# merged by gene_roles(), then the HMF-built list filling only genes no curated list gives a
# role. HMF's catalogue never overrides or blends into a curated call (a curated oncogene that
# HMF calls TSG stays oncogene, not "both"). Unlike build_findings(), this does not depend on
# whether HMF loaded: the key findings use the HMF list's rows instead of its roles, the tables
# only label genes. The overview keeps its curated-only table, so tiers are unaffected
table_gene_roles = function(panels) {
  if (is.null(panels) || length(panels) == 0) return(gene_roles(list()))
  panels = panels[vapply(panels, is.list, logical(1))]
  hmf = vapply(panels, is_hmf_panel, logical(1))
  curated = gene_roles(panels[!hmf])
  fill = gene_roles(panels[hmf])
  rbind(curated, fill[!gene %in% curated$gene])
}

# Is a --gene-panel argument the "no filtering" sentinel?
is_no_gene_panel = function(panel_arg) {
  is.null(panel_arg) || length(panel_arg) != 1 || is.na(panel_arg) ||
    identical(tolower(trimws(panel_arg)), "none")
}

# Path of a builtin panel, preferring the `reference`-specific variant; NULL if none
builtin_panel_path = function(gene_lists_dir, name, reference = NULL) {
  ref = normalise_reference_name(reference)
  candidates = c(if (!is.na(ref)) file.path(gene_lists_dir, paste0(name, ".", ref, ".tsv")),
                 file.path(gene_lists_dir, paste0(name, ".tsv")))
  hit = candidates[file.exists(candidates)]
  if (length(hit) > 0) hit[1] else NULL
}

# Resolve a --gene-panel arg: "none", a builtin name, or a TSV path; anything else errors
resolve_gene_panel = function(panel_arg, gene_lists_dir, reference = NULL) {
  if (is_no_gene_panel(panel_arg)) return(NULL)
  builtin = builtin_panel_path(gene_lists_dir, panel_arg, reference)
  if (!is.null(builtin)) return(load_gene_panel(builtin, reference))
  if (file.exists(panel_arg)) return(load_gene_panel(panel_arg, reference))
  stop("Gene panel not found (tried builtin '", panel_arg, "' and as file path)")
}

# Load all builtin panels, resolving reference-specific files to one entry and skipping panels not shipped for this reference
load_all_gene_panels = function(gene_lists_dir, reference = NULL) {
  tsv_files = Sys.glob(file.path(gene_lists_dir, "*.tsv"))
  if (length(tsv_files) == 0) return(list())

  meta = lapply(tsv_files, .split_panel_filename)
  ref  = normalise_reference_name(reference)

  panels = list()
  for (nm in unique(vapply(meta, `[[`, character(1), "name"))) {
    idx  = which(vapply(meta, `[[`, character(1), "name") == nm)
    refs = vapply(meta[idx], function(m) m$reference, character(1))
    pick = if (!is.na(ref) && any(refs == ref, na.rm = TRUE)) idx[which(refs == ref)[1]]
           else if (any(is.na(refs))) idx[which(is.na(refs))[1]]
           else NA_integer_
    if (is.na(pick)) {
      message("Gene panel '", nm, "' ships only for reference(s) ",
              paste(unique(refs), collapse = ", "), " — not offered for ",
              if (is.na(ref)) "an unknown reference" else ref)
      next
    }
    p = tryCatch(load_gene_panel(tsv_files[pick], reference),
      error = function(e) {
        message("Skipping gene panel '", nm, "': ", conditionMessage(e)); NULL })
    if (!is.null(p)) { p$builtin = TRUE; panels[[nm]] = p }
  }
  panels
}

# Display label of a panel key: a builtin's name capitalised ("lymphoid" -> "Lymphoid"), a
# user list's file stem as given. Vectorised over `keys`; `panels` is the named panel list
panel_label = function(keys, panels = list()) {
  keys = as.character(keys)
  builtin = vapply(keys, function(k) nzchar(k) && isTRUE(as.logical(unlist(panels[[k]]$builtin))),
                   logical(1), USE.NAMES = FALSE)
  ifelse(builtin & nzchar(keys), paste0(toupper(substr(keys, 1, 1)), substr(keys, 2, nchar(keys))), keys)
}

# Non-colliding key for a user panel: the first collision gets "-custom", further ones are numbered
unique_panel_name = function(nm, taken) {
  if (!(nm %in% taken)) return(nm)
  cand = paste0(nm, "-custom")
  i = 1L
  while (cand %in% taken) {
    i = i + 1L
    cand = paste0(nm, "-custom", i)
  }
  cand
}

# Pull every occurrence of a repeatable flag out of argv (optparse has no action="append"); accepts `--flag value` and `--flag=value`
extract_repeated_option = function(args, flag) {
  args = as.character(args)
  vals = character(0)
  rest = character(0)
  i = 1L
  while (i <= length(args)) {
    a = args[i]
    if (identical(a, flag)) {
      if (i == length(args)) stop(flag, " requires a value")
      vals = c(vals, args[i + 1L])
      i = i + 2L
    } else if (startsWith(a, paste0(flag, "="))) {
      vals = c(vals, substring(a, nchar(flag) + 2L))
      i = i + 1L
    } else {
      rest = c(rest, a)
      i = i + 1L
    }
  }
  list(values = vals, rest = rest)
}

# Default --embed-full-table-max-mb: the largest sidecar (MiB, gzipped) embedded in the HTML.
# At ~17-20 bytes per variant it holds ~250-300k variants and adds up to ~6.7 MB of base64
FULL_TABLE_EMBED_MAX_MB = 5

# A positive size in MB from the CLI; NA when not a finite number above 0
parse_positive_mb = function(x) {
  if (is.null(x) || length(x) != 1 || is.na(x)) return(NA_real_)
  v = suppressWarnings(as.numeric(trimws(as.character(x))))
  if (is.na(v) || !is.finite(v) || v <= 0) NA_real_ else v
}

# A yes/no CLI value (yes|no, true|false, 1|0; case-insensitive) as TRUE/FALSE; NA when unrecognised
parse_yes_no = function(x) {
  if (is.null(x) || length(x) != 1 || is.na(x)) return(NA)
  v = tolower(trimws(as.character(x)))
  if (v %in% c("yes", "true", "1")) return(TRUE)
  if (v %in% c("no", "false", "0")) return(FALSE)
  NA
}

# ---- Small JS serialisation helpers: the R table and the JS indexing it are generated from the same object ----

# JS string literal, safe in an inline <script> and as JSON (\, ", controls, U+2028/9 and "<" escaped); NA -> "NA", js_string() gives null
js_quote = function(x) {
  x = as.character(x)
  x = gsub("\\", "\\\\", x, fixed = TRUE)
  x = gsub('"', '\\"', x, fixed = TRUE)
  x = gsub("<", "\\u003c", x, fixed = TRUE)
  # Fixed-string passes, not a regex class: PCRE runs byte-wise on unmarked (ASCII) input and rejects \x{2028}
  for (cp in c(1:31, 0x2028, 0x2029)) {
    ch = intToUtf8(cp)
    if (any(grepl(ch, x, fixed = TRUE))) x = gsub(ch, sprintf("\\u%04x", cp), x, fixed = TRUE)
  }
  paste0('"', x, '"')
}

# {"col":0,"other":1} — column name to zero-based index, for a rownames=FALSE DT.
js_col_index_map = function(nms) {
  if (length(nms) == 0) return("{}")
  paste0("{", paste0(js_quote(nms), ":", seq_along(nms) - 1L, collapse = ","), "}")
}

# One JS number literal per element, 15 significant digits; element-wise so format() cannot pad or switch to scientific notation
js_num = function(x) {
  vapply(x, function(v) {
    if (is.na(v)) "null" else format(v, digits = 15, scientific = FALSE, trim = TRUE)
  }, character(1), USE.NAMES = FALSE)
}

.js_cell = function(v) if (is.numeric(v)) js_num(v) else ifelse(is.na(v), "null", js_quote(v))

# JS array literal from an atomic vector (numbers bare, NA as null); hand-written to avoid a jsonlite dependency
js_vec = function(x) {
  if (length(x) == 0) return("[]")
  paste0("[", paste(.js_cell(x), collapse = ","), "]")
}

# JS array of arrays, one per row of `dt`, columns in `cols` order (row-major to keep the payload small)
js_rows = function(dt, cols) {
  if (is.null(dt) || nrow(dt) == 0) return("[]")
  cells = lapply(cols, function(cl) .js_cell(dt[[cl]]))
  rows = do.call(paste, c(cells, sep = ","))
  paste0("[[", paste(rows, collapse = "],["), "]]")
}

# js_quote() with NA as null, for text that may be missing
js_string = function(x) {
  x = as.character(x)
  out = js_quote(x)
  out[is.na(x)] = "null"
  out
}

# JS object literal {"KEY":"value",...} from parallel character vectors, both sides through
# js_string(); "{}" when empty. A later duplicate key wins, as in JS itself
js_object = function(keys, values) {
  if (length(keys) == 0) return("{}")
  stopifnot(length(keys) == length(values))
  paste0("{", paste0(js_string(keys), ":", js_string(values), collapse = ","), "}")
}

# Details-panel groups (snv_detail_groups() and its SV twin) as the JS literal
# assets/js/row_details.js reads: [{"label":..,"columns":[{"name":..,"label":..},..]},..].
# Through js_string(), since a label may be anything; "[]" when there is no group
detail_groups_js = function(groups) {
  if (is.null(groups) || length(groups) == 0) return("[]")
  ents = vapply(groups, function(g) {
    cols = g$columns
    cs = if (is.null(cols) || nrow(cols) == 0) "" else
      paste0("{\"name\":", js_string(cols$name), ",\"label\":", js_string(cols$label), "}", collapse = ",")
    paste0("{\"label\":", js_string(g$label), ",\"columns\":[", cs, "]}")
  }, character(1))
  paste0("[", paste(ents, collapse = ","), "]")
}

# The host assets/js/row_details.js fills for the table whose widget id is `table_id`, placed
# directly under that table. Found by its data-table attribute, so it needs no id of its own
row_details_panel = function(table_id) {
  htmltools::tags$section(class = "row-details", `data-table` = table_id, hidden = NA,
                          `aria-live` = "polite", `aria-label` = "Row details")
}

# DT disables the filter box of a character column holding one distinct value, as a render column storing "" does
dt_enable_filter = function(filter_html, col0) {
  if (is.null(filter_html) || length(col0) != 1 || is.na(col0)) return(filter_html)
  starts = gregexpr("<td\\b", filter_html, perl = TRUE)[[1]]
  if (starts[1] < 0 || col0 < 0 || col0 >= length(starts)) return(filter_html)
  from = starts[col0 + 1L]
  to = if (col0 + 2L <= length(starts)) starts[col0 + 2L] - 1L else nchar(filter_html)
  cell = sub("(<input\\b[^>]*?)\\s+disabled(=\"[^\"]*\")?", "\\1", substr(filter_html, from, to), perl = TRUE)
  paste0(substr(filter_html, 1L, from - 1L), cell, substr(filter_html, to + 1L, nchar(filter_html)))
}

# VEP impact severity order, as used by the styleEqual() palettes
IMPACT_LEVELS = c("HIGH", "MODERATE", "LOW", "MODIFIER")

# Distinct-value bounds for offering a dropdown; outside them a column keeps its text filter
FACET_MIN_VALUES = 2L
FACET_MAX_VALUES = 200L

# Distinct values with row counts for the tickbox column filters (assets/js/facet_filter.js): `seps` splits a column into tokens, `levels` fixes value order; returns a JS object literal {col: {sep, values: [[value, n], ...]}} with null as the "(none)" bucket. Columns absent or outside the FACET_*_VALUES bounds are omitted with a message
js_facet_defs = function(dt, cols, seps = character(0), levels = list()) {
  if (is.null(dt) || nrow(dt) == 0 || length(cols) == 0) return("{}")
  entries = character(0)

  for (nm in cols) {
    if (!nm %in% names(dt)) {
      message("Facet column '", nm, "' is not in the table - no value filter for it.")
      next
    }
    sp = if (nm %in% names(seps)) seps[[nm]] else NA_character_
    v  = as.character(dt[[nm]])

    if (!is.na(sp) && nzchar(sp)) {
      lst  = strsplit(v, sp, fixed = TRUE)
      lens = lengths(lst)
      # A cell that splits into nothing at all still contributes its row to the NA bucket.
      lst[lens == 0L] = NA_character_
      d = data.table(row = rep.int(seq_along(v), pmax(lens, 1L)),
                     tok = trimws(unlist(lst, use.names = FALSE)))
      d = unique(d, by = c("row", "tok"))   # "a,a" counts its row once
    } else {
      d = data.table(row = seq_along(v), tok = trimws(v))
    }
    d[is.na(tok) | !nzchar(tok), tok := NA_character_]

    cnt   = d[, .N, by = tok]
    n_val = nrow(cnt[!is.na(tok)])
    if (n_val < FACET_MIN_VALUES || n_val > FACET_MAX_VALUES) {
      message("Facet column '", nm, "': ", n_val,
              " distinct value(s) - keeping the plain text filter.")
      next
    }

    # Fixed levels first, then descending count, then alphabetical; the NA bucket sorts last
    lv   = intersect(as.character(levels[[nm]]), cnt$tok[!is.na(cnt$tok)])
    rank = ifelse(is.na(cnt$tok), length(lv) + 2L,
                  ifelse(cnt$tok %in% lv, match(cnt$tok, lv), length(lv) + 1L))
    cnt  = cnt[order(rank, -N, tok)]

    vals = sprintf("[%s,%s]",
                   ifelse(is.na(cnt$tok), "null", js_quote(cnt$tok)),
                   js_num(cnt$N))
    entries = c(entries,
                sprintf('%s:{"sep":%s,"values":[%s]}',
                        js_quote(nm),
                        if (is.na(sp) || !nzchar(sp)) "null" else js_quote(sp),
                        paste(vals, collapse = ",")))
  }

  paste0("{", paste(entries, collapse = ","), "}")
}

# Path relative to --sample-dir, for provenance lines. Lexical on purpose: normalizePath()
# would resolve the pipeline's staged symlinks out of the sample directory. Vectorised;
# a path outside it, or without a root, is returned as given
sample_rel_path = function(p, root) {
  if (is.null(p)) return(p)
  p = as.character(p)
  if (is.null(root) || length(root) == 0 || is.na(root[1]) || !nzchar(root[1])) return(p)
  root = sub("/+$", "", as.character(root[1]))
  inside = !is.na(p) & startsWith(p, paste0(root, "/"))
  p[inside] = sub("^/+", "", substring(p[inside], nchar(root) + 2L))
  p
}

# Format a number for human-readable display
fmt_bp = function(x) {
  x = as.numeric(x)
  ifelse(abs(x) >= 1e6, paste0(round(x / 1e6, 1), " Mb"),
    ifelse(abs(x) >= 1e3, paste0(round(x / 1e3, 1), " kb"),
      paste0(x, " bp")))
}

# pngquant is lossy: its output is kept only at PNG_QUANT_FLOOR or better and smaller, else the original bytes
PNG_QUANT_FLOOR   = 95
PNG_QUANT_TIMEOUT = 120 # seconds per image; the widest CoRAL plot (27,000 px) took 3.3 s
PNG_QUANT = new.env()
png_quantise_reset = function(enabled = TRUE) {
  PNG_QUANT$enabled = isTRUE(enabled)
  PNG_QUANT$n = 0L
  PNG_QUANT$n_quantised = 0L
  PNG_QUANT$bytes_in = 0
  PNG_QUANT$bytes_out = 0
  invisible(NULL)
}
png_quantise_reset()

# The bytes embed_png() embeds for `path`: pngquant's output, or the file's own bytes
png_quantised_bytes = function(path) {
  orig = readBin(path, "raw", n = file.size(path))
  out  = orig
  bin  = if (isTRUE(PNG_QUANT$enabled)) Sys.which("pngquant") else ""
  if (nzchar(bin) && length(orig) > 0) {
    tmp = tempfile(fileext = ".png")
    on.exit(unlink(tmp), add = TRUE)
    status = tryCatch(suppressWarnings(system2(bin,
      c(sprintf("--quality=%d-100", as.integer(PNG_QUANT_FLOOR)), "--nofs", "--strip",
        "--skip-if-larger", "--output", shQuote(tmp), "--", shQuote(path)),
      stdout = FALSE, stderr = FALSE, timeout = PNG_QUANT_TIMEOUT)),
      error = function(e) NA_integer_)
    size = if (file.exists(tmp)) file.size(tmp) else NA
    if (identical(as.integer(status), 0L) && !is.na(size) && size > 0 && size < length(orig)) {
      out = readBin(tmp, "raw", n = size)
      PNG_QUANT$n_quantised = PNG_QUANT$n_quantised + 1L
    }
  }
  PNG_QUANT$n = PNG_QUANT$n + 1L
  PNG_QUANT$bytes_in  = PNG_QUANT$bytes_in + length(orig)
  PNG_QUANT$bytes_out = PNG_QUANT$bytes_out + length(out)
  out
}

# cat() to stderr, not message(): knitr swallows message() in chunks run with message = FALSE
png_quantise_log = function() {
  if (!isTRUE(PNG_QUANT$enabled) || PNG_QUANT$n == 0L) return(invisible(NULL))
  mb = function(b) sprintf("%.2f MB", b / 1e6)
  cat(sprintf("PNG figures: %d of %d palette-quantised with pngquant (quality floor %d), %s -> %s (%s saved)\n",
              PNG_QUANT$n_quantised, PNG_QUANT$n, as.integer(PNG_QUANT_FLOOR), mb(PNG_QUANT$bytes_in),
              mb(PNG_QUANT$bytes_out), mb(PNG_QUANT$bytes_in - PNG_QUANT$bytes_out)), file = stderr())
  invisible(NULL)
}

# c(width, height) from a PNG's IHDR chunk; NA_real_ twice for a missing, short or non-PNG file
png_dims = function(path) {
  na = c(NA_real_, NA_real_)
  if (is.null(path) || length(path) != 1 || is.na(path) || !file.exists(path) || dir.exists(path)) return(na)
  b = tryCatch(suppressWarnings(readBin(path, "raw", n = 24L)), error = function(e) raw(0))
  sig = as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a))
  if (length(b) < 24L || !identical(b[1:8], sig) || !identical(b[13:16], charToRaw("IHDR"))) return(na)
  u32 = function(x) sum(as.numeric(x) * 256^(3:0))
  c(u32(b[17:20]), u32(b[21:24]))
}

# Embed a PNG as a framed figure (.report-figure in report.scss) with an optional caption.
# `class` is added to the figure; `img_attrs` (a named list) to the <img>
embed_png = function(path, max_width = "900px", caption = NULL, class = NULL, img_attrs = NULL) {
  if (is.null(path) || !file.exists(path)) return(NULL)
  b64 = base64enc::base64encode(png_quantised_bytes(path))
  htmltools::tags$figure(
    class = paste(c("report-figure", class), collapse = " "),
    do.call(htmltools::tags$img, c(list(
      src   = paste0("data:image/png;base64,", b64),
      style = paste0("max-width:", max_width, "; display:block; margin:auto;")
    ), img_attrs)),
    if (!is.null(caption)) htmltools::tags$figcaption(class = "report-figure__caption", caption)
  )
}

# Inline styles -> class rules `.svglite .sN.sN`: a bare class would lose to svglite's own stylesheet
svg_slim = function(svg) {
  if (!is.character(svg) || length(svg) != 1 || is.na(svg)) return(svg)
  root = regexpr("<g class='svglite'>", svg, fixed = TRUE)
  if (root < 0) return(svg)
  cut  = root + attr(root, "match.length") - 1L
  head = substr(svg, 1L, cut)
  body = substr(svg, cut + 1L, nchar(svg))
  m = gregexpr("<[A-Za-z][^<>]*\\sstyle='[^']*'[^<>]*>", body, perl = TRUE)
  tags = regmatches(body, m)[[1]]
  if (length(tags) == 0) return(svg)
  style = regmatches(tags, regexpr("(?<=\\sstyle=')[^']*", tags, perl = TRUE))
  u = unique(style)
  u = u[order(-tabulate(match(style, u), nbins = length(u)), seq_along(u))]
  taken = unlist(strsplit(gsub("^\\s*class='|'$", "",
                               regmatches(svg, gregexpr("\\sclass='[^']*'", svg, perl = TRUE))[[1]],
                               perl = TRUE), "\\s+", perl = TRUE))
  # Most frequent style gets the shortest name
  cls = setdiff(sprintf("s%x", seq_len(length(u) + length(taken)) - 1L), taken)[seq_along(u)]
  k = cls[match(style, u)]
  has_class = grepl("\\sclass='", tags, perl = TRUE)
  out = tags
  r = regexpr("\\sstyle='[^']*'", out, perl = TRUE)
  regmatches(out, r) = ifelse(has_class, "", paste0(" class='", k, "'"))
  if (any(has_class)) {
    sub_out = out[has_class]
    r = regexpr("\\sclass='[^']*", sub_out, perl = TRUE)
    regmatches(sub_out, r) = paste0(regmatches(sub_out, r), " ", k[has_class])
    out[has_class] = sub_out
  }
  regmatches(body, m) = list(out)
  css = paste0("<style type='text/css'>",
               paste0(".svglite .", cls, ".", cls, "{", u, "}", collapse = ""), "</style>")
  end_style = regexpr("</style>", body, fixed = TRUE)
  body = if (end_style > 0) {
    at = end_style + attr(end_style, "match.length") - 1L
    paste0(substr(body, 1L, at), "\n", css, substr(body, at + 1L, nchar(body)))
  } else paste0("\n", css, body)
  paste0(head, body)
}

# An SVG file as one UTF-8 string
read_svg = function(path) {
  paste(readLines(path, encoding = "UTF-8", warn = FALSE), collapse = "\n")
}

# Percent-encoded data URI; `'` and `?` are encoded because htmltools writes `&#39;` and `?` is a URL delimiter
svg_data_uri = function(svg) {
  s = enc2utf8(svg)
  s = gsub(">\\s*[\r\n]\\s*<", "><", s, perl = TRUE)
  s = gsub("\\s*[\r\n\t]\\s*", " ", s, perl = TRUE)
  for (ch in c("%", "#", "<", ">", "\"", "'", "?", "&", "{", "}", "|", "^", "`", "\\"))
    s = gsub(ch, sprintf("%%%02X", utf8ToInt(ch)), s, fixed = TRUE)
  paste0("data:image/svg+xml,", s)
}

# The <img> src for an svglite SVG file: slimmed (svg_slim()), as a data URI (svg_data_uri())
svg_img_src = function(path) {
  svg_data_uri(svg_slim(read_svg(path)))
}

# ggplot (or a zero-argument function drawing base graphics) -> svglite <img> tag; width/height in inches
embed_svg_plot = function(p, width, height, alt = "", class = "report-figure") {
  if (is.null(p)) return(NULL)
  tmp = tempfile(fileext = ".svg")
  on.exit(unlink(tmp), add = TRUE)
  svglite::svglite(tmp, width = width, height = height)
  dev = grDevices::dev.cur()
  tryCatch({
    if (is.function(p)) p() else print(p)
  }, finally = grDevices::dev.off(dev))
  htmltools::tags$img(
    class = class,
    src   = svg_img_src(tmp),
    alt   = alt,
    style = "max-width:100%; height:auto; display:block; margin:auto;"
  )
}

# Map canonical column names to the columns actually present in `dt`.
# `spec` is a named character vector or list: canonical = c("candidate1", "candidate2", ...).
# Pass 1 takes, per canonical, the first candidate present by EXACT name; pass 2 resolves the
# rest by normalised name (lowercase, non-alphanumerics stripped), in candidate order, never
# reusing a column already claimed — so a table carrying both `pos_1` and `Pos_1` maps each
# to its own canonical when both are named exactly. Returns a named character vector
# canonical -> actual column name, NA where nothing matched.
resolve_columns = function(dt, spec) {
  nms   = if (is.character(dt)) dt else names(dt)
  canon = names(spec)
  if (is.null(canon) || any(!nzchar(canon))) stop("resolve_columns(): spec must be fully named")
  out   = setNames(rep(NA_character_, length(canon)), canon)
  taken = character(0)
  # Pass 1: exact names
  for (k in canon) {
    hit = intersect(as.character(unlist(spec[[k]])), setdiff(nms, taken))
    if (length(hit) > 0) { out[[k]] = hit[1]; taken = c(taken, hit[1]) }
  }
  # Pass 2: normalised names
  norm = function(x) gsub("[^a-z0-9]", "", tolower(x))
  for (k in canon[is.na(out)]) {
    free = setdiff(nms, taken)
    for (cand in as.character(unlist(spec[[k]]))) {
      m = free[norm(free) == norm(cand)]
      if (length(m) > 0) { out[[k]] = m[1]; taken = c(taken, m[1]); break }
    }
  }
  out
}

# The one SNV rule of both counters below: TRUE for a single-base ACGT ref and alt, FALSE for
# anything else (incl. VEP's dash-form "-"/"A", MNVs - counted as indels). A row with no ref
# (VEP text output that names a variant by rsID gives no alleles) is classed by `vep_class`
# instead (parse_vep_text()'s variant_class: "SNV" is an SNV, any other class is not), and is
# NA - unclassified - when that is NA or absent: `NA %in% base` is FALSE, which used to file
# every rsID SNV under indels
small_variant_is_snv = function(ref, alt, vep_class = NULL) {
  base = c("A", "C", "G", "T")
  out  = toupper(as.character(ref)) %in% base & toupper(as.character(alt)) %in% base
  unk  = is.na(ref)
  if (any(unk)) {
    cls = if (is.null(vep_class)) rep(NA_character_, length(ref)) else as.character(vep_class)
    out[unk] = ifelse(is.na(cls[unk]), NA, cls[unk] == "SNV")
  }
  out
}

# Small-variant counts over unique chrom/pos/ref/alt: list(total, snv, indel, unclassified),
# by small_variant_is_snv(); unclassified rows (no ref and no VEP class) are in `total` only.
# NA counts when vep_data is NULL (no VEP file), zeros for an empty table.
count_small_variants = function(vep_data) {
  if (is.null(vep_data))
    return(list(total = NA_integer_, snv = NA_integer_, indel = NA_integer_,
                unclassified = NA_integer_))
  if (nrow(vep_data) == 0) return(list(total = 0L, snv = 0L, indel = 0L, unclassified = 0L))
  cols = intersect(c("chrom", "pos", "ref", "alt", "variant_class"), names(vep_data))
  u = unique(as.data.table(vep_data)[, ..cols])
  is_snv = small_variant_is_snv(u$ref, u$alt, u$variant_class)
  list(total = nrow(u), snv = sum(is_snv %in% TRUE), indel = sum(is_snv %in% FALSE),
       unclassified = sum(is.na(is_snv)))
}

# Coding TMB from a variant_table: non-synonymous variants, each counted once however many
# gene rows it has, over denominator_mb (30). Also split into SNVs and indels (the
# count_small_variants() rule; a row without a ref takes its class from the table's
# "variant_class" attribute, set by build_variant_table()), because long-read homopolymer
# indel errors can dominate the total: tmb_snv is the figure to compare across platforms.
# A variant neither ref nor VEP classes is in n_unclassified, in neither split nor tmb_snv.
# consequence may be ","/"&"-joined.
#   returns list(n_nonsyn, n_snv, n_indel, n_unclassified, tmb, tmb_snv, denominator_mb)
compute_tmb = function(variant_table, denominator_mb = 30) {
  nonsyn_terms = c(
    "missense_variant", "frameshift_variant", "stop_gained", "stop_lost",
    "start_lost", "inframe_insertion", "inframe_deletion",
    "splice_acceptor_variant", "splice_donor_variant", "protein_altering_variant"
  )
  if (is.null(variant_table) || nrow(variant_table) == 0) {
    return(list(n_nonsyn = NA_integer_, n_snv = NA_integer_, n_indel = NA_integer_,
                n_unclassified = NA_integer_, tmb = NA_real_, tmb_snv = NA_real_,
                denominator_mb = denominator_mb))
  }
  vclass = attr(variant_table, "variant_class")
  vt = as.data.table(variant_table)
  is_nonsyn = vapply(vt$consequence, function(csq) {
    if (is.na(csq) || csq == "") return(FALSE)
    any(trimws(unlist(strsplit(csq, "[,&]"))) %in% nonsyn_terms)
  }, logical(1), USE.NAMES = FALSE)
  key_cols = intersect(c("chrom", "pos", "ref", "alt"), names(vt))
  have_keys = length(key_cols) == 4L
  u = if (have_keys) unique(vt[is_nonsyn, ..key_cols]) else vt[is_nonsyn]
  n_nonsyn = nrow(u)
  # Without alleles there is no split at all; with them, only rows nothing classes are left out
  if (have_keys) {
    cls = if (is.null(vclass)) NULL else unname(vclass[snv_row_key(u$chrom, u$pos, u$ref, u$alt)])
    is_snv  = small_variant_is_snv(u$ref, u$alt, cls)
    n_snv   = sum(is_snv %in% TRUE)
    n_indel = sum(is_snv %in% FALSE)
    n_unc   = sum(is.na(is_snv))
  } else {
    n_snv = n_indel = n_unc = NA_integer_
  }
  list(
    n_nonsyn       = n_nonsyn,
    n_snv          = n_snv,
    n_indel        = n_indel,
    n_unclassified = n_unc,
    tmb            = round(n_nonsyn / denominator_mb, 2),
    tmb_snv        = if (is.na(n_snv)) NA_real_ else round(n_snv / denominator_mb, 2),
    denominator_mb = denominator_mb
  )
}

# ---- Shared small helpers (sourced by bin/render_report.R too, so hmf.R and pileup.R can use them) ----

# "1 call" / "3 calls"; `n` is printed as given (format it first for a thousands separator)
plural = function(n, one, many = paste0(one, "s")) paste(n, if (n == 1) one else many)

# Thousands-separated integer (truncated), "NA" for NA; vectorised
fmt_int = function(x) {
  # format = "d" coerces to a 32-bit integer (NA from 2^31); "+ 0" turns trunc()'s -0 into 0
  x = trunc(as.numeric(x)) + 0
  ifelse(is.na(x), "NA", formatC(x, format = "f", digits = 0, big.mark = ","))
}

# fmt_int()'s separators on a DT table's columns, display only: sorting, filtering, range sliders and an "export" orthogonal keep the number. Absent columns are skipped
dt_format_int = function(table, columns) {
  cols = intersect(columns, attr(table$x, "colnames", exact = TRUE))
  if (length(cols) == 0) return(table)
  DT::formatRound(table, cols, digits = 0)
}

# One INFO sub-field per record, NA where absent; length-preserving (bare regmatches() drops
# non-matches). The value is everything after the key's first "=", so a value may itself hold "="
vcf_info_val = function(info, key) {
  m   = regexpr(paste0("(?:^|;)", key, "=([^;]+)"), info, perl = TRUE)
  out = rep(NA_character_, length(info))
  hit = !is.na(m) & m > 0
  if (any(hit)) out[hit] = sub("^;?[^=]+=", "", regmatches(info, m))
  out
}

# Header lines of a (b)gzipped or plain VCF, up to and including the #CHROM line. Reading stops
# at #CHROM, at the first line not starting with "#" (not returned) or at end of file, so a file
# without #CHROM is recognisable: its last returned line does not start with "#CHROM"
read_vcf_header = function(path) {
  con = gzfile(path, "rb")
  on.exit(close(con))
  out = character(0)
  repeat {
    lines = readLines(con, n = 1000L, warn = FALSE)
    if (length(lines) == 0) break
    stop_at = which(!startsWith(lines, "#") | startsWith(lines, "#CHROM"))
    if (length(stop_at) > 0) {
      i = stop_at[1]
      return(c(out, lines[seq_len(if (startsWith(lines[i], "#CHROM")) i else i - 1L)]))
    }
    out = c(out, lines)
  }
  out
}

# Inline a JS asset as a <script> block, from an asis chunk (results='asis')
inline_js = function(path) {
  cat("<script>\n")
  cat(readLines(path), sep = "\n")
  cat("\n</script>\n")
}

# Publish one JS global from an asis chunk: <script>window.<name> = <js_value>;</script> and a newline.
# `js_value` is already a JS literal (js_vec(), js_col_index_map(), js_facet_defs(), ...)
js_global = function(name, js_value) {
  cat("<script>window.", name, " = ", js_value, ";</script>\n", sep = "")
}
