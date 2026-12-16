# PNG quantisation of embedded figures (png_quantised_bytes() / embed_png(), R/utils.R).
# tests/fixtures/png/plot.png is a small truecolour plot (flat fills, anti-aliased edges) that
# pngquant 3.0.3 shrinks at the floor, so the accept path is really exercised

png_fx = file.path(repo_root, "tests", "fixtures", "png", "plot.png")
file_bytes = function(p) readBin(p, "raw", n = file.size(p))

# The bytes embed_png() put into the <img> data URI
embedded_bytes = function(p) {
  html = as.character(embed_png(p))
  b64 = regmatches(html, regexec("data:image/png;base64,([^\"]+)", html))[[1]][2]
  base64enc::base64decode(b64)
}

# Width and height from the IHDR chunk (bytes 17-24), plus the colour type (byte 26)
png_ihdr = function(b) {
  u32 = function(x) sum(as.integer(x) * 256^(3:0))
  list(width = u32(b[17:20]), height = u32(b[21:24]), colour_type = as.integer(b[26]))
}

# Run `code` with PATH set to `path` and quantisation on/off; both are restored afterwards
with_png = function(path, enabled, code) {
  old = Sys.getenv("PATH")
  on.exit({ Sys.setenv(PATH = old); png_quantise_reset(TRUE) }, add = TRUE)
  Sys.setenv(PATH = path)
  png_quantise_reset(enabled)
  force(code)
}

# A directory holding nothing, i.e. a PATH on which pngquant cannot be found
empty_path = function() { d = tempfile("nopath"); dir.create(d); d }

# A stand-in pngquant: writes `body` (shell) with $out set to the --output argument
fake_pngquant = function(body) {
  d = tempfile("fakepq")
  dir.create(d)
  f = file.path(d, "pngquant")
  writeLines(c("#!/bin/sh", "out=''",
               "while [ $# -gt 0 ]; do [ \"$1\" = --output ] && out=\"$2\"; shift; done",
               body), f)
  Sys.chmod(f, "0755")
  paste(d, Sys.getenv("PATH"), sep = .Platform$path.sep)
}

test_that("the fixture is a truecolour PNG", {
  b = file_bytes(png_fx)
  expect_equal(b[1:8], as.raw(c(0x89, 0x50, 0x4e, 0x47, 0x0d, 0x0a, 0x1a, 0x0a)))
  expect_equal(png_ihdr(b), list(width = 240, height = 140, colour_type = 2L))
})

test_that("without pngquant on the PATH the file's own bytes are embedded", {
  with_png(empty_path(), TRUE, {
    expect_identical(embedded_bytes(png_fx), file_bytes(png_fx))
    expect_equal(PNG_QUANT$n, 1L)
    expect_equal(PNG_QUANT$n_quantised, 0L)
  })
})

test_that("--png-quantise no embeds the file's own bytes even with pngquant present", {
  with_png(fake_pngquant("printf x > \"$out\"; exit 0"), FALSE, {
    expect_identical(embedded_bytes(png_fx), file_bytes(png_fx))
    expect_equal(PNG_QUANT$n_quantised, 0L)
  })
})

test_that("pngquant's output is embedded only on exit 0 with a smaller, non-empty file", {
  orig = file_bytes(png_fx)
  # Accepted: the temp file's bytes, whatever they are
  with_png(fake_pngquant("printf small > \"$out\"; exit 0"), TRUE,
           expect_identical(embedded_bytes(png_fx), charToRaw("small")))
  rejected = c(
    larger    = "head -c 20000 /dev/zero > \"$out\"; exit 0",
    empty     = ": > \"$out\"; exit 0",
    no_file   = "exit 0",
    floor     = "printf small > \"$out\"; exit 99",
    skipped   = "exit 98",
    crashed   = "kill -9 $$")
  for (nm in names(rejected)) {
    with_png(fake_pngquant(rejected[[nm]]), TRUE, {
      expect_identical(embedded_bytes(png_fx), orig, info = nm)
      expect_equal(PNG_QUANT$n_quantised, 0L, info = nm)
    })
  }
})

test_that("a pngquant that hangs is cut off by the timeout and the original kept", {
  old = PNG_QUANT_TIMEOUT
  on.exit(PNG_QUANT_TIMEOUT <<- old, add = TRUE)
  PNG_QUANT_TIMEOUT <<- 1
  with_png(fake_pngquant("sleep 10; printf small > \"$out\"; exit 0"), TRUE, {
    t0 = Sys.time()
    expect_identical(embedded_bytes(png_fx), file_bytes(png_fx))
    expect_lt(as.numeric(difftime(Sys.time(), t0, units = "secs")), 8)
  })
})

test_that("pngquant quantises the fixture: same dimensions, palette, smaller", {
  skip_if(!nzchar(Sys.which("pngquant")), "pngquant not on the PATH")
  orig = file_bytes(png_fx)
  png_quantise_reset(TRUE)
  on.exit(png_quantise_reset(TRUE), add = TRUE)
  out = embedded_bytes(png_fx)
  expect_equal(out[1:8], orig[1:8])
  expect_equal(png_ihdr(out)[c("width", "height")], png_ihdr(orig)[c("width", "height")])
  expect_equal(png_ihdr(out)$colour_type, 3L)
  expect_lt(length(out), length(orig))
  expect_equal(PNG_QUANT$n_quantised, 1L)
  expect_equal(PNG_QUANT$bytes_in, length(orig))
  expect_equal(PNG_QUANT$bytes_out, length(out))
})

test_that("pngquant handles a path with spaces", {
  skip_if(!nzchar(Sys.which("pngquant")), "pngquant not on the PATH")
  d = file.path(tempfile("png dir"), "sub dir")
  dir.create(d, recursive = TRUE)
  p = file.path(d, "a plot.png")
  file.copy(png_fx, p)
  png_quantise_reset(TRUE)
  on.exit(png_quantise_reset(TRUE), add = TRUE)
  out = embedded_bytes(p)
  expect_lt(length(out), file.size(p))
  expect_equal(PNG_QUANT$n_quantised, 1L)
})

test_that("files pngquant rejects fall back to their own bytes without an error", {
  skip_if(!nzchar(Sys.which("pngquant")), "pngquant not on the PATH")
  png_quantise_reset(TRUE)
  on.exit(png_quantise_reset(TRUE), add = TRUE)
  not_png = tempfile(fileext = ".png")
  writeLines("this is not a PNG", not_png)
  expect_no_warning(expect_identical(embedded_bytes(not_png), file_bytes(not_png)))
  empty = tempfile(fileext = ".png")
  file.create(empty)
  expect_no_warning(expect_identical(png_quantised_bytes(empty), raw(0)))
  expect_equal(PNG_QUANT$n, 2L)
  expect_equal(PNG_QUANT$n_quantised, 0L)
})

test_that("the render-log line counts the quantised PNGs and the bytes saved, and only when on", {
  log_of = function() paste(capture.output(png_quantise_log(), type = "message"), collapse = "\n")
  with_png(fake_pngquant("printf small > \"$out\"; exit 0"), TRUE, {
    embedded_bytes(png_fx)
    expect_null(embed_png(tempfile(fileext = ".png")))   # a missing file is not counted
    expect_match(log_of(), "PNG figures: 1 of 1 palette-quantised with pngquant (quality floor 95)",
                 fixed = TRUE)
  })
  with_png(empty_path(), TRUE, {
    expect_equal(log_of(), "")                    # nothing embedded yet
    embedded_bytes(png_fx)
    expect_match(log_of(), "0 of 1 palette-quantised", fixed = TRUE)
  })
  with_png(empty_path(), FALSE, {
    embedded_bytes(png_fx)
    expect_equal(log_of(), "")
  })
})
