#!/usr/bin/env bash
# Smoke-test a built lrsomatic_report image.
#
#   container/smoke_test.sh <image-ref> <expected-version>
#
# Shared by the pull-request job (which builds without pushing) and the release job, so a PR
# proves the image works before a tag ever publishes one.
set -euo pipefail

image="${1:?usage: smoke_test.sh <image-ref> <expected-version>}"
version="${2:?usage: smoke_test.sh <image-ref> <expected-version>}"

echo "== version =="
docker run --rm "$image" render_report.R --version | tee v.txt
grep -qx "$version" v.txt

echo "== help lists the flags the pipeline passes =="
docker run --rm "$image" render_report.R --help > help.txt 2>&1
for flag in --sample-dir --sample-id --sex --reference --gene-panel --gene-lists-dir --output --embed \
            --hmf-driver-panel --hmf-ensembl-data-dir --hmf-known-fusions --hmf-hotspots --hmf-actionable-bed \
            --fasta --tumour-bam --normal-bam --pileup --pileup-mods --sv-views --png-quantise; do
    # An option line ("\t--flag=FLAG"), not a substring: --embed-full-table would otherwise
    # pass for --embed, --pileup-mods for --pileup, and a mention in another flag's help text
    # for the flag itself
    grep -qE -- "^[[:space:]]*${flag}(=|\$)" help.txt || { echo "missing flag: $flag"; exit 1; }
done

# Nextflow's task monitor calls `ps` inside the container
echo "== ps =="
docker run --rm "$image" ps --version

echo "== install layout =="
docker run --rm "$image" test -f /opt/conda/share/lrsomatic_report/bin/render_report.R
docker run --rm "$image" test -d /opt/conda/share/lrsomatic_report/assets/gene_lists

# The real thing: render a report as a non-root uid with HOME and TMPDIR pointed at the work
# dir, which is the configuration a Nextflow task runs in. This is what catches a Quarto or
# Deno that cannot find its own tooling or cannot write where it expects -- `--help` exits
# long before any of that is touched.
echo "== render a report as a non-root uid =="
rm -rf render && mkdir -p render/sample_dir
cp tests/fixtures/test_SOMATIC_VEP.vcf.gz render/sample_dir/
docker run --rm --user "$(id -u):$(id -g)" \
    -v "$PWD/render:/work" -w /work \
    -e HOME=/work -e TMPDIR=/work \
    "$image" render_report.R \
        --sample-dir sample_dir \
        --sample-id smoke \
        --sex male \
        --reference auto \
        --title "Smoke title check" \
        --output smoke_report.html
test -s render/smoke_report.html
# --title is the browser-tab title (Quarto `pagetitle` metadata), not the title line on the page
grep -q '<title>Smoke title check</title>' render/smoke_report.html
# The fixture carries a TP53 variant; its absence would mean an empty report rendered cleanly
grep -q TP53 render/smoke_report.html
# The full small-variant table is written beside the report (the pipeline emits it as its own
# output); the setup chunk writes it next to the template and render_report.R moves it here
test -s render/smoke_small_variants.tsv.gz
# (decompressed to a file first: grep -q closing a pipe early would trip pipefail)
gzip -cd render/smoke_small_variants.tsv.gz > render/smoke_small_variants.tsv
grep -q TP53 render/smoke_small_variants.tsv

# --gene-lists-dir must resolve a panel directory bind-mounted from outside the image, which
# is exactly how the pipeline supplies its own panels. A panel named here is a *builtin*, so
# it has to reach DEFAULT_PANELS in the rendered HTML.
echo "== --gene-lists-dir reads a mounted directory =="
rm -rf panels && mkdir -p panels
printf 'gene\nTP53\nMYC\n' > panels/smokepanel.tsv
docker run --rm --user "$(id -u):$(id -g)" \
    -v "$PWD/render:/work" -v "$PWD/panels:/panels" -w /work \
    -e HOME=/work -e TMPDIR=/work \
    "$image" render_report.R \
        --sample-dir sample_dir \
        --sample-id smoke2 \
        --sex male \
        --reference auto \
        --gene-lists-dir /panels \
        --gene-panel smokepanel \
        --output smoke2_report.html
# Inside the DEFAULT_PANELS literal itself (js_vec() emits `const DEFAULT_PANELS = ["smokepanel"];`):
# the name alone is also in GENE_PANELS and the panel picker whether or not it was ticked
grep -qE 'const DEFAULT_PANELS = \[[^]]*"smokepanel"' render/smoke2_report.html
# That the bundled set is replaced rather than merged is asserted in tests/testthat, where
# it can be checked precisely instead of by grepping rendered HTML.

# The optional HMF section: present with the --hmf-* flags (synthetic resource fixtures),
# absent from every render above, which passed none
echo "== --hmf-* renders the HMF section, and only then =="
rm -rf hmf && cp -r tests/fixtures/hmf hmf
docker run --rm --user "$(id -u):$(id -g)" \
    -v "$PWD/render:/work" -v "$PWD/hmf:/hmf" -w /work \
    -e HOME=/work -e TMPDIR=/work \
    "$image" render_report.R \
        --sample-dir sample_dir \
        --sample-id smoke3 \
        --sex male \
        --reference hg38 \
        --hmf-driver-panel /hmf/DriverGenePanel.38.tsv \
        --hmf-ensembl-data-dir /hmf/ensembl_data \
        --hmf-known-fusions /hmf/known_fusion_data.38.csv \
        --hmf-hotspots /hmf/KnownHotspots.somatic.38.vcf \
        --output smoke3_report.html
grep -q 'id="hmf-drivers"' render/smoke3_report.html
grep -q 'hmf_driver' render/smoke3_report.html
# Not `! grep`: set -e ignores the status of a negated command, so that line could never fail
if grep -q 'id="hmf-drivers"' render/smoke_report.html; then
    echo "HMF section rendered without any --hmf-* flag"; exit 1
fi

echo "all smoke tests passed"
