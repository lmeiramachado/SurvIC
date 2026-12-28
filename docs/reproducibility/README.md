# Reproducing the teaching data and documentation

This tree contains the SurvIC 1.0.0 source and the files used to build its
public documentation. See LICENSE and DESCRIPTION for the licence and attribution.

## Teaching data

Run `Rscript data-raw/generate-bcSynthetic.R OUTPUT_DIRECTORY`. The two
objects are generated from a fictional model with a fixed seed and base R.
Compare the generated files with the checked-in objects. Consult
`?bcSynthetic` and `?bcSyntheticTruth` for their roles in fitting and
held-out evaluation.

The examples load breast cosmesis from MLEcens. Follow the source package
documentation for provenance and the treatment and censoring codes. The
rendered imputation vignette and User Guide use synthetic individual
observation windows.

## Website

Install this package and the optional packages required for the planned
examples. Install pkgdown as a build tool in an isolated R library, with
Pandoc available. From the package root, run:

```r
pkgdown::build_site(preview = FALSE)
```

The configuration writes `_site/`. To inspect the site with working search,
serve `_site/` over HTTP on loopback. Keep the four package vignettes as the
source of scientific articles and the `.Rd` files as the source of reference
pages. The site-only Examples and Manuals pages are excluded from the R
package.

## Manuals

The User Guide builder under `user-guide/` uses the four R Markdown
vignettes. Run `build-guide.ps1` with `-Repo` pointing to this tree,
`-Output` and `-TectonicCache` pointing to writable working directories,
and Rscript, Python with lxml, Pandoc and Tectonic available. Use a warmed
TeX cache for the offline build. With `-Rendered`, pass the directory of
four pre-rendered standalone vignette HTML files. Use the site-linked
version of the imputation vignette for the guide render. The Reference
Manual can be regenerated from the installed package help with
`reference-manual/build-reference.ps1`. The script wraps `R CMD Rd2pdf`
with the typesetting and link configuration used for the manual.

## Validation scope

The distributed tests exercise the supported public methods. The historical
comparative suites, local logs, individual clinical outputs, research
scripts and raw comparison data stay in the internal project archive.
The manual build scripts and synthetic-data generator reproduced here are
the selected development materials needed for public documentation.

The project website, source repository and issue tracker are listed in
`DESCRIPTION`.
