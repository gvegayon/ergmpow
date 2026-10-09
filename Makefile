# Generated using AI (Claude). Not yet reviewed by a human.

.PHONY: help docs check build install test test-slow site clean

help:
	@echo "Available targets:"
	@echo "  docs      Regenerate Rd files and NAMESPACE via roxygen2"
	@echo "  test      Run the routine tinytest suite (also used on CRAN)"
	@echo "  test-slow Run statistical calibration checks (run before releases)"
	@echo "  check     Run R CMD check via devtools"
	@echo "  build     Build the source tarball"
	@echo "  install   Install the package"
	@echo "  site      Build the pkgdown website locally"
	@echo "  clean     Remove build and check artifacts"

docs:
	Rscript -e 'devtools::document()'

test:
	Rscript -e 'devtools::load_all(quiet = TRUE); tinytest::test_all()'

test-slow:
	ERGMPOW_RUN_SLOW_TESTS=true Rscript -e 'devtools::load_all(quiet = TRUE); tinytest::test_all(pattern = "^test_calibration[.]R$$")'

check:
	Rscript -e 'devtools::check()'

build:
	Rscript -e 'devtools::build()'

install:
	Rscript -e 'devtools::install()'

site:
	Rscript -e 'pkgdown::build_site()'

README.md: README.qmd
	quarto render README.qmd

clean:
	rm -rf docs/ *.Rcheck/ ergmpow_*.tar.gz
