# Rebuild every result and figure from scratch. Run from the project root.
dir.create("output", showWarnings = FALSE)
for (f in sort(list.files("R", "^0[1-8].*\\.R$", full.names = TRUE))) {
  message("== ", f); source(f, local = new.env())
}
# Then: quarto render report.qmd
