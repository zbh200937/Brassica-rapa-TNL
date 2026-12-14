# Report differences from the plotting environment before rendering the plates.
packages <- read.delim("R_packages.tsv", colClasses = "character")
packages$installed <- vapply(packages$package, function(pkg) {
  if (!nzchar(system.file(package = pkg))) return(NA_character_)
  as.character(packageVersion(pkg))
}, character(1))
mismatch <- is.na(packages$installed) | packages$installed != packages$version
if (any(mismatch)) print(packages[mismatch, ], row.names = FALSE)
if (anyNA(packages$installed)) stop("Install the missing R packages before plotting.")
if (!nzchar(Sys.which("rsvg-convert"))) stop("Install rsvg-convert from librsvg.")
if (!any(mismatch)) message("All listed R packages match the recorded versions.")
