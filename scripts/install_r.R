# Use the package versions that generated the manuscript results.
pins <- c(mgcv = "1.9-4", survival = "3.8-3", pammtools = "0.7.3")
matches <- function(pkg) {
    found <- tryCatch(packageVersion(pkg), error = function(e) NULL)
    !is.null(found) && found == package_version(pins[[pkg]])
}
for (pkg in names(pins)) {
    if (!matches(pkg)) {
        remotes::install_version(
            pkg, version = pins[[pkg]], repos = "https://cloud.r-project.org",
            dependencies = NA, upgrade = "never"
        )
    }
    stopifnot(matches(pkg))
}
cat("Verified R package versions:", paste(names(pins), pins, collapse = ", "), "\n")
