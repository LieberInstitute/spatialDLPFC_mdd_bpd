args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args) == 3L)
actual <- read.csv(args[[1L]], row.names=1L, check.names=FALSE)
reference <- read.csv(args[[2L]], row.names=1L, check.names=FALSE)
sample_id <- args[[3L]]

# Match the tolerances used in the previous two-sample backend validation.
atol <- 1e-10
rtol <- 1e-8
checks <- data.frame(check=character(), passed=logical(), n_different=integer(),
                     max_abs_difference=numeric())
record <- function(label, passed, n_different=NA_integer_, max_difference=NA_real_) {
    checks[nrow(checks) + 1L, ] <<- list(label, passed, n_different, max_difference)
}
record("gene_ids_and_order", identical(rownames(actual), rownames(reference)))
required <- c("sigma.sq", "tau.sq", "phi", "loglik", "mean", "var", "spcov",
              "prop_sv", "loglik_lm", "LR_stat", "rank", "pval", "padj")
record("required_statistics", all(required %in% names(actual)) &&
       all(required %in% names(reference)))
cat("Columns only in new results:",
    paste(setdiff(names(actual), names(reference)), collapse=", "), "\n")
cat("Columns only in original results:",
    paste(setdiff(names(reference), names(actual)), collapse=", "), "\n")
record("unique_column_names", !anyDuplicated(names(actual)) &&
       !anyDuplicated(names(reference)))

if (all(checks$passed)) {
    # Metadata schemas can differ; required statistics must exist in both files.
    # Compare shared fields by name, excluding the environment-dependent runtime.
    for (column in setdiff(intersect(names(reference), names(actual)), "runtime")) {
        a <- actual[[column]]
        b <- reference[[column]]
        if (is.numeric(a) && is.numeric(b)) {
            finite <- is.finite(a) & is.finite(b)
            same <- (is.na(a) & is.na(b)) |
                    (!is.na(a) & !is.na(b) & a == b)
            same[is.na(same)] <- FALSE
            tolerance <- if (column == "rank") rep(0, sum(finite)) else
                atol + rtol * abs(b[finite])
            same[finite] <- abs(a[finite] - b[finite]) <= tolerance
            delta <- if (any(finite)) max(abs(a[finite] - b[finite])) else NA_real_
        } else {
            same <- (is.na(a) & is.na(b)) |
                    (!is.na(a) & !is.na(b) & as.character(a) == as.character(b))
            same[is.na(same)] <- FALSE
            delta <- NA_real_
        }
        record(column, all(same), sum(!same), delta)
    }
    for (criterion in c("FDR_0.05", "rank_500")) {
        a <- if (criterion == "FDR_0.05") actual$padj < .05 else actual$rank <= 500
        b <- if (criterion == "FDR_0.05") reference$padj < .05 else reference$rank <= 500
        a_ids <- rownames(actual)[which(a)]
        b_ids <- rownames(reference)[which(b)]
        n_different <- length(setdiff(a_ids, b_ids)) + length(setdiff(b_ids, a_ids))
        record(criterion, setequal(a_ids, b_ids), n_different)
    }
}
checks <- cbind(sample_id=sample_id, checks)
output_file <- paste0(sample_id, "_comparison.csv")
write.csv(checks, output_file, row.names=FALSE)
print(checks, row.names=FALSE)
if (!all(checks$passed)) {
    stop("Numerical equivalence failed for ", sample_id,
         "; see ", output_file, " in this task's work directory.")
}
cat("PASS:", sample_id, "matches the original analysis within the stated tolerances.\n")
