## Shared condition metadata helper for run_deseq2.r and run_dexseq.r.
##
## The condition map is produced from the validated samplesheet by
## scripts/sample_conditions.sh. Barcodes remain the count-matrix sample
## names in this port, so mapping must join on barcode rather than deriving
## a condition from the barcode itself (the old regex returned barcode01,
## barcode02, ... as separate conditions and lost biological replicates).

read_condition_map <- function(path) {
    if (is.null(path) || is.na(path) || !nzchar(path)) {
        stop("Please provide the sample condition map TSV", call. = FALSE)
    }
    if (!file.exists(path)) {
        stop(sprintf("Sample condition map does not exist: %s", path), call. = FALSE)
    }
    map <- read.delim(
        path,
        sep = "\t",
        header = TRUE,
        stringsAsFactors = FALSE,
        check.names = FALSE,
        quote = "",
        comment.char = ""
    )
    required <- c("sample_id", "barcode", "condition", "replicate")
    missing <- setdiff(required, colnames(map))
    if (length(missing) > 0) {
        stop(
            sprintf("Sample condition map lacks column(s): %s", paste(missing, collapse = ", ")),
            call. = FALSE
        )
    }
    map$barcode <- trimws(map$barcode)
    map$condition <- trimws(map$condition)
    map$replicate <- trimws(map$replicate)
    if (any(!nzchar(map$barcode)) || any(!nzchar(map$condition))) {
        stop("Sample condition map contains empty barcode or condition values", call. = FALSE)
    }
    if (anyDuplicated(map$barcode)) {
        stop("Sample condition map contains duplicate barcodes", call. = FALSE)
    }
    map
}

map_sample_conditions <- function(sample_ids, path) {
    map <- read_condition_map(path)
    idx <- match(sample_ids, map$barcode)
    if (any(is.na(idx))) {
        missing <- sample_ids[is.na(idx)]
        stop(
            sprintf(
                "No samplesheet condition row for count sample(s): %s",
                paste(missing, collapse = ", ")
            ),
            call. = FALSE
        )
    }
    condition <- map$condition[idx]
    if (length(unique(condition)) < 2) {
        stop(
            "Differential analysis requires at least two conditions in the samplesheet mapping",
            call. = FALSE
        )
    }
    data.frame(
        sample_id = sample_ids,
        condition = condition,
        replicate = map$replicate[idx],
        row.names = sample_ids,
        stringsAsFactors = FALSE
    )
}
