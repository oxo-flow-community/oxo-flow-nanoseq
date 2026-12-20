## Count-matrix readers shared by run_deseq2.r and run_dexseq.r.
##
## featureCounts writes the BAM argument strings verbatim as the count-column
## headers, so a real run names columns like
## "results/minimap2/barcode01.sorted.bam" (or "<dir>/barcode01.bam" for
## pre-aligned BAMs). Bambu names columns with
## tools::file_path_sans_ext(basename(reads)), e.g. "barcode01.sorted".
## Sample identity in this port is the barcode, so headers must be reduced to
## the barcode before joining the samplesheet condition map. The former
## parsing split on "." and kept the first token, which turned every path
## header into "results" / "results.1" and broke condition mapping.
##
## Normalization is basename + explicit suffix stripping rather than a
## split-on-dot so sample IDs containing dots survive unchanged. Old
## featureCounts headers (and bambu headers) in the current port are covered
## by stripping .bam/.cram/.sam and an optional .sorted marker.

normalize_count_sample_names <- function(sample_names) {
    x <- trimws(as.character(sample_names))
    x <- gsub("\\\\", "/", x)
    x <- sub("^.*/", "", x)
    x <- sub("\\.(bam|cram|sam)$", "", x, ignore.case = TRUE)
    x <- sub("\\.sorted$", "", x, ignore.case = TRUE)
    if (length(x) == 0 || any(is.na(x)) || any(!nzchar(x))) {
        stop("Count matrix has an empty sample name after normalization", call. = FALSE)
    }
    if (anyDuplicated(x)) {
        duplicates <- unique(x[duplicated(x)])
        stop(
            sprintf(
                "Count matrix has duplicate sample name(s) after normalization: %s",
                paste(duplicates, collapse = ", ")
            ),
            call. = FALSE
        )
    }
    x
}

read_count_table <- function(path, skip = 0, row.names = NULL) {
    read.table(
        path,
        sep = "\t",
        header = TRUE,
        skip = skip,
        row.names = row.names,
        check.names = FALSE,
        quote = "",
        comment.char = "",
        stringsAsFactors = FALSE
    )
}

## Bambu counts_gene.txt: GENEID + one column per sample (already basename
## stem, e.g. barcode01.sorted or barcode01).
read_bambu_gene_counts <- function(path) {
    countTab <- read_count_table(path, row.names = 1)
    colnames(countTab) <- normalize_count_sample_names(colnames(countTab))
    if (ncol(countTab) < 2) {
        stop("Bambu gene count matrix requires at least two sample columns", call. = FALSE)
    }
    countTab[] <- lapply(countTab, as.integer)
    countTab
}

## featureCounts counts_gene.txt: comment line, then
## Geneid Chr Start End Strand Length + one path-named column per BAM.
read_featurecounts_gene_counts <- function(path) {
    raw <- read_count_table(path, skip = 1)
    required <- c("Geneid", "Chr", "Start", "End", "Strand", "Length")
    missing <- setdiff(required, colnames(raw))
    if (length(missing) > 0) {
        stop(
            sprintf("featureCounts gene counts lack column(s): %s", paste(missing, collapse = ", ")),
            call. = FALSE
        )
    }
    raw[setdiff(required, "Geneid")] <- NULL
    sample_idx <- which(colnames(raw) != "Geneid")
    sample_names <- normalize_count_sample_names(colnames(raw)[sample_idx])
    if (length(sample_names) < 2) {
        stop("featureCounts gene count matrix requires at least two samples", call. = FALSE)
    }
    colnames(raw)[sample_idx] <- sample_names
    # A merged StringTie GTF may list the same gene_id more than once; sum its
    # feature rows as the upstream script did.
    summed <- aggregate(raw[, sample_idx, drop = FALSE], raw["Geneid"], sum)
    countTab <- summed[, -1, drop = FALSE]
    rownames(countTab) <- summed[, 1]
    countTab
}

## Bambu counts_transcript.txt: TXNAME GENEID + one column per sample.
read_bambu_transcript_counts <- function(path) {
    raw <- read_count_table(path)
    if (ncol(raw) < 4) {
        stop(
            "Bambu transcript count matrix requires feature ID, gene ID, and at least two samples",
            call. = FALSE
        )
    }
    sample_idx <- 3:ncol(raw)
    colnames(raw)[sample_idx] <- normalize_count_sample_names(colnames(raw)[sample_idx])
    colnames(raw)[1] <- "feature_id"
    colnames(raw)[2] <- "gene_id"
    raw
}

## featureCounts counts_transcript.txt: comment line, then
## Geneid Chr Start End Strand Length gene_id (--extraAttributes) + one
## path-named column per BAM.
read_featurecounts_transcript_counts <- function(path) {
    raw <- read_count_table(path, skip = 1)
    required <- c("Geneid", "Chr", "Start", "End", "Strand", "Length", "gene_id")
    missing <- setdiff(required, colnames(raw))
    if (length(missing) > 0) {
        stop(
            sprintf(
                "featureCounts transcript counts lack column(s): %s (run with --extraAttributes gene_id)",
                paste(missing, collapse = ", ")
            ),
            call. = FALSE
        )
    }
    raw[setdiff(required, c("Geneid", "gene_id"))] <- NULL
    sample_idx <- which(!(colnames(raw) %in% c("Geneid", "gene_id")))
    sample_names <- normalize_count_sample_names(colnames(raw)[sample_idx])
    if (length(sample_names) < 2) {
        stop("featureCounts transcript count matrix requires at least two samples", call. = FALSE)
    }
    samples <- raw[, sample_idx, drop = FALSE]
    colnames(samples) <- sample_names
    data.frame(
        feature_id = raw[["Geneid"]],
        gene_id = raw[["gene_id"]],
        samples,
        check.names = FALSE
    )
}
