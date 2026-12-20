#!/usr/bin/env python3
"""Minimal pure-R stub packages for executing run_deseq2.r/run_dexseq.r.

Test-only: lets the G2 audit tests execute the real R scripts end-to-end
(including their count-matrix header parsing and condition mapping) without
Bioconductor installed. The stubs validate the sample IDs/conditions they
receive and write the observed sample->condition mapping when
STUB_R_CONDITIONS_SEEN is set; they do not implement statistics.
"""
import os
import shutil
import subprocess

PACKAGES = {
    "DESeq2": {
        "DESCRIPTION": (
            "Package: DESeq2\n"
            "Version: 1.38.0\n"
            "Title: Test stub for run_deseq2.r\n"
            "Description: Test-only stub implementing only run_deseq2.r calls.\n"
            "Author: oxo-flow tests\n"
            "Maintainer: oxo-flow tests <tests@example.com>\n"
            "License: MIT\n"
            "NeedsCompilation: no\n"
        ),
        "NAMESPACE": (
            "export(DESeqDataSetFromMatrix)\n"
            "export(DESeq)\n"
            "export(results)\n"
        ),
        "R/stub.R": r'''
check_samples <- function(ids, conditions) {
    expected <- Sys.getenv("STUB_R_EXPECTED_SAMPLES", "")
    if (nzchar(expected)) {
        want <- strsplit(expected, ",", fixed = TRUE)[[1]]
        if (!identical(as.character(ids), want)) {
            stop("DESeq2 stub: sample IDs differ from expected barcodes: ",
                 paste(ids, collapse = ","), call. = FALSE)
        }
    }
    if (length(unique(as.character(conditions))) < 2) {
        stop("DESeq2 stub: fewer than two conditions supplied", call. = FALSE)
    }
    seen <- Sys.getenv("STUB_R_CONDITIONS_SEEN", "")
    if (nzchar(seen)) {
        writeLines(paste(ids, conditions, sep = "="), seen)
    }
}

DESeqDataSetFromMatrix <- function(countData, colData, design) {
    ids <- rownames(colData)
    conditions <- as.character(colData$condition)
    check_samples(ids, conditions)
    if (!identical(as.character(colnames(countData)), as.character(ids))) {
        stop("DESeq2 stub: countData columns differ from colData rows", call. = FALSE)
    }
    if (any(is.na(as.matrix(countData)))) {
        stop("DESeq2 stub: NA in count matrix", call. = FALSE)
    }
    list(countData = countData, colData = colData, design = design)
}

DESeq <- function(object) object

results <- function(object) {
    data.frame(
        gene = rownames(object$countData),
        baseMean = rep(1, nrow(object$countData)),
        log2FoldChange = rep(1.5, nrow(object$countData)),
        pvalue = rep(0.01, nrow(object$countData)),
        padj = rep(0.02, nrow(object$countData)),
        stringsAsFactors = FALSE
    )
}
''',
    },
    "DRIMSeq": {
        "DESCRIPTION": (
            "Package: DRIMSeq\n"
            "Version: 1.26.0\n"
            "Title: Test stub for run_dexseq.r\n"
            "Description: Test-only DRIMSeq stub implementing run_dexseq.r calls.\n"
            "Author: oxo-flow tests\n"
            "Maintainer: oxo-flow tests <tests@example.com>\n"
            "License: MIT\n"
            "NeedsCompilation: no\n"
        ),
        "NAMESPACE": (
            "export(dmDSdata)\n"
            "export(dmFilter)\n"
            "export(counts)\n"
            "export(samples)\n"
        ),
        "R/stub.R": r'''
check_samples <- function(ids, conditions) {
    expected <- Sys.getenv("STUB_R_EXPECTED_SAMPLES", "")
    if (nzchar(expected)) {
        want <- strsplit(expected, ",", fixed = TRUE)[[1]]
        if (!identical(as.character(ids), want)) {
            stop("DRIMSeq stub: sample IDs differ from expected barcodes: ",
                 paste(ids, collapse = ","), call. = FALSE)
        }
    }
    if (length(unique(as.character(conditions))) < 2) {
        stop("DRIMSeq stub: fewer than two conditions supplied", call. = FALSE)
    }
    seen <- Sys.getenv("STUB_R_CONDITIONS_SEEN", "")
    if (nzchar(seen)) {
        writeLines(paste(ids, conditions, sep = "="), seen)
    }
}

dmDSdata <- function(counts, samples) {
    ids <- rownames(samples)
    conditions <- as.character(samples$condition)
    check_samples(ids, conditions)
    if (!all(ids %in% colnames(counts))) {
        stop("DRIMSeq stub: sample rows absent from count columns", call. = FALSE)
    }
    list(counts = counts, samples = samples)
}

dmFilter <- function(d, ...) d

counts <- function(x) x$counts

samples <- function(x) x$samples
''',
    },
    "DEXSeq": {
        "DESCRIPTION": (
            "Package: DEXSeq\n"
            "Version: 1.44.0\n"
            "Title: Test stub for run_dexseq.r\n"
            "Description: Test-only DEXSeq stub implementing run_dexseq.r calls.\n"
            "Author: oxo-flow tests\n"
            "Maintainer: oxo-flow tests <tests@example.com>\n"
            "License: MIT\n"
            "NeedsCompilation: no\n"
        ),
        "NAMESPACE": (
            "export(DEXSeqDataSet)\n"
            "export(estimateSizeFactors)\n"
            "export(estimateDispersions)\n"
            "export(testForDEU)\n"
            "export(estimateExonFoldChanges)\n"
            "export(DEXSeqResults)\n"
            "export(perGeneQValue)\n"
            "export(counts)\n"
            "export(samples)\n"
        ),
        "R/stub.R": r'''
counts <- function(x) x$counts

samples <- function(x) x$samples

DEXSeqDataSet <- function(countData, sampleData, design, featureID, groupID) {
    if (length(featureID) < 2) {
        stop("DEXSeq stub: too few transcripts", call. = FALSE)
    }
    list(
        countData = countData,
        sampleData = sampleData,
        design = design,
        featureID = featureID,
        groupID = groupID
    )
}

estimateSizeFactors <- function(dxd) dxd

estimateDispersions <- function(dxd, formula) dxd

testForDEU <- function(dxd, fullModel) dxd

estimateExonFoldChanges <- function(dxd) dxd

DEXSeqResults <- function(dxd, independentFiltering = FALSE) {
    n <- length(dxd$featureID)
    condition_names <- unique(as.character(dxd$sampleData$condition))
    lgcolName <- "log2fold"
    for (i in length(condition_names):1) {
        lgcolName <- paste(lgcolName, condition_names[i], sep = "_")
    }
    result <- data.frame(
        featureID = dxd$featureID,
        groupID = dxd$groupID,
        pvalue = rep(0.01, n),
        stringsAsFactors = FALSE
    )
    result[[lgcolName]] <- rep(1.5, n)
    rownames(result) <- as.character(seq_len(n))
    result
}

perGeneQValue <- function(dxr) {
    values <- tapply(dxr$pvalue, dxr$groupID, min)
    stats::setNames(as.numeric(values), names(values))
}
''',
    },
    "stageR": {
        "DESCRIPTION": (
            "Package: stageR\n"
            "Version: 1.20.0\n"
            "Title: Test stub for run_dexseq.r\n"
            "Description: Test-only stageR stub implementing run_dexseq.r calls.\n"
            "Author: oxo-flow tests\n"
            "Maintainer: oxo-flow tests <tests@example.com>\n"
            "License: MIT\n"
            "NeedsCompilation: no\n"
        ),
        "NAMESPACE": (
            "export(stageRTx)\n"
            "export(stageWiseAdjustment)\n"
            "export(getAdjustedPValues)\n"
        ),
        "R/stub.R": r'''
stageRTx <- function(pScreen, pConfirmation, pScreenAdjusted, tx2gene) {
    list(
        pScreen = pScreen,
        pConfirmation = pConfirmation,
        pScreenAdjusted = pScreenAdjusted,
        tx2gene = tx2gene
    )
}

stageWiseAdjustment <- function(stageRObj, method, alpha) stageRObj

getAdjustedPValues <- function(stageRObj, order = FALSE,
                               onlySignificantGenes = FALSE) {
    n <- nrow(stageRObj$tx2gene)
    list(gene = rep(0.02, n), transcript = rep(0.03, n))
}
''',
    },
}


def r_binaries():
    """Return (Rscript, R) paths or (None, None) when R is unavailable."""
    rscript = shutil.which("Rscript")
    if not rscript:
        return None, None
    r_bin = shutil.which("R")
    if not r_bin:
        candidate = os.path.join(os.path.dirname(rscript), "R")
        if os.path.isfile(candidate):
            r_bin = candidate
    return rscript, r_bin


def install_stub_library(lib_dir):
    """Write the stub package sources and install them into lib_dir."""
    rscript, r_bin = r_binaries()
    if not rscript or not r_bin:
        raise RuntimeError("R/Rscript unavailable")
    os.makedirs(lib_dir, exist_ok=True)
    src_root = os.path.join(lib_dir, "_sources")
    for name, files in PACKAGES.items():
        pkg_dir = os.path.join(src_root, name)
        for rel, content in files.items():
            path = os.path.join(pkg_dir, rel)
            parent = os.path.dirname(path)
            if parent:
                os.makedirs(parent, exist_ok=True)
            with open(path, "w") as handle:
                handle.write(content)
        proc = subprocess.run(
            [r_bin, "CMD", "INSTALL", "--no-docs", "--no-help",
             "--no-byte-compile", "--no-test-load",
             "--library=" + lib_dir, pkg_dir],
            stdout=subprocess.PIPE, stderr=subprocess.PIPE,
            universal_newlines=True,
        )
        if proc.returncode != 0:
            raise RuntimeError(
                "R CMD INSTALL %s failed:\n%s\n%s"
                % (name, proc.stdout[-2000:], proc.stderr[-2000:])
            )


def run_r_script(script, args, cwd, lib_dir, env_extra=None, timeout=120):
    """Run an R script with the stub library visible via R_LIBS."""
    rscript, _ = r_binaries()
    if not rscript:
        raise RuntimeError("Rscript unavailable")
    env = os.environ.copy()
    env["R_LIBS"] = lib_dir
    env.pop("R_LIBS_USER", None)
    if env_extra:
        env.update(env_extra)
    return subprocess.run(
        [rscript, script] + list(args),
        cwd=cwd, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
        universal_newlines=True, timeout=timeout,
    )
