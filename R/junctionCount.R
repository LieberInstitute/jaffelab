#' Count junctions
#'
#' Count junctions from either TopHat2, HISAT2 or Rail-RNA output
#'
#' @param junctionFiles A character vector with the full paths to the junction
#' files. Can alternatively be a list of [GRanges-class][GenomicRanges::GRanges-class]
#' objects with the junction count information.
#' @param sampleNames A character vector of the same length as `junctionsFiles`
#' to use as the sample names.
#' @param output Either `Count` (TopHat2, HISAT2) or `Rail` (Rail-RNA).
#' @param minOverhang minimum overhang.
#' @param strandSpecific a logical specifying whether the library is strand
#' specific or not.
#' @param illuminaStranded a logical indicating whether the Illumina library
#' is stranded or not.
#' @param minCount Minimum count.
#' @param maxCores The maximum number of cores to use. By default one.
#' @param skipLines An `integer(1)` specifying how many lines to skip on the
#' junction files. Some files have a header and some don't. So you'll either
#' want to use `1` or `0` in most scenarios.
#' @param keepUnknownStrand A `logical(1)` that only applies when
#' `output = "Count"`. Junctions with an unknown strand (`?`), such as the
#' ones that `regtools junctions extract` reports for reads without an `XS`
#' tag in unstranded BAM files, are dropped by default. Use `TRUE` to keep
#' them as unstranded (`*`) junctions instead. With `strandSpecific = FALSE`,
#' their counts are then added to those of the stranded junctions with the
#' same coordinates. With `strandSpecific = TRUE`, they are kept as separate
#' `*` junctions.
#'
#' @return A two element list with a `DataFrame` and a
#' [GRanges-class][GenomicRanges::GRanges-class] object with the counts and the
#' annotation used.
#'
#' @export
#' @author Andrew E Jaffe
#' @import GenomicRanges
#' @import parallel
#' @importFrom utils read.delim
#' @importFrom IRanges IRanges
#' @import S4Vectors
#'
#' @examples
#'
#' ## Create two small junction files in the "Count" format: chromosome,
#' ## start, end, strand, and count, like the ones from regtools
#' tmp_dir <- tempfile("junctions")
#' dir.create(tmp_dir)
#' s1 <- file.path(tmp_dir, "sample1.count")
#' writeLines(c(
#'     "chr1\t100\t200\t+\t5",
#'     "chr1\t100\t200\t?\t3",
#'     "chr1\t300\t400\t-\t7"
#' ), s1)
#' s2 <- file.path(tmp_dir, "sample2.count")
#' writeLines(c(
#'     "chr1\t100\t200\t+\t2",
#'     "chr1\t500\t600\t?\t4"
#' ), s2)
#' files <- c(sample1 = s1, sample2 = s2)
#'
#' ## By default, junctions with an unknown strand (?) are dropped
#' jx <- junctionCount(files, output = "Count")
#' jx$countDF
#'
#' ## Keep them as unstranded (*) junctions instead
#' jx_all <- junctionCount(files, output = "Count", keepUnknownStrand = TRUE)
#' jx_all$countDF
#' jx_all$anno
#'
#' ## See https://github.com/LieberInstitute/SPEAQeasy/blob/master/scripts/create_count_objects.R
#' ## for how it's used in the SPEAQeasy RNA-seq pipeline
junctionCount <- function(
        junctionFiles, sampleNames = names(junctionFiles),
        output = c("Count", "Rail"), minOverhang = 0,
        strandSpecific = FALSE, illuminaStranded = FALSE,
        minCount = 1, maxCores = 1, skipLines = ifelse(output == "Count", 0, 1),
        keepUnknownStrand = FALSE) {
    stopifnot(length(junctionFiles) == length(sampleNames))
    output <- match.arg(output)
    if (!is.logical(keepUnknownStrand) || length(keepUnknownStrand) != 1 ||
        is.na(keepUnknownStrand)) {
        cli::cli_abort(c(
            "{.arg keepUnknownStrand} should be {.code TRUE} or {.code FALSE}.",
            "x" = "You supplied {.obj_type_friendly {keepUnknownStrand}}."
        ))
    }

    names(junctionFiles) <- sampleNames
    cli::cli_inform(c("i" = "{format(Sys.time())} reading in data"))

    if (all(is.character(junctionFiles))) {
        theData <- mclapply(junctionFiles, function(x) {
            if (output == "Rail") {
                y <- read.delim(x,
                    skip = skipLines, header = FALSE,
                    colClasses = c(
                        "character", "integer",
                        "integer", "integer", "integer", "integer"
                    ),
                    col.names = c(
                        "chr", "start", "end", "leftHang",
                        "rightHang", "count"
                    )
                )
                y <- y[y$count >= minCount, ] # filter based on min number
                y <- y[y$leftHang > minOverhang & y$rightHang > minOverhang, ]
            } else if (output == "Count") {
                y <- read.delim(x,
                    skip = skipLines, header = FALSE,
                    col.names = c("chr", "start", "end", "strand", "count"),
                    colClasses = c(
                        "character", "integer", "integer",
                        "character", "integer"
                    )
                )
                y <- y[y$count >= minCount, ] # filter based on min number
                ## Junctions with an unknown strand, such as those from
                ## reads without an XS tag in regtools output
                weird <- y$strand == "?"
                if (keepUnknownStrand) {
                    y$strand[weird] <- "*"
                } else {
                    y <- y[!weird, ]
                }
            }

            gr <- GRanges(y$chr, IRanges(y$start, y$end),
                strand = y$strand,
                count = y$count
            )
            return(gr)
        }, mc.cores = maxCores)
    } else {
        theData <- junctionFiles
        stopifnot(all(sapply(theData, class) == "GRanges"))
    }
    cli::cli_inform(c(
        "i" = "{format(Sys.time())} creating master table of junctions"
    ))

    ## turn into GRangesList
    ### THIS STEP IS SLOW...
    grList <- GRangesList(theData)

    # each dataset should be checked
    if (illuminaStranded & strandSpecific) {
        ## invertStrand() keeps unstranded (*) junctions as they are
        grList <- GRangesList(mclapply(grList, invertStrand,
            mc.cores = maxCores
        ))
    }

    ## get into GRanges object of unique junctions
    fullGR <- unlist(grList)
    if (!strandSpecific) strand(fullGR) <- "*"

    fullGR <- fullGR[!duplicated(fullGR)] # or unique(fullGR)
    fullGR <- sort(fullGR)
    fullGR$count <- NULL

    cli::cli_inform(c(
        "i" = "{format(Sys.time())} there are {length(fullGR)} total
        junctions"
    ))
    cli::cli_inform(c("i" = "{format(Sys.time())} populating count matrix"))

    jNames <- paste0(
        as.character(seqnames(fullGR)), ":", start(fullGR), "-",
        end(fullGR), "(", as.character(strand(fullGR)), ")"
    )

    ## match GRanges
    options(warn = -1)
    mList <- mclapply(grList, match, fullGR,
        ignore.strand = !strandSpecific, mc.cores = maxCores
    )
    options(warn = 0)

    countList <- mList # initiate
    M <- length(jNames)

    ## fill in matrix
    cli::cli_inform(c("i" = "{format(Sys.time())} filling in the count matrix"))
    for (i in seq(along = grList)) {
        if (i %% 25 == 0) cli::cli_inform(".")
        cc <- rep(0, M)
        ## Add up the counts of the junctions of a sample that match the same
        ## row, such as the + and - versions of a junction when
        ## strandSpecific = FALSE, instead of keeping only the last one
        if (length(mList[[i]]) > 0) {
            counts <- rowsum(theData[[i]]$count, mList[[i]])
            cc[as.integer(rownames(counts))] <- counts[, 1]
        }
        countList[[i]] <- Rle(cc)
    }
    countDF <- DataFrame(countList, row.names = jNames, check.names = FALSE)

    names(fullGR) <- jNames
    ## return matrix and GRanges object
    out <- list(countDF = countDF, anno = fullGR)
    return(out)
}
