# Minimal command-line parsing shared by the plotting scripts. Hand-rolled rather than optparse,
# so the `ggnet` environment needs no extra package.
#
# parse_opts(defaults, flags, usage)
#   defaults  named list of options and their default values. A numeric default means the value
#             from the command line is converted with as.numeric; a character vector default
#             (e.g. conditions) takes every following value up to the next --option.
#   flags     names of switches that take no value (e.g. "consensus"); default FALSE.
#   usage     text printed by --help.
# Unknown options stop with an error. Anything not starting with "--" is returned in $positional.
#
# Options an individual script does not define are simply not accepted, so a typo fails loudly
# instead of being ignored.

parse_opts <- function(defaults, flags = character(0), usage = "") {
    opt <- defaults
    for (f in flags) opt[[f]] <- FALSE
    opt$positional <- character(0)

    args <- commandArgs(trailingOnly = TRUE)
    if (any(args %in% c("--help", "-h"))) {
        cat(usage, "\n", sep = "")
        quit(status = 0)
    }

    i <- 1L
    while (i <= length(args)) {
        a <- args[i]
        if (!startsWith(a, "--")) {
            opt$positional <- c(opt$positional, a)
            i <- i + 1L
            next
        }
        key <- sub("^--", "", a)
        if (key %in% flags) {
            opt[[key]] <- TRUE
            i <- i + 1L
            next
        }
        if (!key %in% names(defaults)) {
            stop("unknown option --", key, "\n", usage, call. = FALSE)
        }
        # take every value up to the next --option; only a vector default takes more than one
        # (a zero-length default, e.g. character(0), means "unset vector" and also takes many)
        j <- i + 1L
        while (j <= length(args) && !startsWith(args[j], "--")) j <- j + 1L
        vals <- args[seq.int(i + 1L, length.out = j - i - 1L)]
        if (length(vals) == 0) stop("--", key, " needs a value", call. = FALSE)
        if (length(vals) > 1 && length(defaults[[key]]) == 1) {
            stop("--", key, " takes one value, got: ", paste(vals, collapse = " "), call. = FALSE)
        }
        opt[[key]] <- if (is.numeric(defaults[[key]])) as.numeric(vals) else vals
        i <- j
    }
    opt
}

# Directory holding this file, so a script can find ../resources regardless of where it is run from.
script_dir <- function() {
    f <- grep("^--file=", commandArgs(), value = TRUE)
    if (length(f) == 0) return(getwd())
    dirname(normalizePath(sub("^--file=", "", f[1])))
}
