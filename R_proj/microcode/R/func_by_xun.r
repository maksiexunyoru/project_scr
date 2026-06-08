######### 1. Read and process the abundance table
process_abundance_data <- function(abundance_data, opt) {
    taxonomic_levels <- strsplit(rownames(abundance_data), ";")

    new_rownames <- sapply(taxonomic_levels, function(x) tail(x, 1))

    abundance_data <- abundance_data[!grepl("Other", new_rownames), ]
    taxonomic_levels <- taxonomic_levels[!grepl("Other", new_rownames)]

    new_rownames <- sapply(taxonomic_levels, function(x) tail(x, 1))

    for (i in 1:max(sapply(taxonomic_levels, length))) {
        duplicated_names <- duplicated(new_rownames) | duplicated(new_rownames, fromLast = TRUE)
        if (all(!duplicated_names)) {
            break
        }
        new_rownames[duplicated_names] <- sapply(taxonomic_levels[duplicated_names], function(x) paste(tail(x, i), collapse = ";"))
    }
    abundance_data <- abundance_data[!duplicated(new_rownames), ]
    new_rownames <- new_rownames[!duplicated(new_rownames)]

    rownames(abundance_data) <- new_rownames

    return(abundance_data)
}
######### 2. Filter the abundance table and metadata
filter_with_group <- function(abundance_data, metaData, opt) {
    if (opt$two_group) {
        selected_data <- c(opt$groupA, opt$groupB)


        metaData <- metaData[metaData[[1]] %in% selected_data, , drop = FALSE]

        abundance_data <- abundance_data[, colnames(abundance_data) %in% selected_data, drop = FALSE]
    }
    
    return(list(abundance_data, metaData))
}