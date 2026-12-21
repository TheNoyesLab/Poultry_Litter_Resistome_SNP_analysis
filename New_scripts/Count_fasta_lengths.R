count_fasta_lengths <- function(fasta_file) {
  
  lines <- readLines(fasta_file)
  header_idx <- grep("^>", lines)
  
  if (length(header_idx) == 0) {
    stop("No FASTA headers found. Headers should begin with '>'.")
  }
  
  headers <- sub("^>", "", lines[header_idx])
  end_idx <- c(header_idx[-1] - 1, length(lines))
  
  seq_lengths <- numeric(length(header_idx))
  
  for (i in seq_along(header_idx)) {
    seq_lines <- lines[(header_idx[i] + 1):end_idx[i]]
    seq <- paste(seq_lines, collapse = "")
    seq <- gsub("\\s+", "", seq)
    seq_lengths[i] <- nchar(seq)
  }
  
  length_table <- data.frame(
    header = headers,
    length = seq_lengths
  )
  
  return(length_table)
}