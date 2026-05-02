rm(list = ls())
library(tidyverse)
library(httr2)
library(jsonlite)
library(openxlsx2)
library(Biostrings)
library(ggmsa)
library(ggpubr)
library(msa)
library(seqinr)
library(bio3d)

BVBRC_username <- ""
BVBRC_password <- ""
query_field    <- "patric_id"
input_file     <- "/home/USER/Downloads/Website/Serratia_recA_example_data.xlsx"
#--------------------------USER INPUTS!!!---------------------------------------

fasta_flat_dir <- "fasta_flat"
fasta_prod_dir <- "fasta_by_gene"
align_dir      <- "fasta_aligned"
heatmap_dir    <- "fasta_aligned/heatmaps"

input <- read_xlsx(input_file, col_names = FALSE)

strain_names <- input[1, ] |> unlist() |> as.character()
id_rows      <- input[-1, ]   

normalize_id <- function(id) {
  id |>
    gsub("fig\\|", "", x = _) |>
    gsub("\\.peg\\.", "_peg", x = _)
}

id_to_strain <- map2(
  as.list(id_rows),
  strain_names,
  \(ids, sname) {
    clean_ids <- normalize_id(as.character(ids))
    setNames(rep(sname, length(clean_ids)), clean_ids)
  }
) |>
  unlist() |>
  (\(x) { names(x) <- gsub("^[A-Z]\\.", "", names(x)); x })() |>
  (\(x) x[!is.na(names(x)) & nchar(names(x)) > 0 & names(x) != "NA"])()

IDs <- id_rows |> unlist() |> na.omit() |> unique() |> as.character()
message("Loaded ", length(IDs), " unique IDs across ", length(strain_names), " strains")
message("Gene rows to process: ", nrow(id_rows), " (expect ", nrow(id_rows), " heatmaps)")

get_token <- function() {
  auth_resp <- request("https://user.patricbrc.org/authenticate") |>
    req_method("POST") |>
    req_body_form(username = BVBRC_username, password = BVBRC_password) |>
    req_perform()
  resp_body_string(auth_resp)
}
token_text <- get_token()
message("Authenticated successfully")

fetch_batch_json <- function(id_batch, retries = 3) {
  id_list   <- paste(utils::URLencode(id_batch, reserved = TRUE), collapse = ",")
  batch_url <- paste0(
    "https://www.bv-brc.org/api/genome_feature/",
    "?in(patric_id,(", id_list, "))&limit(", length(id_batch), ")"
  )
  for (attempt in seq_len(retries)) {
    result <- tryCatch({
      json_resp <- request(batch_url) |>
        req_headers(Accept = "application/json", Authorization = token_text) |>
        req_timeout(60) |>
        req_perform()
      data <- resp_body_json(json_resp, simplifyVector = TRUE)
      if (length(data) == 0) tibble() else as_tibble(data)
    }, error = function(e) {
      message("  Attempt ", attempt, " failed: ", e$message)
      NULL
    })
    if (!is.null(result)) return(result)
    Sys.sleep(2 ^ attempt)
  }
  warning("All retries failed for batch")
  tibble()
}

message("\nFetching JSON metadata for ", length(IDs), " IDs in chunks of 50...")
ID_chunks    <- split(IDs, ceiling(seq_along(IDs) / 50))
json_results <- map(seq_along(ID_chunks), \(i) {
  message("  Chunk ", i, "/", length(ID_chunks))
  Sys.sleep(1)
  fetch_batch_json(ID_chunks[[i]])
})
combined_df <- bind_rows(json_results)
message("JSON done. Rows fetched: ", nrow(combined_df))

id_to_product <- combined_df |>
  select(patric_id, product) |>
  filter(!is.na(product), !is.na(patric_id)) |>
  deframe()

dir.create(fasta_flat_dir, showWarnings = FALSE)

fetch_single_fasta <- function(id, retries = 3) {
  safe_id    <- gsub("[|.]", "_", id)
  fasta_file <- file.path(fasta_flat_dir, paste0(query_field, "_", safe_id, ".fasta"))
  
  if (file.exists(fasta_file)) {
    message("  Skipping (already exists): ", basename(fasta_file))
    return(invisible(NULL))
  }
  
  encoded_value <- utils::URLencode(id, reserved = TRUE)
  base_url <- paste0(
    "https://www.bv-brc.org/api/genome_feature/",
    "?eq(patric_id,", encoded_value, ")&limit(1)"
  )
  
  for (attempt in seq_len(retries)) {
    success <- tryCatch({
      fasta_resp <- request(base_url) |>
        req_headers(Accept = "application/dna+fasta", Authorization = token_text) |>
        req_timeout(60) |>
        req_perform()
      fasta_text <- resp_body_string(fasta_resp)
      if (nchar(trimws(fasta_text)) > 0) {
        writeLines(fasta_text, fasta_file)
        message("  FASTA saved: ", basename(fasta_file))
      } else {
        message("  Empty response for: ", id)
      }
      TRUE
    }, error = function(e) {
      message("  Attempt ", attempt, " failed for ", id, ": ", e$message)
      FALSE
    })
    if (success) return(invisible(NULL))
    Sys.sleep(2 ^ attempt)
  }
  warning("All retries failed for FASTA: ", id)
}

message("\nFetching FASTA for ", length(IDs), " IDs...")
walk(seq_along(IDs), \(i) {
  if (i %% 10 == 0) message("  Progress: ", i, "/", length(IDs))
  Sys.sleep(1)
  fetch_single_fasta(IDs[[i]])
})
message("FASTA fetch complete")

dir.create(fasta_prod_dir, showWarnings = FALSE)

clean_name <- function(name) {
  name |>
    str_replace_all("[^a-zA-Z0-9_\\-]", "_") |>
    str_replace_all("_{2,}", "_") |>
    str_trunc(80, ellipsis = "")
}

message("\nGrouping FASTAs row by row (", nrow(id_rows), " gene rows)...")

row_fasta_paths <- map(seq_len(nrow(id_rows)), \(row_i) {
  
  row_ids   <- id_rows[row_i, ] |> unlist() |> as.character()
  valid_ids <- row_ids[!is.na(row_ids) & row_ids != "NA" & nchar(row_ids) > 0]
  
  if (length(valid_ids) == 0) {
    message("  Row ", row_i, ": no valid IDs, skipping")
    return(NULL)
  }
  
  gene_label <- NA_character_
  for (id in valid_ids) {
    if (id %in% names(id_to_product)) {
      gene_label <- id_to_product[[id]]
      break
    }
  }
  gene_label <- if (is.na(gene_label)) paste0("gene_row_", row_i) else clean_name(gene_label)
  
  
  file_label <- paste0(sprintf("%04d", row_i), "_", gene_label)
  out_file   <- file.path(fasta_prod_dir, paste0(file_label, ".fasta"))
  
  fasta_contents <- map(valid_ids, \(id) {
    safe_id    <- gsub("[|.]", "_", id)
    fasta_file <- file.path(fasta_flat_dir, paste0(query_field, "_", safe_id, ".fasta"))
    if (file.exists(fasta_file)) readLines(fasta_file) else NULL
  }) |>
    compact() |>
    unlist()
  
  if (length(fasta_contents) == 0) {
    message("  Row ", row_i, ": no FASTA files found, skipping")
    return(NULL)
  }
  
  writeLines(fasta_contents, out_file)
  message("  Row ", row_i, " → ", file_label, " (", length(valid_ids), " strains)")
  return(out_file)
})

message("\nGrouping complete → ", fasta_prod_dir, "/")
message("  Files written: ", sum(!sapply(row_fasta_paths, is.null)), " / ", nrow(id_rows))

dir.create(align_dir, showWarnings = FALSE)

fasta_files <- row_fasta_paths |> compact() |> unlist()
message("\nAligning ", length(fasta_files), " gene FASTA files...")

walk(fasta_files, \(fasta_path) {
  tryCatch({
    base_name <- tools::file_path_sans_ext(basename(fasta_path))
    message("\nAligning: ", base_name)
    
    mySequences <- readDNAStringSet(fasta_path)
    
    if (length(mySequences) < 2) {
      message("  Skipping — only ", length(mySequences), " sequence found")
      return(invisible(NULL))
    }
    
    names(mySequences) <- gsub("fig\\|([0-9]+\\.[0-9]+)\\.peg\\.(\\d+)\\|.*",
                               "\\1_peg\\2", names(mySequences))
    
    alignment     <- msa(mySequences, method = "Muscle", type = "dna")
    aligned_fasta <- file.path(align_dir, paste0(base_name, "_aligned.fasta"))
    aligned_seqs  <- as(unmasked(alignment), "DNAStringSet")
    writeXStringSet(aligned_seqs, aligned_fasta)
    
    aligned_length <- nchar(gsub(" ", "", as.character(unmasked(alignment)[[1]])))
    message("  Aligned length: ", aligned_length)
    
    plot_file   <- file.path(align_dir, paste0(base_name, "_plot.pdf"))
    window_size <- 200
    starts      <- seq(1, aligned_length, by = window_size)
    
    plots <- map(starts, \(s) {
      e <- min(s + window_size - 1, aligned_length)
      ggmsa(aligned_fasta,
            start    = s, end = e,
            color    = "Chemistry_NT",
            font     = "DroidSansMono",
            seq_name = TRUE)
    })
    
    combined_plot <- ggarrange(plotlist = plots, ncol = 1)
    ggsave(plot_file, combined_plot, width = 20, height = length(starts) * 3,
           limitsize = FALSE)
    
    message("  Saved: ", basename(aligned_fasta))
    message("  Saved: ", basename(plot_file))
    
  }, error = function(e) {
    message("  ERROR on ", basename(fasta_path), ": ", e$message)
  })
})

dir.create(heatmap_dir, showWarnings = FALSE, recursive = TRUE)

aligned_files <- list.files(align_dir, pattern = "_aligned\\.fasta$", full.names = TRUE)
message("\nFound ", length(aligned_files), " aligned FASTA files → generating heatmaps...")

resolve_strain <- function(raw_label) {
  if (raw_label %in% names(id_to_strain)) return(id_to_strain[[raw_label]])
  
  s2 <- gsub("^>", "", raw_label)
  if (s2 %in% names(id_to_strain)) return(id_to_strain[[s2]])
  
  s3 <- s2 |>
    gsub("fig\\|", "", x = _) |>
    gsub("\\.peg\\.", "_peg", x = _)
  if (s3 %in% names(id_to_strain)) return(id_to_strain[[s3]])
  
  s4             <- gsub("_peg", ".peg.", s3)
  partial_match  <- grep(s4, names(id_to_strain), value = TRUE, fixed = TRUE)
  if (length(partial_match) > 0) return(id_to_strain[[partial_match[1]]])
  
  partial_match2 <- grep(s2, names(id_to_strain), value = TRUE, fixed = TRUE)
  if (length(partial_match2) > 0) return(id_to_strain[[partial_match2[1]]])
  
  return(raw_label)   
}

walk(aligned_files, \(aligned_path) {
  base_name <- tools::file_path_sans_ext(basename(aligned_path))
  base_name <- gsub("_aligned$", "", base_name)
  message("\nHeatmap: ", base_name)
  
  tryCatch({
    aln <- read.fasta(aligned_path)
    ide <- seqidentity(aln)
    
    ide_file <- file.path(align_dir, paste0(base_name, "_identity.csv"))
    write.csv(ide, ide_file)
    
    raw_labels    <- rownames(ide)
    strain_labels <- sapply(raw_labels, resolve_strain, USE.NAMES = FALSE)
    
    unmatched <- raw_labels[strain_labels == raw_labels]
    if (length(unmatched) > 0) {
      message("  WARNING — unmatched labels: ", paste(unmatched, collapse = ", "))
      message("  Sample id_to_strain keys:   ",
              paste(head(names(id_to_strain), 5), collapse = " | "))
    }
    
    rownames(ide) <- strain_labels
    colnames(ide) <- strain_labels
    
    n_seq        <- nrow(ide)
    pdf_size     <- max(8, n_seq * 0.4)
    heatmap_file <- file.path(heatmap_dir, paste0(base_name, "_heatmap.pdf"))
    
    pdf(heatmap_file, width = pdf_size, height = pdf_size)
    heatmap(ide,
            Rowv    = NA,
            Colv    = NA,
            scale   = "none",
            col     = colorRampPalette(c("blue", "red"))(100),
            main    = base_name,
            margins = c(10, 10))
    dev.off()
    
    message("  Saved: ", basename(ide_file))
    message("  Saved: ", basename(heatmap_file))
    
  }, error = function(e) {
    message("  ERROR on ", base_name, ": ", e$message)
  })
})

#-----------------------------Done---------------------------------------------
message("\nAll done!")
message("  Flat FASTAs  → ", fasta_flat_dir, "/")
message("  By-gene      → ", fasta_prod_dir, "/")
message("  Alignments   → ", align_dir, "/")
message("  Heatmaps     → ", heatmap_dir, "/  (", length(aligned_files), " total)")
