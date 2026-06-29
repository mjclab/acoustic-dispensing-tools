# visualise_dispense_map.R
# =============================================================================
# PURPOSE
#   Reads EDC Biosystems ATS100 acoustic dispense map .txt files (tab-delimited, one row per
#   dispense event) and renders a 384-well plate visualisation as a PNG.
#   Dispensed wells are coloured blue proportional to volume (nl); empty
#   wells are white; thin black grid lines separate every well.
#

# INPUT FILE FORMAT (expected columns)
#   T_Row      integer 1–16   target plate row
#   T_Column   integer 1–24   target plate column
#   Source ID  string         source plate identifier (not used in plot)
#   S_Row      integer        source well row        (not used in plot)
#   S_Column   integer        source well column     (not used in plot)
#   Volume (nl) numeric       volume dispensed in nanolitres
#
# OUTPUT
#   One PNG per .txt file, saved alongside it:
#     <filename>.png          individual dispense map
#   One PNG per folder (when >1 non-control file present):
#     <foldername>_sum_map.png   cumulative volume across all non-control files
#
# VOLUME HANDLING
#   - Multiple dispense events to the same target well are SUMMED, both within
#     a single file (build_plate_grid) and across files (build_combined_plate_grid).
#   - Files whose names contain "control" (case-insensitive) are excluded from
#     the sum map but still get their own individual PNG.
#
# FUNCTIONS
#   read_dispense_map(path)            read + validate one .txt file
#   build_plate_grid(df)               aggregate to full 16x24 well grid
#   plot_dispense_map(plate_df, ...)   ggplot2 render + ggsave
#   visualise_dispense_map(txt_path)   single-file pipeline
#   build_combined_plate_grid(paths)   merge + sum grids from multiple files
#   save_sum_map(folder, txt_paths)    build and save a folder sum-map PNG
#   batch_visualise_dispense_maps(base_path, force)
#                                      recursive batch runner for all .txt
#                                      files found under base_path
#
# USAGE
#   source("visualise_dispense_map.R")
#   batch_visualise_dispense_maps("C:/data")          # all folders, skip existing
#   batch_visualise_dispense_maps("C:/data", force=TRUE) # regenerate all
#   visualise_dispense_map("C:/data/AP1629/AP001629_B1001_edited.txt") # single
#
# DEPENDENCIES
#   ggplot2 (>= 3.4 for linewidth; use size= for older versions)
#   tools   (base R)
#
# NOTES
#   - PNG dimensions: 10 x 6 inches at 150 dpi
#   - Row labels: A–P (row 1 = A at top, row 16 = P at bottom)
#   - Column labels: 1–24
# =============================================================================


#user entry
basepath<- "Y:/Projects/EU-OS_IMPULSE/WP5_RINGTEST/K562_assay_maps_text_files"
#end user entry

library(ggplot2)

# ── readers / builders ───────────────────────────────────────────────────────

#' Read and validate a dispense-map text file
#' @param path  Full path to the tab-delimited .txt file
#' @return data.frame with normalised column names incl. T_Row, T_Column,
#'         Volume_nl
read_dispense_map <- function(path) {
  df       <- read.delim(path, stringsAsFactors = FALSE, check.names = TRUE)
  names(df) <- make.names(names(df))          # "Volume (nl)" → "Volume..nl."
  required <- c("T_Row", "T_Column", "Volume..nl.")
  missing  <- setdiff(required, names(df))
  if (length(missing))
    stop("Missing expected columns: ", paste(missing, collapse = ", "))
  df$Volume_nl <- df$Volume..nl.
  df
}

#' Build a full 16 × 24 well grid, summing volume per well
#' @param df  Output of read_dispense_map()
#' @return data.frame: one row per well; columns row, col, total_nl
build_plate_grid <- function(df) {
  grid <- expand.grid(row = 1:16, col = 1:24)
  agg  <- aggregate(Volume_nl ~ T_Row + T_Column, data = df, FUN = sum)
  names(agg) <- c("row", "col", "total_nl")
  merged <- merge(grid, agg, by = c("row", "col"), all.x = TRUE)
  merged$total_nl[is.na(merged$total_nl)] <- 0
  merged
}

# ── plot ─────────────────────────────────────────────────────────────────────

#' Generate and save the plate visualisation
#' @param plate_df  Output of build_plate_grid()
#' @param out_path  Full path for the output PNG
#' @param title     Plot title string
plot_dispense_map <- function(plate_df, out_path, title = "") {
  max_vol <- max(plate_df$total_nl, na.rm = TRUE)
  # Avoid degenerate colour scale if nothing was dispensed
  if (max_vol == 0) max_vol <- 1
  
  p <- ggplot(plate_df, aes(x = col, y = row, fill = total_nl)) +
    geom_tile(colour = "black", linewidth = 0.2) +
    scale_fill_gradient(
      low    = "white",
      high   = "steelblue",
      limits = c(0, max_vol),
      name   = "Volume (nl)"
    ) +
    scale_x_continuous(breaks = 1:24, expand = c(0, 0)) +
    scale_y_reverse(
      breaks = 1:16,
      labels = LETTERS[1:16],   # A (row 1) at top → P (row 16) at bottom
      expand = c(0, 0)
    ) +
    coord_fixed() +
    labs(title = title, x = NULL, y = NULL) +
    theme_minimal(base_size = 9) +
    theme(
      panel.grid      = element_blank(),
      axis.ticks      = element_blank(),
      plot.title      = element_text(hjust = 0.5, face = "bold"),
      legend.position = "right"
    )
  
  ggsave(out_path, plot = p, width = 10, height = 6, dpi = 150, bg = "white")
  message("Saved: ", out_path)
}

# ── entry point ──────────────────────────────────────────────────────────────

#' Full pipeline: read → build grid → plot → save PNG
#' @param txt_path  Path to .txt file; opens file chooser if NULL
visualise_dispense_map <- function(txt_path = NULL) {
  if (is.null(txt_path)) txt_path <- file.choose()
  df       <- read_dispense_map(txt_path)
  plate_df <- build_plate_grid(df)
  stem     <- tools::file_path_sans_ext(basename(txt_path))
  out_path <- file.path(dirname(txt_path), paste0(stem, ".png"))
  plot_dispense_map(plate_df, out_path, title = stem)
}





# ── sum-map helpers ───────────────────────────────────────────────────────────

#' Read and sum plate grids from multiple txt files into one grid
#' @param paths  Character vector of .txt file paths
#' @return data.frame: row, col, total_nl  (volumes summed across all files)
build_combined_plate_grid <- function(paths) {
  grids <- lapply(paths, function(f) build_plate_grid(read_dispense_map(f)))
  combined <- do.call(rbind, grids)
  agg <- aggregate(total_nl ~ row + col, data = combined, FUN = sum)
  # Ensure full 16x24 grid is present (empty wells stay 0)
  grid <- expand.grid(row = 1:16, col = 1:24)
  merged <- merge(grid, agg, by = c("row", "col"), all.x = TRUE)
  merged$total_nl[is.na(merged$total_nl)] <- 0
  merged
}

#' Generate and save a sum-map PNG for one folder
#' @param folder     Folder path
#' @param txt_paths  Non-control .txt files in that folder (already filtered)
#' @param force      Overwrite existing PNG
save_sum_map <- function(folder, txt_paths, force = FALSE) {
  out_png <- file.path(folder, paste0(basename(folder), "_sum_map.png"))
  
  if (!force && file.exists(out_png)) {
    message("Skipping sum map (PNG exists): ", out_png)
    return(invisible(NULL))
  }
  tryCatch({
    plate_df <- build_combined_plate_grid(txt_paths)
    n        <- length(txt_paths)
    title    <- sprintf("Sum map — %s  (%d files)", basename(folder), n)
    plot_dispense_map(plate_df, out_png, title = title)
  }, error = function(e) {
    message("ERROR building sum map for ", folder, ": ", conditionMessage(e))
  })
}



#' Process every dispense-map .txt found under base_path (recursive)
#' Skips files that already have a matching .png unless force = TRUE
#' Errors on individual files are caught and reported without stopping the loop
#'
#' @param base_path  Root folder to search (all sub-folders included)
#' @param force      Re-generate PNG even if it already exists (default FALSE)
batch_visualise_dispense_maps <- function(base_path, force = FALSE) {
  txt_files <- list.files(base_path,
                          pattern    = "\\.txt$",
                          recursive  = TRUE,
                          full.names = TRUE)
  
  if (length(txt_files) == 0) {
    message("No .txt files found under: ", base_path)
    return(invisible(NULL))
  }
  
  message(sprintf("Found %d .txt file(s) – starting...", length(txt_files)))
  
  results <- lapply(txt_files, function(f) {
    out_png <- file.path(dirname(f),
                         paste0(tools::file_path_sans_ext(basename(f)), ".png"))
    if (!force && file.exists(out_png)) {
      message("Skipping (PNG exists): ", basename(f))
      return(list(file = f, status = "skipped"))
    }
    tryCatch({
      visualise_dispense_map(f)
      list(file = f, status = "ok")
    }, error = function(e) {
      message("ERROR in ", basename(f), ": ", conditionMessage(e))
      list(file = f, status = "error", message = conditionMessage(e))
    })
  })
  
  # Summary
  statuses <- sapply(results, `[[`, "status")
  message(sprintf("Done.  ok: %d  skipped: %d  errors: %d",
                  sum(statuses == "ok"),
                  sum(statuses == "skipped"),
                  sum(statuses == "error")))
  
  # ── NEW: per-folder sum maps ──────────────────────────────────────────────
  folders <- unique(dirname(txt_files))
  
  lapply(folders, function(folder) {
    folder_files   <- txt_files[dirname(txt_files) == folder]
    non_ctrl_files <- folder_files[!grepl("control", basename(folder_files),
                                          ignore.case = TRUE)]
    if (length(non_ctrl_files) > 1) {
      message(sprintf("Sum map for %s (%d non-control files)",
                      basename(folder), length(non_ctrl_files)))
      save_sum_map(folder, non_ctrl_files, force = force)
    }
  })
  # ─────────────────────────────────────────────────────────────────────────
  
  invisible(results)
}


# ── run ──────────────────────────────────────────────────────────────────────
batch_visualise_dispense_maps(basepath)
# Re-run and overwrite existing PNGs:
# batch_visualise_dispense_maps(basepath, force = TRUE)

# ── run ──────────────────────────────────────────────────────────────────────
#visualise_dispense_map()
# or: 
#path <- file.path(basepath, "AP1629/AP001629_B1001_edited.txt")
#visualise_dispense_map(path) #"C:/data/AP001629_B1001_edited.txt")
