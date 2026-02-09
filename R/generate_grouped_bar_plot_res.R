#' Generate and Save Grouped Bar Graphs for Each Modified Residue Per Condition
#'
#' @return Grouped bar graphs for each modified residue in the data frame per condition
#' @export
#'
#' @examples generate_grouped_bar_plot_res()
#' @aliases generate_grouped_bar_plot_res
generate_grouped_bar_plot_res <- function() {
  cat("Select the Excel file containing the quantifiable residue level data: ")
  filepath <- file.choose()
  df_in <- readxl::read_excel(filepath)

  # ---- CLEAN UP KEY FIELDS (prevents hidden duplicates like "Ctrl" vs "Ctrl ") ----
  df_in <- df_in %>%
    dplyr::mutate(
      Condition = trimws(as.character(Condition)),
      Res       = trimws(as.character(Res)),
      MasterProteinAccessions = as.character(MasterProteinAccessions)
    )

  palettes <- list(
    "rainbow" = rainbow, "heat.colors" = heat.colors,
    "terrain.colors" = terrain.colors, "topo.colors" = topo.colors,
    "cm.colors" = cm.colors, "grayscale" = gray.colors,
    "blue_hues" = function(n) colorRampPalette(c("#084594", "#2171b5", "#6baed6", "#c6dbef"))(n),
    "viridis" = viridis::viridis, "plasma" = viridis::plasma, "inferno" = viridis::inferno
  )

  cat("Available color palettes:\n")
  for (i in seq_along(palettes)) cat(paste0(i, ": ", names(palettes)[i], "\n"))
  choice <- as.numeric(readline(prompt = "Select a color palette by number: "))
  if (is.na(choice) || choice < 1 || choice > length(palettes)) stop("Invalid palette choice.")

  # ---- COLORS: based on cleaned unique conditions ----
  condition_levels <- unique(df_in$Condition[!is.na(df_in$Condition)])
  condition_colors <- palettes[[choice]](length(condition_levels))
  names(condition_colors) <- condition_levels

  cat("Enter the new filename for the residue level data that will be saved (without extension): ")
  filename <- trimws(readline())

  # Properly aggregate across multiple peptides per residue (keeps Condition grouping)
  df_agg <- df_in %>%
    dplyr::group_by(MasterProteinAccessions, Res, Condition) %>%
    dplyr::summarise(
      EOM = mean(EOM, na.rm = TRUE),
      SD  = sqrt(mean(SD^2, na.rm = TRUE)),  # pooled standard deviation
      .groups = "drop"
    ) %>%
    dplyr::arrange(MasterProteinAccessions, Res)

  graph_output_directory <- file.path(dirname(filepath), paste0(filename, "_ProteinResidueBarGraphs"))
  dir.create(graph_output_directory, showWarnings = FALSE, recursive = TRUE)

  for (protein in unique(df_agg$MasterProteinAccessions)) {
    temp <- subset(df_agg, MasterProteinAccessions == protein)

    # ---- FIX: ensure factor levels are UNIQUE (does NOT drop any condition rows) ----
    temp$Res <- trimws(as.character(temp$Res))
    res_levels <- unique(temp$Res[!is.na(temp$Res)])   # unique x-axis categories per protein
    temp$Res <- factor(temp$Res, levels = res_levels)

    # Optional but recommended: lock Condition order to the palette naming
    temp$Condition <- factor(trimws(as.character(temp$Condition)), levels = condition_levels)

    fig <- ggplot2::ggplot(temp, ggplot2::aes(x = Res, y = EOM, fill = Condition)) +
      ggplot2::geom_bar(stat = "identity", position = ggplot2::position_dodge(width = 1)) +
      ggplot2::geom_errorbar(
        ggplot2::aes(ymin = EOM - SD, ymax = EOM + SD),
        width = 0.3, position = ggplot2::position_dodge(width = 1)
      ) +
      ggplot2::labs(
        title = paste(protein, "- Residue Level Modification"),
        x = "Residue", y = "Extent of Modification (EOM)", fill = "Condition"
      ) +
      ggplot2::theme_classic() +
      ggplot2::theme(
        text = ggplot2::element_text(size = 18),
        axis.text.x = ggplot2::element_text(angle = 45, hjust = 0.5),
        axis.title.x = ggplot2::element_text(margin = ggplot2::margin(t = 22)),
        plot.title = ggplot2::element_text(size = 22, face = "bold", hjust = 0.5)
      ) +
      ggplot2::scale_fill_manual(values = condition_colors, drop = FALSE)

    # ---- SAFER filename (protein accessions sometimes contain characters that break paths) ----
    safe_protein <- gsub("[^A-Za-z0-9_.-]+", "_", protein)
    file_out <- file.path(graph_output_directory, paste0(safe_protein, "_ResiduePlot.png"))

    ggplot2::ggsave(filename = file_out, plot = fig, device = "png", width = 12, height = 8, dpi = 300)
    cat("Saved plot for", protein, "at", file_out, "\n")
  }
}
