library(readxl)
library(readr)
library(dplyr)
library(ggplot2)
library(pRoloc)
library(pRolocdata)

raw <- read_excel(
    "C:/Users/ds_lab_stemmer/Downloads/2808 Processed Data/2808 Processed Data/2808_TrypsinShave_MC_Final.xlsx",
    col_names = TRUE             
)


raw <- raw[-(1:20), ]           


raw <- raw %>% filter(!is.na(Accession), Accession != "")


raw$total_abund <- rowSums(
    sapply(raw[, 23:28], function(x) as.numeric(as.character(x))),
    na.rm = TRUE
)


data("hyperLOPITU2OS2017")
set.seed(11)
tsne_coords <- plot2D(
    hyperLOPITU2OS2017,
    method = "t-SNE",
    fcol   = "assignment"
)

ref_df <- data.frame(
    accession = sub("-.*", "", featureNames(hyperLOPITU2OS2017)),
    TSNE1     = tsne_coords[, 1],
    TSNE2     = tsne_coords[, 2],
    marker    = as.character(fData(hyperLOPITU2OS2017)$assignment),
    stringsAsFactors = FALSE
)


overlay_df <- inner_join(
    ref_df,
    raw %>% dplyr::select(Accession, total_abund),
    by = c("accession" = "Accession")
)

overlay_known   <- overlay_df %>% filter(marker != "unknown")
overlay_unknown <- overlay_df %>% filter(marker == "unknown")


label_df <- overlay_known %>%
    group_by(marker) %>%
    summarise(
        x = median(TSNE1, na.rm = TRUE),
        y = median(TSNE2, na.rm = TRUE),
        spread_x = sd(TSNE1, na.rm = TRUE),
        spread_y = sd(TSNE2, na.rm = TRUE),
        .groups = "drop"
    )

label_map <- c(
    "MITOCHONDRIA" = "M",
    "ER"           = "ER",
    "CYTOSOL"      = "C",
    "NUCLEUS"      = "N",
    "PM"           = "P",
    "GOLGI"        = "G",
    "LYSOSOME"     = "L",
    "PEROXISOME"   = "PX",
    "PROTEASOME"   = "PR"
)

label_df$label <- label_map[label_df$marker]
label_df$x <- label_df$x + 0.08 * label_df$spread_x
label_df$y <- label_df$y + 0.08 * label_df$spread_y


size_breaks <- quantile(
    overlay_known$total_abund,
    probs = c(0.20, 0.40, 0.60, 0.80, 0.95),
    na.rm = TRUE
)


ggplot() +
    geom_point(
        data = ref_df,
        aes(TSNE1, TSNE2),
        color = "grey70", size = 1.8, alpha = 0.5
    ) +
    stat_ellipse(
        data = ref_df %>% filter(marker != "unknown"),
        aes(TSNE1, TSNE2, group = marker),
        type = "norm",
        level = 0.95,
        linewidth = 1.1,
        alpha = 0.8,
        color = "black"
    ) +
    geom_point(
        data = overlay_df,
        aes(TSNE1, TSNE2, size = total_abund),
        color = "blue", alpha = 0.45
    ) +
    geom_text(
        data = label_df,
        aes(x, y, label = label),
        size = 6, fontface = "bold"
    ) +
    scale_size_binned(
        range  = c(2, 10),
        breaks = size_breaks,
        labels = c("Q20", "Q40", "Q60", "Q80", "Q95")
    ) +
    theme_classic(base_size = 16) +
    labs(
        title = "EV Proteins Projected onto hyperLOPITU2OS2017 t-SNE",
        x = "t-SNE 1",
        y = "t-SNE 2",
        size = "Abundance"
    )