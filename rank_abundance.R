
library(dplyr)
library(ggplot2)
library(ggrepel)

proteins_of_interest <- c(
  "P26038",
  "P04406",
  "O75955",
  "O14672",
  "P21926",
  "P50995",
  "P08962",
  "P60033",
  "O00560",
  "Q99816"
  )
abundance <- raw[, 23:28]
colnames(abundance) <- paste0("F", 1:6)

abundance$Accession <- as.character(raw$Accession)

abundance <- abundance %>%
  mutate(
    across(
      F1:F6,
      ~ as.numeric(as.character(.))
    )
  )

abundance$Description <- as.character(
  raw$Description
)
abundance <- abundance %>%
  mutate(
    GeneName = sub(
      ".*GN=([^ ]+).*",
      "\\1",
      Description
    )
  )

abundance$GeneName[
  !grepl("GN=", abundance$Description)
] <- NA

abundance %>%
  filter(
    Accession %in% proteins_of_interest
  ) %>%
  dplyr::select(
    Accession,
    GeneName,
    Description
  )

abundance_log2_rank <- abundance %>%
  mutate(
    across(
      F1:F6,
      ~ log2(.x + 1)
    )
  )
rank_df <- abundance_log2_rank %>%
  mutate(
    MeanLog2Abundance = rowMeans(
      across(F1:F6),
      na.rm = TRUE
    )
  ) %>%
  arrange(
    desc(MeanLog2Abundance)
  ) %>%
  mutate(
    Rank = row_number(),
    
    ProteinOfInterest =
      Accession %in% proteins_of_interest
  )


cat(
  "Proteins of interest found:",
  sum(rank_df$ProteinOfInterest),
  "of",
  length(proteins_of_interest),
  "\n"
)

rank_df %>%
  filter(ProteinOfInterest) %>%
  dplyr::select(
    Accession,
    GeneName,
    MeanLog2Abundance,
    Rank
  )

ggplot(
  rank_df,
  aes(
    x = Rank,
    y = MeanLog2Abundance
  )
) +

  geom_point(
    data = rank_df %>%
      filter(!ProteinOfInterest),
    alpha = 0.35,
    size = 1.5
  ) +
  
  geom_point(
    data = rank_df %>%
      filter(ProteinOfInterest),
    color="red",
    size = 4
  ) +
  
  geom_text_repel(
    data = rank_df %>%
      filter(ProteinOfInterest),
    aes(
      label = GeneName
    ),
    size = 4,
    max.overlaps = Inf
  ) +
  
  theme_classic(
    base_size = 16
  ) +
  
  labs(
    title = "Protein Rank-Abundance",
    subtitle = "Proteins of Interest Highlighted",
    x = "Protein Rank",
    y = "Mean log2 Abundance"
  )
