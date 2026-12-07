# Script header ----
# Programmed on: 08/03/2026
# Programmed by: Kairi Tanaka
# Programmed to: analyze rumen metagenomics data
# Last modified on: N/A
# Last modified by: N/A
# Last modified to: N/A

# Load packages ----
packages <- c("tidyverse", "ggpubr", "xlsx", "ggh4x")
lapply(packages, library, character.only = TRUE)

# Load data ----
mpa_relab <- read.delim(file = "./intermediate_data/biobakery_run_July2026/profiles/merged_mpa_table_relab.tsv", skip = 1)
mpa_count <- read.delim(file = "./intermediate_data/biobakery_run_July2026/profiles/merged_mpa_table_count.tsv")
gtdb_relab <- read.delim(file = "./intermediate_data/biobakery_run_July2026/profiles/merged_gtdb_table_relab.tsv", skip = 1)

# Clean data ----
gtdb_tax_levels <- c("Kingdom", "Phylum", "Order", "Class", "Family", "Genus", "Species")
gtdb_relab_clean <- 
  gtdb_relab |> 
  filter(str_detect(clade_name, "s__")) |> 
  pivot_longer(cols = -clade_name, names_to = "samplename", values_to = "relab") |> 
  separate(col = "clade_name", sep = "\\;", into = gtdb_tax_levels) |> 
  mutate_at(gtdb_tax_levels, ~ str_remove(., "\\w{1}__")) |> 
  mutate(
    Species = case_when(
      Species=="" & Genus!="" ~ paste0("Unknown g__", Genus),
      Species=="" & Genus=="" & Family!="" ~ paste0("Unknown f__", Family),
      Species=="" & Genus=="" & Family=="" & Class!=""  ~ paste0("Unknown c__", Class),
      Species=="" & Genus=="" & Family=="" & Class=="" & Order!="" ~ paste0("Unknown o__", Order),
      Species=="" & Genus=="" & Family=="" & Class=="" & Order=="" & Phylum!="" ~ paste0("Unknown p__", Phylum),
      Species=="" & Genus=="" & Family=="" & Class=="" & Order=="" & Phylum=="" & Kingdom!="" ~ paste0("Unknown k__", Kingdom),
      TRUE ~ Species
    )
  ) |> 
  mutate(
    sample_source = case_when(
      str_detect(samplename, "Dairy") ~ "Dairy",
      str_detect(samplename, "Elsie") ~ "Heifer 1",
      str_detect(samplename, "Goober") ~ "Steer",
      str_detect(samplename, "Party") ~ "Heifer 2",
      str_detect(samplename, "Violet") ~ "Cow",
      str_detect(samplename, "38") ~ "Steer",
      str_detect(samplename, "42") ~ "Steer",
      str_detect(samplename, "43") ~ "Heifer 2",
      str_detect(samplename, "45") ~ "Dairy",
      TRUE ~ NA_character_
    ),
    sample_type = case_when(
      str_detect(samplename, "Feces") ~ "Feces",
      str_detect(samplename, "Rumen") ~ "Rumen",
      str_detect(samplename, "Sewage") ~ "Sewage",
      str_detect(samplename, "38") ~ "Rumen",
      str_detect(samplename, "42") ~ "Feces",
      str_detect(samplename, "43") ~ "Feces",
      str_detect(samplename, "45") ~ "Sewage",
      TRUE ~ NA_character_
    ),
    sample_type = factor(
      sample_type,
      levels = c("Rumen", "Feces", "Sewage")
    ),
    seq_type = case_when(
      str_detect(samplename, "45") ~ "Deep", 
      str_detect(samplename, "38|42|43") ~ "Deep",
      TRUE ~ "Shallow"
    ),
    seq_type = factor(seq_type, levels = c("Shallow", "Deep")),
    unknown_sp = if_else(
      str_detect(Species, "Unknown|sp\\d+"),
      "Unknown",
      "Known"
    ),
    unknown_gen = if_else(
      str_detect(Genus, "Unknown|\\d+"),
      "Unknown",
      "Known"
    )
  )
# view(gtdb_relab_clean)

# Set theme ----
theme_set(
  cowplot::theme_cowplot() +
  theme(
    plot.background = element_rect(color = "white", fill = "white"),
    panel.background = element_rect(color = "white", fill = "white"),
    strip.background = element_rect(color = "white", fill = "white")
  )
)
# view(gtdb_relab_clean)

# Summarize data by known/unknown species ----
gtdb_relab_clean_sum <- 
  gtdb_relab_clean |> 
  summarize(
    relab = sum(relab, na.rm = TRUE),
    .by = c("sample_source", "sample_type", "seq_type", "unknown_sp")
  ) |> 
  mutate(
    sample_source2 = paste0(sample_source," (",seq_type,")"),
    sample_source2 = factor(
      sample_source2,
      levels = c(
        "Steer (Deep)",
        "Steer (Shallow)",
        "Heifer 2 (Deep)",
        "Heifer 2 (Shallow)",
        "Heifer 1 (Shallow)",
        "Cow (Shallow)",
        "Dairy (Deep)",
        "Dairy (Shallow)"
      ),
      labels = c(
        "Cow 4 (Deep)",
        "Cow 4 (Shallow)",
        "Cow 3 (Deep)",
        "Cow 3 (Shallow)",
        "Cow 2 (Shallow)",
        "Cow 1 (Shallow)",
        "Dairy (Deep)",
        "Dairy (Shallow)"
      )
    )
  ) 

# Get the average values per sample type ----
gtdb_relab_clean_sum2 <- 
  gtdb_relab_clean_sum |> 
  summarize(
    sd = sd(relab, na.rm = TRUE),
    relab = mean(relab, na.rm = TRUE),
    .by = c("sample_type", "unknown_sp")
  ) |> 
  mutate(
    sample_source2 = "Average",
    relab2 = if_else(
      unknown_sp=="Known", 100, relab
    )
  )
gtdb_relab_clean_sum2

## Visualize data ----
gtdb_relab_clean_sum_gg <- gtdb_relab_clean_sum |> 
  ggplot(mapping = aes(y = sample_source2, x = relab)) +
  geom_col(color = "black", mapping = aes(fill = unknown_sp)) +
  geom_col(data = gtdb_relab_clean_sum2, color = "black", mapping = aes(fill = unknown_sp)) +
  geom_errorbar(data = gtdb_relab_clean_sum2, mapping = aes(x = relab2, xmin = relab2-sd, xmax = relab2+sd, color = unknown_sp), show.legend = FALSE, width = 0.25) +
  # facet_grid2(rows = vars(sample_type), scales = "free_y", space = "free_y", remove_labels = TRUE) +
  ggforce::facet_col(~sample_type, scales = "free_y", space = "free") +
  labs(y = "", x = "Relative abundance (%)", fill = "Species", color = "Species") +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(0, 25, 50, 75, 100)) +
  scale_x_continuous(expand = expansion(mult = c(0,0.005)), breaks = c(0, 25, 50, 75, 100)) +
  scale_fill_manual(values = c("grey70", "black")) +
  scale_color_manual(values = c("black", "white")) +
  guides(fill = guide_legend(reverse = TRUE)) +
  theme(
    plot.margin = unit(c(10,20,10,0), unit = "pt"),
    legend.position = "top",
    legend.justification = "center"
  )
gtdb_relab_clean_sum_gg
# ggsave(
#   filename = "processed_data/figures/mpa_bar_sum_sp.png",
#   units = "in", width = 6, height = 6, dpi = 320
# )
 
# Show values ----
gtdb_relab_clean_sum |> 
  arrange(sample_type, sample_source, seq_type) 
  # view()

# Summarize the number of spp. ----
gtdb_sp_sum <- 
  gtdb_relab_clean |> 
  filter(relab > 0) |> 
  summarize(
    n = n(),
    .by = c("sample_source", "sample_type", "seq_type", "unknown_sp")
  ) |> 
  merge(
    gtdb_relab_clean |> 
      filter(relab > 0 & Kingdom == "Bacteria") |> 
      summarize(
        n_bac = n(),
        .by = c("sample_source", "sample_type", "seq_type", "unknown_sp")
      ) 
  ) |> 
  merge(
    gtdb_relab_clean |> 
      filter(relab > 0 & Kingdom == "Archaea") |> 
      summarize(
        n_arc = n(),
        .by = c("sample_source", "sample_type", "seq_type", "unknown_sp")
      ),
    all = T
  ) |> 
  pivot_wider(
    names_from = "unknown_sp",
    values_from = starts_with("n")
  ) |> 
  merge(
    gtdb_relab_clean |> 
      filter(relab > 0) |> 
      summarize(
        n_total = n(),
        .by = c("sample_source", "sample_type", "seq_type")
      ),
    all = T
  ) |> 
  arrange(sample_type, sample_source, seq_type)
# view(gtdb_sp_sum)

gtdb_relab_clean |> 
  filter(relab>0) |> 
  ggplot(mapping=aes(x=unknown_sp, y=relab, fill=sample_type)) +
  geom_violin() +
  geom_boxplot() +
  geom_point(position=position_jitterdodge(dodge.width=0.75, jitter.width=0.25), shape=21) +
  scale_y_continuous(trans="log10") +
  facet_wrap2(~Phylum)


# Summarize # of genera 
gtdb_relab_clean |> 
  filter(relab > 0) |>
  summarize(
    n = n_distinct(Genus),
    # .by = c("sample_type", "seq_type")
    .by = c("sample_type")
  )
#   sample_type seq_type     n
#   <fct>       <fct>    <int>
# 1 Sewage      Shallow     79
# 2 Sewage      Deep       238
# 3 Feces       Shallow     94
# 4 Feces       Deep       142
# 5 Rumen       Shallow     72
# 6 Rumen       Deep       160

#   sample_type     n
#   <fct>       <int>
# 1 Sewage        238
# 2 Feces         144
# 3 Rumen         160

# Summarize # of species 
gtdb_relab_clean |> 
  filter(relab > 0) |>
  summarize(
    n = n_distinct(Species),
    # .by = c("sample_type", "seq_type")
    .by = c("sample_type")
  )
#   sample_type seq_type     n
#   <fct>       <fct>    <int>
# 1 Sewage      Shallow    121
# 2 Sewage      Deep       411
# 3 Feces       Shallow    144
# 4 Feces       Deep       246
# 5 Rumen       Shallow    221
# 6 Rumen       Deep       462

#   sample_type     n
#   <fct>       <int>
# 1 Sewage        411
# 2 Feces         253
# 3 Rumen         477


# Summarize data by known/unknown genera ----
gtdb_relab_clean_sum_gen <- 
  gtdb_relab_clean |> 
  summarize(
    relab = sum(relab, na.rm = TRUE),
    .by = c("sample_source", "sample_type", "seq_type", "unknown_gen")
  ) |> 
  mutate(
    sample_source2 = paste0(sample_source," (",seq_type,")"),
    sample_source2 = factor(
      sample_source2,
      levels = c(
        "Steer (Deep)",
        "Steer (Shallow)",
        "Heifer 2 (Deep)",
        "Heifer 2 (Shallow)",
        "Heifer 1 (Shallow)",
        "Cow (Shallow)",
        "Dairy (Deep)",
        "Dairy (Shallow)"
      ),
      labels = c(
        "Cow 4 (Deep)",
        "Cow 4 (Shallow)",
        "Cow 3 (Deep)",
        "Cow 3 (Shallow)",
        "Cow 2 (Shallow)",
        "Cow 1 (Shallow)",
        "Dairy (Deep)",
        "Dairy (Shallow)"
      )
    )
  ) 

# Get the average values per sample type ----
gtdb_relab_clean_sum_gen2 <- 
  gtdb_relab_clean_sum_gen |> 
  summarize(
    sd = sd(relab, na.rm = TRUE),
    relab = mean(relab, na.rm = TRUE),
    .by = c("sample_type", "unknown_gen")
  ) |> 
  mutate(
    sample_source2 = "Average",
    relab2 = if_else(
      unknown_gen=="Known", 100, relab
    )
  )
gtdb_relab_clean_sum_gen2

## Visualize data ----
gtdb_relab_clean_sum_gen_gg <- gtdb_relab_clean_sum_gen |> 
  ggplot(mapping = aes(y = sample_source2, x = relab)) +
  geom_col(color = "black", mapping = aes(fill = unknown_gen)) +
  geom_col(data = gtdb_relab_clean_sum_gen2, color = "black", mapping = aes(fill = unknown_gen)) +
  geom_errorbar(data = gtdb_relab_clean_sum_gen2, mapping = aes(x = relab2, xmin = relab2-sd, xmax = relab2+sd, color = unknown_gen), show.legend = FALSE, width = 0.25) +
  # facet_grid2(rows = vars(sample_type), scales = "free_y", space = "free_y", remove_labels = TRUE) +
  ggforce::facet_col(~sample_type, scales = "free_y", space = "free") +
  labs(y = "", x = "Relative abundance (%)", fill = "Genus", color = "Genus") +
  # scale_x_continuous(expand = expansion(mult = c(0,0)), breaks = c(0, 25, 50, 75, 100)) +
  scale_x_continuous(expand = expansion(mult = c(0,0.005)), breaks = c(0, 25, 50, 75, 100)) +
  scale_fill_manual(values = c("grey70", "black")) +
  scale_color_manual(values = c("black", "white")) +
  guides(fill = guide_legend(reverse = TRUE)) +
  theme(
    plot.margin = unit(c(10,20,10,0), unit = "pt"),
    legend.position = "top",
    legend.justification = "center"
  )
gtdb_relab_clean_sum_gen_gg
# ggsave(
#   filename = "processed_data/figures/mpa_bar_sum_genus.png",
#   units = "in", width = 6, height = 6, dpi = 320
# )

# Combine plot ----
ggarrange(
  ggarrange(
    gtdb_relab_clean_sum_gen_gg + labs(fill="", color="") + theme(axis.title.x=element_blank(), plot.margin=margin(0,0,13,0,"pt"), legend.position="none"),
    gtdb_relab_clean_sum_gg + labs(fill="", color="") +     theme(axis.title.x=element_blank(), axis.text.y=element_blank(), plot.margin=margin(0,0,13,0,"pt"), legend.position="none"),
    widths = c(0.57,0.43),
    labels = c("A", "B")
  ) |> annotate_figure(fig.lab="Relative abundance (%)", fig.lab.pos="bottom"),
  get_legend(gtdb_relab_clean_sum_gen_gg +theme(legend.position="right") + labs(fill="", color="")) |> as_ggplot() + theme(plot.margin=margin(0,0,0,0,"pt"), plot.background=element_rect(color="white",fill="white")),
  # heights=c(0.05,0.95), nrow=2
  widths=c(0.85,0.15), nrow=1
)
# ggsave(
#   filename = "processed_data/figures/mpa_bar_sum_all_v2.png",
#   units = "in", width = 7, height = 5, dpi = 320
# )

# Show values ----
gtdb_relab_clean_sum_gen |> 
  arrange(sample_type, sample_source, seq_type) |> 
view()
