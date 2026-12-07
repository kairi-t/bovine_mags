# Script header ----
# Programmed by:Kairi Tanaka
# Programmed on: 08/21/2026
# Programmed to: 
# Last modified by: N/A
# Last modified on: N/A
# Last modified to: N/A

# Set working directory ----
setwd("~/Documents/LyuLab/bovine_mags/")
getwd()

# Load packages ----
packages <- c("tidyverse", "xlsx", "ggpubr", "ggh4x", "ggtext", "ggsankey", "ggtree", "ggdendro", "ggtreeExtra")
lapply(packages, library, character.only = TRUE)

# KBase outputs ----
kbase_export_list <- list.files(path = "./intermediate_data/mags/kbase_exports", full.names = TRUE)
kbase_export_list

# Barrnap output ----
barrnap <- read.table(file = "./intermediate_data/mags/barrnap_outputs/mags_with_16s.txt", col.names = "mag_gff")
arc_barrnap <- read.table(file = "./intermediate_data/mags/arc_mags_with_16s.txt", col.names = "mag_gff")
barrnap <- rbind(barrnap, arc_barrnap)

# Checkm output ----
ck <- read.delim(file = "./intermediate_data/mags/checkm_out/summary.tsv")

# Create an empty list
kbase_genomeset_list <- list()

# Load in loop
for(i in 1:length(kbase_export_list)) {
  kbase_genomeset_list[[i]] <- 
    read.csv(file = paste0(kbase_export_list[i],"/genomeset_cvs_file.csv")) |> 
    mutate(
      dir = kbase_export_list[i]
    )
}

# Combine loaded data
kbase_genomeset <- do.call(rbind, kbase_genomeset_list)
# view(kbase_genomeset)

# Add sample metadata
kb_genomes <- kbase_genomeset |> 
  mutate(
    source = case_when(
      str_detect(Name, "ds") ~ "Dairy",
      str_detect(Name, "er|ef") ~ "Elsie",
      str_detect(Name, "gr|gf") ~ "Goober",
      str_detect(Name, "pr|pf") ~ "Party",
      str_detect(Name, "vr|vf") ~ "Violet"
    ),
    type = case_when(
      str_detect(Name, "ds") ~ "Sewage",
      str_detect(Name, "er|gr|pr|vr") ~ "Rumen",
      str_detect(Name, "ef|gf|pf|vf") ~ "Feces"
    ),
    assembler = case_when(
      str_detect(Name, "_ms_") ~ "MetaSPAdes",
      str_detect(Name, "_mh_") ~ "MEGAHIT",
      str_detect(Name, "_uc_") ~ "Unicycler",
    ),
    bin_num = str_extract(Name, "(B|b)in.\\d+") |> tolower(),
    fna_file = paste0("G",str_replace_all(Assembly.Object.ID,"\\/","\\_"),".fna")
  ) |> 
  select(-Domain)
# view(kb_genomes)

## KBase mag list ----
mag_list_bac <- read.xlsx(file = "./processed_data/tables/mag_list.xlsx", sheetIndex = 1)
mag_list_arc <- read.xlsx(file = "./processed_data/tables/mag_list.xlsx", sheetIndex = 2)
# view(mag_list_bac)
# view(mag_list_arc)

# Set taxonomic levels
gtdb_tax_levels <- c("Domain", "Phylum", "Class", "Order", "Family", "Genus", "Species")

### Bacteria data ----
bac_mags_clean <- 
  mag_list_bac |> 
  separate(col = Classification, sep = ";", into = gtdb_tax_levels) |> 
  mutate(
    FastANI.ANI = str_replace(FastANI.ANI, "-", "") |> as.numeric(),
    FastANI.Alignment.Fraction = str_replace(FastANI.Alignment.Fraction, "-", "") |> as.numeric(),
    Closest.Placement.ANI = str_replace(Closest.Placement.ANI, "-", "") |> as.numeric(),
    Closest.Placement.Alignment.Fraction = str_replace(Closest.Placement.Alignment.Fraction, "-", "") |> as.numeric(),
    RED.Value = str_replace(RED.Value, "-", "") |> as.numeric(),
    MSA.AA.Percent = str_replace(MSA.AA.Percent, "-", "") |> as.numeric(),
    New = if_else(Closest.Placement.ANI <= 95 | is.na(Closest.Placement.ANI), TRUE, FALSE),
    New.hq = if_else(Completeness >= 90 & Contamination <= 5 & New == TRUE, TRUE, FALSE),
    Renameable = if_else(Completeness >= 90 & Contamination <= 5 & str_detect(Species, "sp\\d+"), TRUE, FALSE),
    bin_num = if_else(
      Bin.number < 10,
      paste0("bin.00",Bin.number),
      paste0("bin.0",Bin.number)
    )
  ) |> 
  rename(
    source = "Sample.source",
    type = "Sample.type",
    assembler = "Assembler"
  ) |> 
  select(-contains("NA."))
# view(bac_mags_clean)

### Archaea data ----
arc_mags_clean <- 
  mag_list_arc |> 
  separate(col = Classification, sep = ";", into = gtdb_tax_levels) |> 
  mutate(
    FastANI.ANI = str_replace(FastANI.ANI, "-", "") |> as.numeric(),
    FastANI.Alignment.Fraction = str_replace(FastANI.Alignment.Fraction, "-", "") |> as.numeric(),
    Closest.Placement.ANI = str_replace(Closest.Placement.ANI, "-", "") |> as.numeric(),
    Closest.Placement.Alignment.Fraction = str_replace(Closest.Placement.Alignment.Fraction, "-", "") |> as.numeric(),
    RED.Value = str_replace(RED.Value, "-", "") |> as.numeric(),
    MSA.AA.Percent = str_replace(MSA.AA.Percent, "-", "") |> as.numeric(),
    New = if_else(Closest.Placement.ANI <= 95 | is.na(Closest.Placement.ANI), TRUE, FALSE),
    New.hq = if_else(Completeness >= 90 & Contamination <= 5 & New == TRUE, TRUE, FALSE),
    Renameable = if_else(Completeness >= 90 & Contamination <= 5 & str_detect(Species, "sp\\d+"), TRUE, FALSE),
    bin_num = if_else(
      Bin.number < 10,
      paste0("bin.00",Bin.number),
      paste0("bin.0",Bin.number)
    )
  ) |> 
  rename(
    source = "Sample.source",
    type = "Sample.type",
    assembler = "Assembler"
  )
# view(arc_mags_clean)

## Combine dataset ----
mag_dataset <- rbind(
  merge(
    kb_genomes,
    bac_mags_clean,
    by = c("source", "type", "assembler", "bin_num")
  ),
  merge(
    kb_genomes,
    arc_mags_clean,
    by = c("source", "type", "assembler", "bin_num")
  )
)
nrow(kb_genomes)
nrow(arc_mags_clean)
nrow(bac_mags_clean)
nrow(mag_dataset)
# view(mag_dataset)

## Load dereplicated list ----
kbase_cidder_list <- list.files(path = "./intermediate_data/mags/kbase_cidder_out4/Dereplicated_Representative_Genomes")
kbase_cidder_list
kbase_cidder_mags <- mag_dataset |> filter(fna_file %in% kbase_cidder_list)
kbase_cidder_check <- kbase_cidder_mags |> 
  separate(Closest.Placement.Taxonomy, sep = ";", into = paste0("Closest_",gtdb_tax_levels)) |> 
  rename(
    Closest_ANI = "Closest.Placement.ANI",
    Closest_AF = "Closest.Placement.Alignment.Fraction"
  ) |> 
  select(
    source, type, assembler, bin_num, fna_file, Domain:Species, Completeness, Contamination, Closest_Species, Closest_ANI, Closest_AF, New, New.hq, Renameable
  )
# view(kbase_cidder_check)
# Sanity check
nrow(kbase_cidder_check)
distinct(kbase_cidder_check) |> nrow()
kbase_cidder_check2 <- kbase_cidder_check |> select(source, type, Domain:Species, Closest_Species)
cidder_duplicates <- kbase_cidder_check2[duplicated(kbase_cidder_check2),]
final_dedup_mags <- 
  kbase_cidder_check |> 
  anti_join(cidder_duplicates) |> 
  rbind(
    kbase_cidder_check |> 
    inner_join(cidder_duplicates) |> 
    _[c(30,20,7,14,13,10,9,28,15,27,24,5,8,12),]
  ) |> 
  mutate(
    Quality = case_when(
      Completeness >= 50 & Completeness < 90 & Contamination <= 10 ~ "Medium",
      Completeness >= 90 & Contamination <= 10 & Contamination > 5~ "Medium",
      Completeness >= 90 & Contamination <= 5 ~ "High"
    )
  ) |> 
  mutate_at(gtdb_tax_levels, ~str_remove(., "^\\w__")) |> 
  mutate(
    Status = case_when(
      Quality=="High"&Genus==""&Species=="" ~ "New gen./sp.",
      Quality=="High"&Genus!=""&Species=="" ~ "New sp.",
      Quality=="High"&str_detect(Species,"sp\\d+") ~ "Redesignated sp.",
      Quality=="High"&str_detect(Species,"sp\\d+")==FALSE ~ "New MAG",
      TRUE ~ "Medium quality"
    )
  )
# view(final_dedup_mags)
# file.copy(from = paste0("./intermediate_data/mags/kbase_cidder_out4/Dereplicated_Representative_Genomes/",final_dedup_mags$fna_file), to = "./intermediate_data/mags/final_derep_mags")

final_dedup_mags2 <- 
  final_dedup_mags |> 
  mutate(
  `16S` = if_else(
    fna_file %in% str_replace(barrnap$mag_gff, "gff3", "fna"), 
    "yes", "no"
  )) |> 
  merge(ck |> mutate(fna_file = paste0(`Bin.Id`,".fna")) |> rename_at(c("Completeness", "Contamination"), ~paste0("CheckM_",.)), by = )
  # select(
  #   source, type, assembler, fna_file, CheckM_Completeness:X..predicted.genes
  # )

# final_dedup_mags2 |> write.xlsx(file = "processed_data/tables/mag_qual_supl2.xlsx")

num_bac_mags <- nrow(final_dedup_mags |> filter(Domain=="Bacteria"))
num_arc_mags <- nrow(final_dedup_mags |> filter(Domain=="Archaea"))
num_mq_mags <- nrow(final_dedup_mags |> filter(Status=="Medium quality"))
num_renam_mags <- nrow(final_dedup_mags |> filter(Status=="Redesignated sp."))
num_newgen_mags <- nrow(final_dedup_mags |> filter(Status=="New gen./sp."))
num_newsp_mags <- nrow(final_dedup_mags |> filter(Status=="New sp."))
num_new_mags <- nrow(final_dedup_mags |> filter(Status=="New MAG"))

## Output table ----
# write.xlsx(final_dedup_mags, file = "processed_data/tables/derep_mags.xlsx")

# final_dedup_mags |> view()

num_bac_mags <- final_dedup_mags |> filter(Domain == "Bacteria") |> nrow()
num_arc_mags <- final_dedup_mags |> filter(Domain == "Archaea") |> nrow()

# Plot Sankey ----
df <- final_dedup_mags |> 
  make_long(Domain, Class, Status)

arch_class <- final_dedup_mags |> filter(Domain == "Archaea") |> _$Class |> unique() |> sort()
bac_class <- final_dedup_mags |> filter(Domain == "Bacteria") |> _$Class |> unique() |> sort()
df_vis <- df |> 
  mutate(
    node = factor(node, levels = c("Bacteria", "Archaea", bac_class, arch_class, "Medium quality", "New MAG", "New gen./sp.", "New sp.", "Redesignated sp."))
  )
# mutate_at(
#   c("x", "next_x"),
#   ~case_when(
#     .=="Domain" ~ "2 Domains",
#     .=="Class" ~ paste0(length(bac_class)+length(arch_class)," Classes"),
#     .=="Quality" ~ "MAG Quality",
#     .=="Status" ~ "MAG Status",
#     TRUE ~ .
#   )
# )
text_size <- 2.5
mag_summ_gg <- 
  df_vis |> 
  # view()
  ggplot(mapping = aes(x = x, next_x = next_x, node = node, next_node = next_node, fill = factor(node))) +
  geom_alluvial(flow.alpha= 0.5, width = 0.5) +
  # geom_alluvial_text(mapping = aes(label = stage(node, after_stat = paste0(node, "\n(n = ", count, ")")))) +
  geom_alluvial_text(df_vis |> filter(x=="Domain"), mapping = aes(label = factor(node)), hjust = 0.5, size= text_size, fontface="italic") +
  geom_alluvial_text(df_vis |> filter(x=="Class"), mapping = aes(label = factor(node)), hjust = 0.5, size = text_size, fontface="italic") +
  geom_alluvial_text(df_vis |> filter(x=="Status"), mapping = aes(label = factor(node)), hjust = 0.5, size = text_size) +
  scale_fill_manual(values = c(viridis::rocket(n=2,begin=0.4,end=0.8), viridis::turbo(n=length(bac_class)+length(arch_class),begin=0.2,end=0.8), "skyblue", viridis::inferno(n=4,begin=0.5,end=0.9))) +
  # scale_y_continuous(expand = expansion(mult=c(0,0)), breaks = c(0, num_bac_mags, num_bac_mags+num_arc_mags), sec.axis = dup_axis(breaks = c(num_mq_mags, num_mq_mags+num_new_mags, num_mq_mags+num_new_mags+num_newgen_mags, num_mq_mags+num_new_mags+num_newgen_mags+num_newsp_mags, num_mq_mags+num_new_mags+num_newgen_mags+num_newsp_mags+num_renam_mags))) +
  scale_y_continuous(expand = expansion(mult=c(0,0)), breaks = c(0, num_bac_mags, num_bac_mags+num_arc_mags)) +
  scale_x_discrete(expand = expansion(mult=c(0,0)), labels = c("2 Domains", "28 Classes", "MAG Status")) +
  coord_cartesian(clip = "off") +
  theme_alluvial(base_size = 12) +
  theme(
    legend.position = "none",
    axis.text.x = element_markdown(color = "black", size = 12),
    axis.text.y = element_markdown(color = "black", size = 12),
    plot.margin = unit(c(rep(20, 4)), "pt"),
    axis.title.x = element_blank()
  )
mag_summ_gg
# ggsave(
#   filename = "processed_data/figures/mag_summary.png",
#   units = "in", width = 6, height = 8, dpi = 320
# )


# Phylogenetic tree ----
# final_dedup_mags |> view()
bac_tree <- ggtree::read.tree(file="./intermediate_data/mags/gtdbtk_align_out/align/bovine_bacmag_user_fasttree.nwk")
new_name <- read.xlsx(file="./processed_data/tables/derep_mags_08302026.xlsx", sheetIndex = 2)
str(new_name)
# view(new_name)

bac_tree2 <- 
  ggtree(bac_tree)$data |> 
  left_join(
    final_dedup_mags2 |> 
      mutate(label=str_remove(fna_file, ".fna")),
    by="label"
  ) |> 
  # view()
  left_join(
  # merge(
    new_name |> select(fna_file, contains("nov.")), 
    by=c("fna_file")
  ) |> 
  # view()
  mutate(
    New_nom = case_when(
      is.na(Sp..nov.)&Status=="New MAG" ~ Species,
      is.na(Sp..nov.)&Status=="Medium quality"&Species!="" ~ Species,
      is.na(Sp..nov.)&Status=="Medium quality"&Species==""&Genus=="" ~ paste0(Family," sp."),
      is.na(Sp..nov.)&Status=="Medium quality"&Species=="" ~ paste0(Genus," sp."),
      TRUE ~ Sp..nov.
    ),
    Novelty = case_when(
      Quality=="High"&is.na(Ord..nov.)==FALSE ~ "New order",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)==FALSE ~ "New family",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)&is.na(Gen..nov.)==FALSE ~ "New genus & species",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)&is.na(Gen..nov.)&is.na(Sp..nov.)==FALSE ~ "New species",
      TRUE ~ NA
    ),
    Novelty = factor(Novelty, levels=c("New order", "New family", "New genus & species", "New species")),
    type = factor(type, levels = c("Rumen", "Feces", "Sewage")),
    Status = factor(Status, levels = c("Medium quality", "New MAG", "Redesignated sp.", "New sp.", "New gen./sp.")),
    Phylum = paste0("<i>",Phylum,"</i>")
  )
# bac_tree2 |> view()

bac_tree_gg <- 
  bac_tree2 |>
  # view()
  ggtree(layout = "circular") +
  # ggtree::geom_tree2(layout="circular", mapping=aes(color=Phylum)) +
  ggtree::geom_segment2(mapping=aes(subset=isTip==TRUE, yend=y, color=Phylum), xend=1.1, linetype = "dotted", linewidth=0.5, show.legend=FALSE) +
  # ggtree::geom_tiplab2(mapping=aes(subset=is.na(Novelty), x=1.22, label=New_nom, color=Phylum), show.legend=FALSE) +
  # ggtree::geom_tiplab2(mapping=aes(subset=is.na(Novelty)==F, x=1.22, label=New_nom, color=Phylum), show.legend=FALSE, fontface="bold.italic") +
  ggtree::geom_tiplab2(mapping=aes(subset=Status=="Medium quality", x=1.22, label=New_nom, color=Phylum), show.legend=FALSE, alpha=0.4) +
  ggtree::geom_tiplab2(mapping=aes(subset=Status!="Medium quality", x=1.22, label=New_nom, color=Phylum), show.legend=FALSE, fontface="bold.italic") +
  # ggtree::geom_point2(mapping=aes(subset=(isTip==TRUE&is.na(Novelty)==F), fill=Novelty, shape=Novelty), size = 2) +
  ggtree::geom_tippoint(mapping=aes(subset=(isTip==TRUE&is.na(Novelty)==F), fill=Novelty, shape=Novelty), size = 2) +
  # ggtree::geom_treescale(x=0.3) +
  scale_shape_manual(values=c(21,24,23,25)) +
  scale_fill_manual(values=c(RColorBrewer::brewer.pal(4,"Dark2"))) +
  guides(fill = guide_legend(order = 1), shape = guide_legend(order = 1)) +
  theme(
    plot.margin = margin(t=60,l=40,b=60,r=40,"pt")
  )
bac_tree_gg
# ggsave(
#   file="./processed_data/figures/bactree_gg.png",
#   units="in", dpi=320, width=16, height=12
# )

# ggarrange(
#   ggarrange(ggplot()+geom_blank()+theme(panel.background=element_rect(fill="white")), mag_summ_gg, ggplot()+geom_blank()+theme(panel.background=element_rect(fill="white")), ncol=1, heights=c(0.3, 0.6, 0.3), labels=c("","A","")),
#   bac_tree_gg + theme(legend.position="none"),
#   ggpubr::get_legend(bac_tree_gg),
#   nrow=1, widths=c(0.5, 0.8, 0.1),
#   labels=c("","B","")
# )

# ggsave(
#   file="./processed_data/figures/mag_gg_v2.png",
#   units="in", dpi=320, width=24, height=16
# )

bac_tree_gg2 <- bac_tree_gg +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_tile, mapping=aes(fill=type),
    pwidth=0.1, width=0.05, offset=0.05, color="white"
  ) +
  scale_fill_manual(values=c("#47D45A", "#945200", "#156082"), name="Source") +
  guides(fill = guide_legend(order = 2)) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_tile, mapping=aes(fill=Status),
    pwidth=0.1, width=0.05, offset=0.05, color="white"
  ) +
  scale_fill_manual(values=c("grey88",viridis::magma(n=4,begin=0.2,end=0.8,direction=1))) +
  guides(fill = guide_legend(order = 3)) +
  ggnewscale::new_scale_fill() +
  geom_fruit(
    geom=geom_tile, mapping=aes(fill=Phylum),
    pwidth=0.1, width=0.05, offset=0.05, color="white"
  ) +
  guides(fill = guide_legend(order = 4)) +
  theme(legend.text=element_markdown())
bac_tree_gg2

ggarrange(
  bac_tree_gg2 + theme(legend.position="none", plot.margin = margin(t=100,r=0,b=100,l=20,"pt")),
  get_legend(bac_tree_gg2) |> as_ggplot() + theme(plot.margin = margin(t=0,r=30,b=0,l=0,"pt"), plot.background=element_rect(color="white", fill="white")),
  widths=c(0.9,0.1), nrow=1
) + bgcolor("white")

# ggsave(
#   file="./processed_data/figures/mag_gg_v3.png",
#   units="in", dpi=320, width=11.5, height=10
# )
# ggsave(
#   file="./processed_data/figures/mag_gg_v4.png",
#   units="in", dpi=600, width=11.5, height=10
# )
# 
# ggsave(
#   file="./processed_data/figures/mag_gg_v5.png",
#   units="in", dpi=600, width=11.5, height=10
# )

bac_tree_gg2$data |> filter(isTip==TRUE) |> nrow()
bac_tree_gg2$data |> filter(isTip==TRUE & Completeness>90 & Contamination<5) |> nrow()
# bac_tree_gg2$data |> filter(isTip==TRUE & Completeness>90 & Contamination<5) |> view()
# bac_tree_gg2$data |> filter(isTip==TRUE & Completeness>50) |> view()
# bac_tree_gg2$data |> filter(isTip==TRUE & Completeness>90 & Contamination<5 & Status!="New MAG") |> view()
# bac_tree_gg2$data |> filter(isTip==TRUE) |> view()
bac_tree_gg2$data |> filter(type=="Rumen") |> nrow()
bac_tree_gg2$data |> filter(type=="Rumen" & Status!="Medium quality") |> nrow()
bac_tree_gg2$data |> filter(type=="Feces") |> nrow()
bac_tree_gg2$data |> filter(type=="Feces" & Status!="Medium quality") |> nrow()
bac_tree_gg2$data |> filter(type=="Sewage") |> nrow()
bac_tree_gg2$data |> filter(type=="Sewage" & Status!="Medium quality") |> nrow()


# Load annotation data ----
dram_prod <- read_delim(file="./intermediate_data/mags/kbase_annotation/dram_product_10122026.txt")

# Merge data ----
dram_merged <- dram_prod |> 
  mutate(fna_file=str_remove(genome, "_assembly")) |> 
  left_join(
    final_dedup_mags2 |> 
      mutate(label=str_remove(fna_file, ".fna")),
    by="fna_file"
  ) |> 
  # view()
  left_join(
    # merge(
    new_name |> select(fna_file, contains("nov.")), 
    by=c("fna_file")
  ) |> 
  mutate(
    New_nom = case_when(
      is.na(Sp..nov.)&Status=="New MAG" ~ Species,
      is.na(Sp..nov.)&Status=="Medium quality"&Species!="" ~ Species,
      is.na(Sp..nov.)&Status=="Medium quality"&Species==""&Genus=="" ~ paste0(Family," sp."),
      is.na(Sp..nov.)&Status=="Medium quality"&Species=="" ~ paste0(Genus," sp."),
      TRUE ~ Sp..nov.
    ),
    Novelty = case_when(
      Quality=="High"&is.na(Ord..nov.)==FALSE ~ "New order",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)==FALSE ~ "New family",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)&is.na(Gen..nov.)==FALSE ~ "New genus & species",
      Quality=="High"&is.na(Ord..nov.)&is.na(Fam..nov.)&is.na(Gen..nov.)&is.na(Sp..nov.)==FALSE ~ "New species",
      TRUE ~ NA
    ),
    Novelty = factor(Novelty, levels=c("New order", "New family", "New genus & species", "New species")),
    type = factor(type, levels = c("Rumen", "Feces", "Sewage")),
    Status = factor(Status, levels = c("Medium quality", "New MAG", "Redesignated sp.", "New sp.", "New gen./sp.")),
    Phylum = paste0("<i>",Phylum,"</i>")
  )
# dram_merged |> view()

c_dram <- dram_merged |> 
  pivot_longer(
    cols = c("3-Hydroxypropionate bi-cycle":"Reductive pentose phosphate cycle (Calvin cycle)"),
    names_to = "nam",
    values_to = "val"
  ) 

etc_dram <- dram_merged |> 
  pivot_longer(
    cols = c(contains("Complex I"), contains("Complex V")),
    names_to = "nam",
    values_to = "val"
  )

cazy_dram <- dram_merged |> 
  pivot_longer(
    cols = c(contains("CAZy")),
    names_to = "nam",
    values_to = "val"
  ) |> 
  mutate(nam=str_remove(nam,"CAZy: ") |> str_to_sentence())

n_dram <- dram_merged |> 
  pivot_longer(
    cols = c(contains("Nitrogen metabolism")),
    names_to = "nam",
    values_to = "val"
  ) |> 
  mutate(
    nam=str_remove(nam,"Nitrogen metabolism: "),
    # nam=if_else(str_detect(nam, "dnra"), str_replace(nam, "dnra", "DNRA"), nam)
    nam=str_remove(nam, "\\(dnra\\)")
  )

s_dram <- dram_merged |> 
  pivot_longer(
    cols = c(contains("Sulfur metabolism")),
    names_to = "nam",
    values_to = "val"
  ) |> 
  mutate(nam=str_remove(nam,"Sulfur metabolism: "))

scfa_dram <- dram_merged |> 
  pivot_longer(
    cols = c(contains("SCFA and alcohol conversions")),
    names_to = "nam",
    values_to = "val"
  ) |> 
  mutate(nam=str_remove(nam,"SCFA and alcohol conversions: "))
# scfa_dram |> view()

true_false_col <- c("Present"="dodgerblue", "Absent"="grey33")


plot_dram_gg <- function(dram_df){
  if(class(dram_df$val)=="numeric"){
  dram_gg <- dram_df |> 
    filter(Status!="Medium quality") |> 
    select(nam, New_nom, val) |> 
    mutate(total=sum(val), .by="nam") |>
    filter(total!=0) |>
    ggplot(mapping=aes(y=nam, x=New_nom, fill = val)) +
    geom_tile(color="white") +
    labs(fill="Completion") +
    # scale_fill_manual(values=true_false_col) +
    scale_fill_viridis_c() +
    scale_y_discrete(expand=expansion(mult=0)) +
    scale_x_discrete(expand=expansion(mult=0)) +
    theme(
      axis.text.x = element_markdown(size=10, angle=30, hjust=1, color="black", face ="italic"),
      axis.text.y = element_markdown(size=12, hjust=1, color="black"),
      axis.title = element_blank(),
      axis.ticks = element_line(color = "black"),
      plot.title = element_text(hjust=0.5, size=12)
    )
  } else {
  dram_gg <- dram_df |> 
    filter(Status!="Medium quality") |> 
    select(nam, New_nom, val) |> 
    mutate(total=sum(val), .by="nam") |>
    mutate(val=if_else(val==TRUE,"Present","Absent")) |> 
    filter(total!=0) |>
    ggplot(mapping=aes(y=nam, x=New_nom, fill = val)) +
    geom_tile(color="white") +
    labs(fill="Presence") +
    scale_fill_manual(values=true_false_col) +
    scale_y_discrete(expand=expansion(mult=0)) +
    scale_x_discrete(expand=expansion(mult=0)) +
    theme(
      axis.text.x = element_markdown(size=10, angle=30, hjust=1, color="black", face ="italic"),
      axis.text.y = element_markdown(size=12, hjust=1, color="black"),
      axis.title = element_blank(),
      axis.ticks = element_line(color = "black"),
      plot.title = element_text(hjust=0.5, size=12)
    )
  }
  return(dram_gg)
}


(scfa_dram_gg <- scfa_dram |> plot_dram_gg())
(s_dram_gg <- s_dram |> plot_dram_gg())
(n_dram_gg <- n_dram |> plot_dram_gg())
(cazy_dram_gg <- cazy_dram |> plot_dram_gg())
(etc_dram_gg <- etc_dram |> plot_dram_gg())
(c_dram_gg <- c_dram |> plot_dram_gg())

ggarrange(
     c_dram_gg + labs(title="Carbon metabolism")+ theme(axis.text.x=element_blank()),
     n_dram_gg + labs(title="Nitrogen metabolism")+ theme(legend.position="none", axis.text.x=element_blank()),
     s_dram_gg + labs(title="Sulfur metabolism")+ theme(axis.text.x=element_blank()),
  scfa_dram_gg + labs(title="SCFA and alcohol metabolism")+ theme(legend.position="none", axis.text.x=element_blank()),
  cazy_dram_gg + labs(title="CAZymes")+ theme(legend.position="none"),
  ncol=1, align = "v", heights=c(0.3,0.18,0.12,0.25,0.22)
)

# ggsave(
#   filename="./processed_data/figures/dram_gg_all.png",
#   # units="in", width=16, height=13, dpi=320
#   units="in", width=16, height=10, dpi=320
# )

# Analyze archaeal MAGs ----
arch_tree_meta <- read.xlsx(file="./raw_data/metadata/methanogen_genomes.xlsx", sheetIndex=1)
arch_tree <- read.tree(file="./intermediate_data/mags/arch_gtdbtk/arch_tree.nwka")

# Clean metadata ----
arch_tree_meta_clean <-
  arch_tree_meta |>
  mutate(
    num = if_else(
      str_detect(refseq, "GCF|A_"),
      str_split_i(refseq, "_", 2),
      refseq
    )
  ) |>
  select(num, Strain)

ori_tree_geno <- arch_tree |>
  ggtree() +
  geom_text(aes(label = node)) +
  geom_tiplab(align = F)
ori_tree_geno

## Clean data for visualization ----
ori_tree_geno_df <-
  ori_tree_geno$data |>
  mutate(
    label = str_remove(label, pattern = "_genomic.fna") |>
      str_remove("_assembly.fna") |>
      str_remove("_assembly") |>
      str_remove("_genomic") |>
      str_remove("_unicycler.contigs") |>
      str_replace("Methanobacterium_formicicum_mag_mugr0001", "Methanobacterium_formicicum_mag_mugr0001.fa") |>
      str_replace("bin.001.fasta_ds2_mh_das", "DSbin.001") |>
      str_remove("_IMG-taxon_\\w+_annotated_assembly") |>
      str_remove("_\\w+$") |>
      # str_remove("_ASM\\w+v\\w") |>
      str_remove(".fna$") |>
      str_replace("mcupa", "GCA_045689355.1") |>
      str_remove_all("'"),
    label = if_else(
      str_detect(label, "GCF|A_"),
      str_split_i(label, "_", 2),
      label
    )
  ) |>
  # view()
  left_join(
    arch_tree_meta_clean |>
      dplyr::rename(label = "num"),
    by = "label"
  ) |>
  # view()
  mutate(
    Species = case_when(
      isTip == TRUE & str_detect(Strain, "Candidatus") == TRUE ~ paste0(str_split_i(Strain, " ", 1), " ", str_split_i(Strain, " ", 2), " ", str_split_i(Strain, " ", 3)),
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE ~ paste0(str_split_i(Strain, " ", 1), " ", str_split_i(Strain, " ", 2)),
      TRUE ~ NA
    ),
    Strain = case_when(
      isTip == TRUE & str_detect(Strain, "Candidatus") == TRUE ~ str_remove(Strain, "Candidatus Methano\\w+\\ \\w+\\ "),
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE & str_detect(Strain, "ferryi|balchii|lacunicola") == TRUE ~ "",
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE & str_detect(Strain, "Mether") ~ str_remove(Strain, "Mether\\w+\\ \\w+\\ "),
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE & str_detect(Strain, "Nano") ~ str_remove(Strain, "Nano\\w+\\ \\w+\\ "),
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE & str_detect(Strain, "Methano") ~ str_remove(Strain, "Methano\\w+\\ \\w+\\ "),
      TRUE ~ NA
    ),
    type_strain = case_when(
      isTip == TRUE & str_detect(Strain, "Candidatus") == FALSE & str_detect(Species, "ferryi|balchii|lacunicola") ~ Species,
      isTip == TRUE & str_detect(Species, "Candidatus") == FALSE & str_detect(Species, "ferryi|balchii|lacunicola") == FALSE ~ paste0("<i>", Species, "</i> ", Strain),
      isTip == TRUE & str_detect(Species, "Candidatus") == TRUE ~ paste0("<i>Ca.</i> ", str_split_i(Species, " ", 2), " ", str_split_i(Species, " ", 3), " ", Strain),
      TRUE ~ NA
    ),
    type_strain = if_else(
      str_detect(type_strain, "ferryi|balchii|lacunicola"),
      paste0("<p style='color:red'><i>", type_strain, "</i></p>"),
      type_strain
    ),
    type_strain = if_else(
      str_detect(type_strain, "ferryi|balchii|lacunicola"),
      type_strain,
      paste0(type_strain, "<sup>T</sup>"),
    )
  )
# view(ori_tree_geno_df)

## Visualize ----
ori_tree_geno_tree <-
  ori_tree_geno_df |>
  ggtree() +
  # geom_tiplab(mapping = aes(label = type_strain), align = T) +
  # geom_tiplab(mapping = aes(label = type_strain), as_ylab = TRUE) +
  geom_tiplab(mapping = aes(label = type_strain), as_ylab = TRUE) +
  # geom_text2(
  #     aes(
  #         label = as.numeric(label) * 100,
  #         subset = isTip == FALSE,
  #     ),
  #     size = 3,
  #     vjust = -0.80,
  #     hjust = 1.1
  # ) +
  geom_nodepoint(
    mapping = aes(
      fill = as.numeric(label),
      subset = as.numeric(label) >= 0
    ),
    shape = 21,
    size = 2
  ) +
  # geom_richtext(
  #     aes(y = y, x = x, label = type_strain),
  #     label.color = NA, size = 3.5,
  #     color = "black", show.legend = FALSE,
  #     hjust = 0
  # ) +
  geom_segment(
    ori_tree_geno_df |>
      filter(isTip == TRUE),
    mapping = aes(x = x, xend = 1.1, y = y, yend = y),
    lty = "dotted",
    inherit.aes = FALSE
  ) +
  geom_richtext(
    aes(y = y, label = type_strain),
    x = 1.25,
    label.padding = unit(c(0, 0, 0, 0), "lines"),
    fill = "white",
    label.color = "white",
    size = 4.2,
    text.color = "black",
    show.legend = FALSE,
    hjust = 1
  ) +
  # geom_text(aes(label = node)) +
  geom_treescale(x = 0.1, y = 15, fontsize = 5) +
  # coord_cartesian(clip = "off", xlim = c(0, 0.9)) +
  coord_cartesian(clip = "off", xlim = c(0, 1.2)) +
  # coord_cartesian(clip = "off") +
  scale_fill_viridis_c(option = "viridis") +
  # scale_fill_manual(
  #     values = viridis::cividis(200)
  # ) +
  labs(fill = "SH-like support") +
  # coord_cartesian(clip = "off") +
  # scale_y_continuous(expand = expansion(mult = c(0, 0))) +
  theme(
    panel.background = element_rect(color = NA, fill = "white"),
    plot.background = element_rect(color = NA, fill = "white"),
    # axis.text.y.right = element_markdown(color = "black", size = 12),
    # axis.text.y.right = element_markdown(color = "black", size = 12, hjust = 1),
    axis.text.y.right = element_blank(),
    legend.position = c(0.15, 0.4),
    legend.text = element_text(size = 12),
    legend.title = element_text(size = 12),
    legend.title.position = "top",
    legend.direction = "horizontal"
  )
ori_tree_geno_tree
# 
# ggsave(
#     filename = "./processed_data/figures/methanogen_tree.png",
#     units = "in", width = 12, height = 10, dpi = 320
# )
ori_tree_geno_tree_data <- ori_tree_geno_tree$data |> select(-label) |> rename(label = "type_strain")
# ori_tree_geno_tree_data |> view()
ape::write.tree(as.phylo(ori_tree_geno_tree), file="processed_data/figures/methanogen_tree.nwk")
ori_tree_geno_tree |> 
  collapse(93, "mixed",fill="grey",clade_name="Methanomicrobiaceae") |> 
  collapse(86, "mixed",fill="grey",clade_name="Methanospirillaceae") |> 
  collapse(80, "mixed",fill="grey",clade_name="Methanocorpusculaceae") |> 
  collapse(86, "mixed",fill="grey",clade_name="Methanocorpusculaceae") |> 
  collapse(76, "mixed",fill="grey",clade_name="Methanocellales") |> 
  collapse(72, "mixed",fill="grey",clade_name="Methanomassiliicoccales") |> 
  collapse(65, "mixed",fill="grey",clade_name="Methanothermaceae") |> 
  collapse(59, "mixed",fill="grey",clade_name="Methanococcales") +
  geom_tree()
