<h1>Recovery of bovine-associated metagenome-assembled genomes (MAGs)</h1>

The MAGs were recovered using KBase:
- Assembly: metaSPAdes, MEGAHIT, Unicycler
- Binning: MetaBAT2, MaxBin2, and CONCOCT
- Refining: DAS Tool
- QC: CheckM
- Taxonomy: GTDB-Tk
- Annotation: RAST, DRAM

Outside of KBase:
- Dereplication: CiDDER
- Phylogeny: FastTree 2

<h2>Contents</h2>

- scripts
  - analyze_metaphlan.R: R script used to analyze MetaPhlAn results
  - tidy_mag_data.R: R script used to organize and analyze MAGs
  - ll_bb_wf_slurm_cow_decontam.sh: Bash script to run the metagenomic sequencing data on HPC
- intermediate_data/mags
  - barrnap_outputs: lists of MAGs containing 16S rRNA gene
  - kbase_exports: a collection of directories containing medium- and high-quality MAGs
- processed_data/tables
  - derep_mags_08302026.xlsx: MS Excel sheets containing the MAG information and nomenclatural assignments of high-quality MAGs
