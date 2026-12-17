# MoRGANA_Manuscript

Analysis code for:

Macias-Velasco JF, Belter EA, Tekkey N, Tomlinson C, Albracht DC, Garza JE, Li D, Stitziel NO, Human Pangenome Reference Consortium, Wang T. *Modeling reference-induced alignment distortion across human populations.* (submitted)

The read transport graphs were built with [MoRGANA](https://github.com/juanfmacias/MoRGANA), and the distortion metrics and transport motifs were computed from them with [GOSSAMER](https://github.com/juanfmacias/GOSSAMER). This repository holds the scripts that go from those outputs to the numbers in the paper. Plotting code is not included.

## Layout

```
scripts/        analysis scripts, one task each
jobs/           the Slurm jobs that ran them
  root/            per-haplotype metrics, annotation tables, gene improvement
  hg002/           HG002 variant calling against the GIAB benchmark
  hg002_bin_sweep/ HG002 at 250 bp intervals and the tolerance sweep
  hprc_r2_lattice/ the 464-haplotype HPRC release 2 cohort
region_reads/   per-read re-simulation of a single locus (SORD)
```

## Requirements

Python 3.8 with polars 1.8.2 and numpy 1.24.4, and MoRGANA and GOSSAMER installed (v0.1.0 of each). The HG002 benchmark comparison uses RTG Tools vcfeval. Versions of every tool and data set are listed in Supplementary Table 5.

The jobs were written for our cluster. Paths to inputs, references and outputs are set at the top of each script and will need to be changed before they run anywhere else.

## From graphs to results

**Per haplotype.** `process_donor.py` runs GOSSAMER on one haplotype's combined graph and writes the metrics and motifs for every donor and reference interval (`jobs/hprc_r2_lattice/run_s1.sbatch`). `features_all_donors.py` and `per_element_all_donors.py` then attach them to genes, cCREs, repeats, CpG islands and the GIAB stratifications (`run_s2.sbatch`). `bin_annotation_table.py` builds the annotation table for the GRCh38 1 kb intervals once, and `make_cpg_island_bed.py` prepares the CpG island track.

**Cohort.** `run_s3.sbatch` combines the motif tables of all haplotypes into per-interval recurrence with `gossamer cohort`, one chromosome at a time.

**HG002 and variant calling** (Figs. 2 to 4). `hg002_variants.py` and `hg002_variant_strata.py` place the GIAB v5.0q truth variants in the distortion metrics. `hg002_vcfeval_bins.py`, `hg002_vcfeval_variants.py` and `hg002_vcfeval_haplotypes.py` join the vcfeval true positives, false positives and false negatives to them, per interval, per variant and per haplotype (`jobs/hg002/`). `attraction_split.py` and `attraction_definitional_join.py` separate attraction from cross-chromosome reads and attraction at intervals with no syntenic source. `bin_sweep_trends.py`, `tol_bins_sweep.py` and `propagate_bins.py` cover the 250 bp intervals and the accepted-destination tolerance.

**Rescue by the donor's own assembly** (Fig. 5). `gene_improvement.py` computes improvement per gene and haplotype, and `gene_improvement_cohort.py` summarizes it across haplotypes.

**Local ancestry and D_ST** (Fig. 6). `pclai_prepare.py` joins each haplotype's reference-interval metrics to its pCLAI local-ancestry cluster. `pclai_dst.py` computes D_ST per interval, and `pclai_dst_null.py` the permutation null. `dst_null_runs.py` and `dst_hits_genes.py` list the significant runs and the genes under them. `fig6_block_permutation.py` runs the block permutation test for feature classes. `pclai_pct_by_cluster.py` gives the fraction of haplotypes distorted in each cluster. The remaining `pclai_*` scripts are checks run before replacing a table.

**Disease loci** (Fig. 7). `clinvar_intersect.py`, `clinvar_landscape.py`, `clinvar_other_class.py`, `clinvar_at_bin.py` and `clinvar_fine_x_dst.py` place ClinVar records against D_ST and recurrence. `omim_intersect.py`, `ccre_gene_omim.py`, `dst_clinvar_network.py`, `dst_clinvar_network_views.py` and `dst_clinvar_omim_cases.py` link intervals to genes, cCREs and OMIM. `gene_clinvar_lookup.py` does the same for a single gene. `dbsnp_intersect.py` gives the dbSNP density.

**SORD** (Fig. 8). The `region_*` scripts follow one locus across all haplotypes: the read transport subgraph (`region_subgraph_*`), what each assembly carries at the locus and its paralogue (`region_paralogy_*`), the paralogous sequence variants (`region_psv_*`), MAPQ by interval, and the same reads against two references. `region_reads/` re-simulates the reads of one locus per haplotype, and `region_reads_score.py` and `region_reads_import_score.py` score them in both directions. `sord_tract_sites.py` and `variant_paralog_windows.py` give the sites shown in Fig. 8.

## Data

The atlas of distortion for all 464 haplotypes, one row per GRCh38 1 kb interval, is Supplementary Data 1. The inputs are public and listed under Data availability in the paper.

## License

MIT
