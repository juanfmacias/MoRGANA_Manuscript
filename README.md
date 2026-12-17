# MoRGANA_Manuscript

Analysis code for:

Macias-Velasco JF, Belter EA, Tekkey N, Tomlinson C, Albracht DC, Garza JE, Li D, Stitziel NO, Human Pangenome Reference Consortium, Wang T. *Modeling reference-induced alignment distortion across human populations.* (submitted)

The read transport graphs were built with [MoRGANA](https://github.com/juanfmacias/MoRGANA), and the distortion metrics and transport motifs were computed from them with [GOSSAMER](https://github.com/juanfmacias/GOSSAMER). This repository holds the scripts that take those outputs to the results in the paper. Plotting code is not included.

## Layout

```
scripts/        the analysis scripts
jobs/           the Slurm jobs that ran them, with the arguments used
  root/            per-haplotype metrics, annotation tables, gene improvement
  hg002/           HG002 variant calling against the GIAB benchmark
  hg002_bin_sweep/ HG002 at 250 bp intervals and the tolerance sweep
  hprc_r2_lattice/ the 464-haplotype HPRC release 2 cohort
region_reads/   per-read re-simulation of a single locus
```

Each script describes its inputs, outputs and arguments in the comment block at its top. The matching job in `jobs/` shows exactly how it was called for the paper.

## Setup

```
python3.8 -m venv env
source env/bin/activate
pip install "polars==1.8.2" "numpy==1.24.4" pyarrow
pip install ./MoRGANA ./GOSSAMER        # clones of the two repositories above
```

The HG002 comparison also needs RTG Tools (vcfeval) and bcftools. Versions of every tool and data set used are in Supplementary Table 5.

The jobs were written for our cluster. Each one sets its paths in a few variables at the top (`ENV`, the Python environment; `D` or `OUT`, the output directory; and the input files). Change those before running anything.

## Running the analysis

Below, `GRAPHS` is the directory of combined MoRGANA graphs, one per haplotype, and `OUT` is where results go. `ASM` is a haplotype name, such as `HG002_mat`.

**1. Metrics and motifs for each haplotype.** This runs GOSSAMER on one haplotype and writes its metrics and motifs for every donor and reference interval.

```
python scripts/process_donor.py $ASM $GRAPHS 1000 $OUT
```

Run it once per haplotype (`jobs/hprc_r2_lattice/run_s1.sbatch` runs all 464 as an array).

**2. Annotations.** `bin_annotation_table.py` builds, once, the table of GENCODE, cCRE, RepeatMasker, CpG island and GIAB annotations for each GRCh38 1 kb interval (`jobs/root/bin_annotation_table.sbatch`). Then, per haplotype:

```
python scripts/features_all_donors.py $ASM $OUT 1000
python scripts/per_element_all_donors.py $ASM $OUT 1000
```

**3. Recurrence across haplotypes.**

```
gossamer cohort $OUT/*.motifs.parquet -o $OUT/cohort_recurrence.parquet
```

**4. Local ancestry and D_ST.** Join each haplotype's reference intervals to its pCLAI local-ancestry calls, compute D_ST, and run the permutation test:

```
python scripts/pclai_prepare.py $OUT $ASM $ASM.pclai.bed $OUT/pclai      # per haplotype
python scripts/pclai_dst.py $OUT/pclai $OUT/analysis/cohort.dst_is_distorted.parquet --metric is_distorted
python scripts/pclai_dst_null.py $OUT/pclai $OUT/analysis/cohort.dst_is_distorted.parquet \
    $OUT/analysis/null/cohort.dst_null.is_distorted \
    --metric is_distorted --quantity value --reps 100 --seed 12345 --sample-cap 25000
python scripts/dst_null_runs.py $OUT/analysis/null/cohort.dst_null.is_distorted.parquet \
    $OUT/analysis/cohort.dst_is_distorted.parquet $OUT/analysis/null/explore/hits.is_distorted --q 0.05
```

`pclai_pct_by_cluster.py` gives the fraction of haplotypes distorted in each cluster. `fig6_block_permutation.py` runs the block permutation test for feature classes.

**5. Rescue by the donor's own assembly.**

```
python scripts/gene_improvement.py $ASM $GRAPHS $OUT/analysis       # per haplotype
python scripts/gene_improvement_cohort.py $OUT/analysis
```

**6. Disease loci.** With the ClinVar GRCh38 VCF:

```
python scripts/clinvar_intersect.py clinvar.vcf.gz $OUT/analysis $OUT/analysis/clinvar --q 0.05
python scripts/clinvar_landscape.py $OUT
```

`omim_intersect.py`, `ccre_gene_omim.py` and the `dst_clinvar_*` scripts link intervals to genes, cCREs and OMIM. `gene_clinvar_lookup.py <GENE>` reports one gene interval by interval.

**7. HG002 and variant calling.** `hg002_variants.py` and `hg002_variant_strata.py` place the GIAB v5.0q truth variants in the metrics. Run vcfeval on the DeepVariant calls against the benchmark (`jobs/hg002/vcfeval_hiseqx_v5.0q.sbatch`), then join the true positives, false positives and false negatives to the metrics with `hg002_vcfeval_bins.py`, `hg002_vcfeval_variants.py` and `hg002_vcfeval_haplotypes.py`. The 250 bp intervals and the accepted-destination tolerance are in `jobs/hg002_bin_sweep/`.

**8. A single locus (SORD).** The `region_*` scripts follow one locus and its paralogue across every haplotype: the read transport subgraph, what each assembly carries there, the paralogous sequence variants and MAPQ by interval. Each has a job in `jobs/hprc_r2_lattice/` with the region used. `region_reads/` re-simulates the reads of the locus, and `region_reads_score.py` and `region_reads_import_score.py` score them.

## Checks

Scripts named `*_verify.py`, `*_compare*.py`, `*_check*.py` and `pclai_key_consistency.py` are checks run before a result table was replaced. They are not needed to reproduce the results.

## Data

The atlas of distortion for all 464 haplotypes, one row per GRCh38 1 kb interval, is Supplementary Data 1. The inputs are public and listed under Data availability in the paper.

## License

MIT
