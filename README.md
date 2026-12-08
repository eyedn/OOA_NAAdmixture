# OOA_NAAdmixture

## 1. Summary of work

Code supporting *A generation-resolved model of four centuries of African
American population history*.

The model adds 15 generations of admixed population history (1625–2000) to an
African–European demographic model. Historical records, census information,
and genealogical estimates inform population sizes and contributions from
African, European, and previously admixed individuals. Two growth trajectories
are compared: Tennessen-consistent (T.C.) and large-growth (L.G.).

The workflow simulates the 22 autosomes and compares ancestry, genetic
diversity, site-frequency spectra, linkage disequilibrium, and kinship with
1000 Genomes YRI, ASW, and CEU comparison cohorts. SNP-density-matched versions
of the simulations are labeled T.C.D. and L.G.D. ASW is an empirical comparison
cohort, not a representation of all African American populations.

## 2. Environments + modules used

Create the Python environments from the repository root:

```bash
conda env create -f environment_OOA_NAAdmixture.yml
conda env create -f environment_fastStructure.yml
```

The main environment includes Python >=3.11, stdpopsim, msprime, tskit, tszip,
numpy, pandas, pyarrow, scikit-allel, and tspop. The separate fastStructure
environment uses Python 2.7, numpy, scipy, Cython 0.24, and GSL. These YAML files
are dependency specifications rather than fully pinned environment snapshots.

The Slurm workers load USC cluster modules with `ml`, after `module purge`:

- `gcc/13.3.0`
- `htslib/1.19.1`
- `bcftools/1.19` for VCF preparation and simulation output processing
- `vcftools/0.1.16` for SNP-density matching
- `plink2/2.00a4.3`
- `conda`

Each worker loads the subset it needs. Workers source
`/apps/conda/miniforge3/25.3.0/etc/profile.d/conda.sh`. ADMIXTURE and
fastStructure executable paths are configured in `other_scripts/const.sh`;
these programs must also be installed separately.

R analysis requires tidyverse, nanoparquet, ggh4x, patchwork, glue, scales,
future, furrr, and parallelly. The repository does not specify an R version or
provide an R package lockfile.

## 3. Slurm scripts usage

Run the numbered submission scripts with Bash from the repository root.
They submit their own Slurm jobs; do not submit the wrappers with `sbatch`.

First edit `other_scripts/const.sh` for your installation: repository and
software paths, input references, empirical data, output locations, account,
partition, email, and resource settings. Current defaults use 50 replicates,
500 sampled individuals per simulated population, chromosomes 1–22, and a
maximum of 100 concurrent array tasks.

Required external inputs include the configured 1000 Genomes VCF and PLINK
files, retained-sample list, chromosome lengths, intergenic intervals, and
mask intervals. These paths point to the author's cluster data installation;
the submission scripts do not download or construct all of these inputs.

| Command | Purpose |
| --- | --- |
| `bash 1_submit_sim_model.sh` | Simulate chromosome × replicate datasets. |
| `bash 2_submit_calc_sim_chrom_stats.sh` | Calculate simulation statistics and combine results. |
| `bash 3_submit_calc_onekg_chrom_stats.sh` | Prepare empirical chromosome datasets, calculate statistics, and combine results. |
| `bash 4_submit_calc_onekg_genome_stats.sh` | Calculate and combine empirical genome statistics. |
| `bash 5_submit_calc_simOnekgDownsample_chrom_stats.sh` | Match simulated SNP density to empirical data, calculate statistics, and combine results. |

Wait for step 1 to finish successfully before step 2. Complete the empirical
preparation in step 3 before steps 4 and 5; step 5 also requires the simulated
data. Dependencies within each multi-stage wrapper use Slurm `afterok`;
separate invocations of the numbered wrappers are not automatically chained.
Submission returning successfully means jobs were queued, not completed.

`OUT_DIR` in `other_scripts/const.sh` selects the simulation trajectory through
its suffix: `_2T12Consistent` or `_largeGrowth`. Run the simulation and
simulation-statistics workflows for each trajectory needed by the analyses.
Density-matched output directories append `OnekgDownsample` to `OUT_DIR`.
Empirical outputs use `ONEKG_OUT_DIR`. Logs currently go under
`/home1/karatas/logs/`, grouped by job name.

Existing-output handling differs among worker stages. Some simulation products
are reused when present, while other products are regenerated. Review the
relevant worker before rerunning against an existing output directory.

## 4. Analysis usage for generating figure objects

R scripts read the pipeline's summary data and produce reusable ggplot and
patchwork objects. Manuscript figure scripts save these objects as `.rds`
files; they do not export publication image files automatically.

Before running R, update the paths in the analysis and figure scripts for your
installation. They currently call
`setwd("~/OOA_NAAdmixture/analysis_scripts/")`, read from `~/scratch/`, and
write to `/home1/karatas/proj/OOA_NAAdmixture_data`. The analysis expects both
growth trajectories, their density-matched counterparts, and empirical data
at the configured locations. There is no single command-line path override.

The analysis scripts execute their workflows when sourced:

| Analysis script | Figure content |
| --- | --- |
| `calc_ADX_Ne.R` | Demographic histories and generation-specific mixing proportions |
| `ancestry.R` | Ancestry summaries, distributions, and contrasts |
| `diversity.R` | Nucleotide diversity, Watterson's theta, and contrasts |
| `sfs.R` | Site-frequency spectra and contrasts |
| `ld_decay.R` | LD decay and contrasts |
| `kinship.R` | Kinship distributions and contrasts |

For example, after configuring paths, generate the ancestry figure in R:

```r
setwd("~/OOA_NAAdmixture/analysis_scripts")
Sys.setenv(OOA_BOOTSTRAP_WORKERS = "4")
source("ancestry.R")
source("figures/f2_ancestry.R")
```

`OOA_BOOTSTRAP_WORKERS` controls parallel bootstrap workers. If unset, the
helper defaults to one fewer than the available cores, with a minimum of one.
Choose a worker count appropriate for the allocated CPUs and memory.

Figure scripts source their supporting analysis if expected plot objects are
absent. In an existing R session, source the analysis again after changing
inputs or plotting settings so figures use refreshed objects.

Main figure entry points are `f1_model.R`, `f2_ancestry.R`,
`f3_allele_frequencies.R`, and `f4_kinship.R` under
`analysis_scripts/figures/`. Supplementary figure entry points use the
`sf1_` through `sf10_` prefixes in the same directory. Each script saves a
correspondingly named RDS object in its configured `OUTPUT.DIR`.

Read and export a saved object separately, for example:

```r
library(ggplot2)
library(patchwork)
figure <- readRDS(
  "/home1/karatas/proj/OOA_NAAdmixture_data/f2_ancestry.rds"
)
print(figure)
ggsave("f2_ancestry.pdf", plot = figure, width = 12, height = 8)
```

The export dimensions above are an example; choose dimensions for the intended
layout. RDS writes to an existing filename replace that saved object. Analysis
scripts also save intermediate plot objects to their configured output
directories. Supplementary table scripts are in `analysis_scripts/tables/`.
