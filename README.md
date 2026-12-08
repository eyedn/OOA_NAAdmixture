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

The Python environments were defined by two Conda specifications. Environment
creation used the following commands from the repository root:

```bash
conda env create -f environment_OOA_NAAdmixture.yml
conda env create -f environment_fastStructure.yml
```

The main environment includes Python >=3.11, stdpopsim, msprime, tskit, tszip,
numpy, pandas, pyarrow, scikit-allel, and tspop. The separate fastStructure
environment uses Python 2.7, numpy, scipy, Cython 0.24, and GSL. These YAML files
are dependency specifications rather than fully pinned environment snapshots.

The Slurm workers use the following software modules:

- `gcc/13.3.0`
- `htslib/1.19.1`
- `bcftools/1.19` for VCF preparation and simulation output processing
- `vcftools/0.1.16` for SNP-density matching
- `plink2/2.00a4.3`
- `conda`

Each worker loaded the subset required for its analysis. ADMIXTURE and
fastStructure were installed separately, with executable paths recorded in
`other_scripts/const.sh`.

R analysis requires tidyverse, nanoparquet, ggh4x, patchwork, glue, scales,
future, furrr, and parallelly. The repository does not specify an R version or
provide an R package lockfile.

## 3. Slurm scripts usage

The computational workflow was submitted through five numbered Bash scripts
from the repository root. Each script submitted its worker jobs with `sbatch`.

Repository and software paths, input references, empirical data, output
locations, and Slurm resource settings were centralized in
`other_scripts/const.sh`. The configured defaults specify 50 replicates,
500 sampled individuals per simulated population, chromosomes 1–22, and a
maximum of 100 concurrent array tasks.

External inputs included the configured 1000 Genomes VCF and PLINK
files, retained-sample list, chromosome lengths, intergenic intervals, and
mask intervals. These inputs were supplied separately from the submission
workflow. Log paths were specified in the submission scripts.

| Command | Purpose |
| --- | --- |
| `bash 1_submit_sim_model.sh` | Simulate chromosome × replicate datasets. |
| `bash 2_submit_calc_sim_chrom_stats.sh` | Calculate simulation statistics and combine results. |
| `bash 3_submit_calc_onekg_chrom_stats.sh` | Prepare empirical chromosome datasets, calculate statistics, and combine results. |
| `bash 4_submit_calc_onekg_genome_stats.sh` | Calculate and combine empirical genome statistics. |
| `bash 5_submit_calc_simOnekgDownsample_chrom_stats.sh` | Match simulated SNP density to empirical data, calculate statistics, and combine results. |

Simulation statistics in step 2 depended on the simulation outputs from
step 1. Empirical preparation in step 3 supplied inputs for steps 4 and 5;
step 5 also used the simulated data. Within each multi-stage submission,
Slurm `afterok` dependencies enforced successful completion of preceding jobs.
The numbered submission scripts were invoked separately.

`OUT_DIR` in `other_scripts/const.sh` selects the simulation trajectory through
its suffix: `_2T12Consistent` or `_largeGrowth`. The simulation and
simulation-statistics workflows were applied to both trajectories.
Density-matched output directories append `OnekgDownsample` to `OUT_DIR`.
Empirical outputs use `ONEKG_OUT_DIR`. Logs are grouped by job name in the
configured log directories.

Existing-output handling is stage dependent: some simulation products are
reused when present, while other products are regenerated.

## 4. Analysis usage for generating figure objects

R scripts read the pipeline's summary data and generated reusable ggplot and
patchwork objects. Manuscript figure scripts assembled these objects and saved
them as `.rds` files. Image export was a separate step.

Working directories, input data directories, and output locations were
specified within the analysis and figure scripts. The analyses used both
growth trajectories, their density-matched counterparts, and empirical data
at these configured locations.

The analysis workflows were executed by sourcing the following scripts:

| Analysis script | Figure content |
| --- | --- |
| `calc_ADX_Ne.R` | Demographic histories and generation-specific mixing proportions |
| `ancestry.R` | Ancestry summaries, distributions, and contrasts |
| `diversity.R` | Nucleotide diversity, Watterson's theta, and contrasts |
| `sfs.R` | Site-frequency spectra and contrasts |
| `ld_decay.R` | LD decay and contrasts |
| `kinship.R` | Kinship distributions and contrasts |

For example, the ancestry analysis and figure assembly were run in R as
follows, starting from the repository root:

```r
setwd("analysis_scripts")
Sys.setenv(OOA_BOOTSTRAP_WORKERS = "4")
source("ancestry.R")
source("figures/f2_ancestry.R")
```

`OOA_BOOTSTRAP_WORKERS` controls parallel bootstrap workers. If unset, the
helper defaults to one fewer than the available cores, with a minimum of one.
The example above specifies four workers.

Figure scripts source their supporting analysis when expected plot objects
are absent. When those objects are already present in the R session, the
figure scripts reuse them.

Main figure entry points are `f1_model.R`, `f2_ancestry.R`,
`f3_allele_frequencies.R`, and `f4_kinship.R` under
`analysis_scripts/figures/`. Supplementary figure entry points use the
`sf1_` through `sf10_` prefixes in the same directory. Each script saves a
correspondingly named RDS object in its configured `OUTPUT.DIR`.

Saved objects could subsequently be read and exported. The following example
illustrates this separate export step using a generic output path:

```r
library(ggplot2)
library(patchwork)
figure <- readRDS("/path/to/outputs/f2_ancestry.rds")
print(figure)
ggsave("f2_ancestry.pdf", plot = figure, width = 12, height = 8)
```

The export dimensions above are illustrative. RDS writes to an existing filename replace that saved object. Analysis
scripts also save intermediate plot objects to their configured output
directories. Supplementary table scripts are in `analysis_scripts/tables/`.
