# Reporting runtime

AMREvoFlow uses the shared `multiqc_1.33` container for technical FastQC HTML,
host Python's standard library for canonical status/provenance tables, and R
for scientific PNGs. No combined MultiQC/matplotlib image is required.
Nextflow explicitly activates AMREvoFlow's own R project from each work directory.

## Dependencies and first setup

Direct dependencies: R 4.4.x, renv, ggplot2, dplyr, tidyr, patchwork and ape.
Base R reads TSVs and writes PNGs. The independent lockfile contains 38
recursive package records, generated from the locally tested R 4.4.3 library:
renv 1.1.8, ggplot2 3.5.1, dplyr 1.2.1, tidyr 1.3.2, patchwork 1.2.0, ape 5.8-1.
It does not import the exploratory project's full library.

`rstudio/4.4.2` is the initial Slurm configuration and still requires cluster
verification. R patch-version differences produce a warning and are recorded;
another minor version is rejected. renv pins packages, not the R binary,
compilers, fonts or system libraries. Record the module and session information.

After checking module availability, restore once on a compute node if packages
need compilation:

```bash
module load rstudio/4.4.2
Rscript --vanilla bin/setup_reporting.R --project "$PWD"
```

This explicit setup bootstraps renv into ignored `.r-bootstrap/` if needed and
restores the project library without changing `renv.lock`. Cache and sandbox
state remain in ignored project `renv/` paths. Rcpp/ape and other compiled
dependencies need working build tools; R package installation cannot supply
missing OS libraries.

Then test actual rendering and aggregation, without sequencing analysis:

```bash
module load apptainer/1.5.0
bin/check_reporting.sh
```

The check writes temporary synthetic cohort PNGs and a Newick tree, then runs
the shared MultiQC image on a synthetic FastQC report. Its known `pip check`
inconsistencies remain unresolved until that functional aggregation is tested;
`multiqc --version` alone is insufficient validation.

Every analysis with plots enabled also runs a small R dependency/PNG preflight
before manifest validation and sample tasks. Tasks never install packages.
Validation-only execution and `--render_plots false` do not require R.

## Figures and recovery

Nine cohort PNGs are saved under `cohort/current/plots/` and the run snapshot.
Figure 7 preserves the stacked-count design and established AMREvo ST colours.
Numeric timepoints include -1 and all patients in the isolate registry remain
visible. Grey indicates no displayed hybrid ST, without inferring sampling
history. Groups exceeding ten eligible isolates display the first ten by
sample ID, with capping reported in the caption; Figure 6 and the canonical
table retain all samples. Non-E. coli and unapproved failed assembly QC are
excluded from ST figures. Configured QC thresholds are passed to R.

Tree PNGs use ape; the more elaborate exploratory ggtree annotations are not
reproduced in this version. Cohort package versions are merged into the one
`software_versions.tsv`; `provenance/r_reporting_session.txt` records
`sessionInfo()` and the lock checksum. Tree sessions are retained beside PNGs.
The GEMSWEEP finalizer refreshes canonical tables and then the same R plots.

Plotting failures preserve canonical tables and per-sample results. Recover
with `-resume`. R module/lock changes do not enter the biological software hash;
removing the old reporting-image entry during this migration may invalidate
pre-migration caches once. Later reporting-only changes will not do so.

## Local validation

`python3 -m unittest discover -s tests -v` includes R integration checks when
Rscript is available. They exercise ST eligibility/counts, negative timepoints,
pending/empty cohorts, capping at ten, a 1,733-isolate/25-patient cohort, PNG
signatures and Newick rendering. The tests may explicitly use a matching system
library; production Nextflow tasks always activate the project renv library.
