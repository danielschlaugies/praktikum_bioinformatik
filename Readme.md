# Conserved RNA candidate analysis

This repository contains scripts and analysis outputs for screening AFUBlnc transcript alignments for candidate structured RNAs.
The main workflow uses RNAz to find candidate alignment windows, then assesses RNAz-positive windows
with R-scape CaCoFold for evidence of covarying base pairs.

## Repository contents

- `pipeline.py` runs the main RNAz and R-scape workflow.
- `bioinf26.yaml` is a pinned Conda environment specification.
- `high_priority/` and `low_priority/` organize transcript candidates and their alignments and analysis files.
- `results/` contains combined TSV result tables from prior analyses.
- `figures/` and `blastx/` contain selected plots and BLASTX outputs.
- `scripts/` contains additional analysis scripts; `old_scripts/` contains
  earlier workflow implementations.
- `tests/` contains unit tests for the analysis pipeline.

## Environment

Create and activate the Conda environment:

```bash
conda env create -f bioinf26.yaml
conda activate bioinf26
```

The YAML includes an absolute `prefix` from its original machine.
When using a different machine, replace or remove that `prefix:` entry before creating the
environment.
The main pipeline also needs the `R-scape` executable available on `PATH`; it is not explicitly listed in the environment file.

Required command-line tools include `esl-alistat`, `esl-reformat`,
`esl-alirev`, `rnazWindow.pl`, `RNAz`, and `R-scape`.

## Run the main pipeline

Each target directory must contain a curated Stockholm alignment named
`v3_rm.sto`. For example, to analyze the targets under `high_priority/`:

```bash
python pipeline.py --root high_priority
```

To run one target, optionally using multiple workers:

```bash
python pipeline.py --root high_priority \
  --target AFUBlnc_5356.2 \
  --jobs 4
```

`--root` must point to a directory whose immediate subdirectories are named
`AFUB*` and contain `v3_rm.sto`.
By default, the pipeline discovers all such directories; `--target` can be repeated to select multiple targets.
Run `python pipeline.py --help` to see the available settings. Defaults include 200-nt windows, a 20-nt slide, and an RNAz RNA-class probability cutoff of 0.01.

The pipeline writes these combined tables directly into the selected root directory, replacing existing files with the same names:

- `rnaz_candidates.tsv` — RNAz window scores and predictions.
- `rscape_classification.tsv` — final outcome and interpretation per window.
- `rscape_records.tsv` — detailed, machine-readable RNAz and R-scape results.

Per-target intermediate files and R-scape outputs are written under each target's `analysis/` directory.
RNAz-negative windows are not sent to R-scape.
An outcome of `supported` means at least one covarying base pair was observed;
`not_supported_with_power` means none were observed despite mean power above
10%; `uninformative` means the result is inconclusive, including when power is low or unavailable.

## Other scripts

- `python convert_tsv_to_latex.py INPUT.tsv` prints TSV rows formatted as
  LaTeX table rows.
- `search_homologes.bash -i QUERY.fa` runs the RNAHub homolog search. This
  script expects the input FASTA and genome database in the Bioinf26 shared
  data directories under `$HOME/shared/Bioinf26/Data/`; it is specific to
  that environment.
- `scripts/experiment_rscape_diversity.py` runs an exploratory alignment and
  R-scape sampling experiment. Use `--help` to see its options.

`clean.bash` deletes directories named `analysis` and files named
`v3_rm.revserse.sto` throughout the current directory tree. Use it only when
those files are no longer needed.


