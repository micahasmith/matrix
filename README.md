# Matrix Analyzer in R

This project is an R-only toolkit for performing broad analysis on a numeric matrix and turning the results into:

- quantitative findings
- structural classifications
- interpretations
- potential real-world usages

## What it analyzes

Given a numeric matrix, the project attempts as many sensible analyses as possible, including:

- dimensions, sparsity, density, missingness, sign balance, and integer/binary checks
- row-wise and column-wise descriptive statistics
- rank, determinant, trace, norms, condition number, QR, Cholesky eligibility
- eigenvalue analysis for square matrices
- singular value decomposition for any numeric matrix
- low-rank structure and effective dimensionality
- symmetry, diagonal, triangular, orthogonality, positive semidefiniteness, and definiteness checks
- row/column similarity, distance structure, and hierarchical clustering
- graph-like analysis when the matrix looks like an adjacency matrix
- Markov-chain style analysis when the matrix looks row-stochastic
- interpretation and suggested downstream uses based on detected properties

## Project structure

- `R/utils.R`: utility helpers
- `R/analysis.R`: analysis module loader
- `R/analysis_matrix.R`: metadata, descriptive statistics, structural analysis
- `R/analysis_linear_algebra.R`: SVD, rank, norms, conditioning, determinant/trace
- `R/analysis_eigenvalues.R`: eigenvalue computation and dump-oriented eigen metrics
- `R/analysis_eigenvalues.R`: eigenvalue computation, modal summaries, and degeneracy metrics
- `R/analysis_patterns_special.R`: clustering patterns, graph/Markov/special-case analysis
- `R/analysis_dynamics.R`: trajectory generation and dynamical-system dump artifacts
- `R/analysis_recursive.R`: span and reordered-space analysis
- `R/interpretation.R`: judgment/output module loader
- `R/judgment_matrix.R`: general narrative interpretation and dendrogram generation
- `R/judgment_eigenvalues.R`: eigenvalue-specific judgment and next-step guidance
- `R/judgment_eigenvalues.R`: eigenvalue-specific judgment, modal interpretation, and spectral comparison overviews
- `R/judgment_dynamics.R`: dynamical-system interpretation and next-step guidance
- `R/output_dumps.R`: dump-only artifact writers
- `R/output_judgment.R`: judgment/report writers and dump-walking helpers
- `scripts/produce_dumps.R`: stage 1 dump production
- `scripts/analyze_dumps.R`: stage 2 judgment from existing dumps
- `scripts/run_analysis.R`: command-line entrypoint

## Usage

Analyze a CSV file in one combined pass:

```bash
Rscript scripts/run_analysis.R --input=data/my_matrix.csv
```

Analyze the full matrix and every contiguous submatrix span:

```bash
Rscript scripts/run_analysis.R --input=data/my_matrix.csv --all-spans
```

Analyze the original matrix plus reordered matrix spaces:

```bash
Rscript scripts/run_analysis.R --input=data/my_matrix.csv --all-spaces
```

Compute everything for offline review, including reordered spaces and every span inside each space:

```bash
Rscript scripts/run_analysis.R --input=data/my_matrix.csv --all-spaces --all-spans
```

Produce dump-only artifacts for a later second-stage analysis pass:

```bash
Rscript scripts/produce_dumps.R --input=data/my_matrix.csv --all-spaces --all-spans
```

Walk an existing dump directory and generate interpretations and next-step reports:

```bash
Rscript scripts/analyze_dumps.R --input=outputs/dumps_latest
```

Write results to a custom directory:

```bash
Rscript scripts/run_analysis.R --input=data/my_matrix.csv --output=outputs/run_01
```

Generate and analyze a built-in example matrix:

```bash
Rscript scripts/run_analysis.R
```

## Input format

- CSV containing numeric values only
- no headers are required
- the loader first tries a raw numeric grid, then falls back to a header-plus-row-name layout

## Outputs

The script writes:

- `analysis_summary.txt`: human-readable report
- `analysis_dendrogram.txt`: text-tree of the available pipeline and triggered detection branches
- `eigenvalue_interpretation.txt`: eigenvalue-specific narrative interpretation
- `dynamics_interpretation.txt`: dynamical-system narrative interpretation
- `analysis_results.rds`: full machine-readable object
- `row_summary.csv`: row-level descriptive statistics
- `column_summary.csv`: column-level descriptive statistics
- `singular_values.csv`: singular value spectrum
- `eigenvalues.csv`: eigenvalues when applicable
- `eigenvalue_metrics.csv`: machine-readable eigenvalue metrics and flags when applicable
- `dynamics_summary.csv`: per-initial-condition trajectory growth summaries
- `trajectory_series.csv`: long-format trajectory dump for generated runs
- `mode_projection.csv`: leading-mode projection summaries for discrete trajectories
- `eigenvector_modes.csv`: dominant and second-mode weight summaries when applicable
- `eigenvalue_degeneracy.csv`: repeated-eigenvalue cluster and multiplicity diagnostics when applicable
- `eigenvalue_degeneracy_sweep.csv`: tolerance-sweep diagnostics for defect and multiplicity stability

The dump-production script writes only machine/data artifacts such as:

- `run_manifest.rds` and `run_manifest.csv`
- `analysis_results.rds`
- `row_summary.csv`, `column_summary.csv`, `singular_values.csv`, `eigenvalues.csv`
- `eigenvalue_metrics.csv`, `eigenvector_modes.csv`, `eigenvalue_degeneracy.csv` when applicable
- `dynamics_summary.csv`, `trajectory_series.csv`, `mode_projection.csv` when applicable
- `span_eigen_comparison.csv` and `space_eigen_comparison.csv` when enabled
- `span_analysis_results.rds` and `space_analysis_results.rds` when enabled
- nested `spaces/...` and `spans/...` dump folders when enabled

The dump-analysis script reads those artifacts and writes judgment-oriented files such as:

- `analysis_summary.txt`
- `analysis_dendrogram.txt`
- `eigenvalue_interpretation.txt`
- `eigenvalue_interpretation.txt`
- `dynamics_interpretation.txt`
- `span_overview.txt`
- `span_eigen_comparison.txt`
- `space_overview.txt`
- `space_eigen_comparison.txt`

When `--all-spans` is used, it also writes:

- `span_summary.csv`: one row per contiguous submatrix span
- `span_overview.txt`: high-level overview across all spans
- `span_analysis_results.rds`: full machine-readable span results
- `spans/<span_id>/...`: complete per-span analysis output folders

When `--all-spaces` is used, it also writes:

- `space_summary.csv`: one row per analyzed matrix space
- `space_overview.txt`: high-level overview across spaces
- `space_analysis_results.rds`: full machine-readable space results
- `spaces/<space_id>/...`: complete per-space analysis folders

If `--all-spaces --all-spans` are used together, each space folder also contains its own nested span analysis outputs.

## Notes

This implementation is intentionally base-R-first so it remains entirely within R without package installation requirements.

Brute-force span analysis grows quickly. The runner defaults to `--max-spans=2500` as a safety limit.

Reordered spaces are intended for offline computation and later judgment. The project writes comparison datasets so you can inspect how properties change across original and reordered matrix spaces without rerunning the analysis.
