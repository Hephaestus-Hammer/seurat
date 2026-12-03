# Seurat

Seurat-backed module for omnibenchmark scRNA pipelines.

## Setup

```sh
pixi install
pixi run check
```

`pixi run check` loads all runtime libraries and prints `OK`. Run it after install to confirm the environment is healthy.

Run the unit tests with `pixi run -e dev test`.

## Usage

### Gene selection (`select` entrypoint)

Selects highly variable genes from normalized expression data using Seurat's VST method.

```sh
pixi run Rscript select.R \
  --output_dir <dir> \
  --name <name> \
  --normalized.h5 <normalized.h5> \
  --rawdata.h5ad <rawdata.h5ad> \
  --filtered.cellids <cellids.txt.gz> \
  --selection_type <seurat_vst|seurat_vst_batch> \
  --number_selected <int> \
  --batch_variable <obs_column>   # required for seurat_vst_batch only
```

Output: `<output_dir>/<name>_normalized_selected.h5`

**Selection types:**
- `seurat_vst` — VST on all cells jointly (`FindVariableFeatures`)
- `seurat_vst_batch` — VST run per batch, features aggregated with `SelectIntegrationFeatures`

## Profiling (optional)

`pca` and `cluster` entrypoints have profiled twins, `pca-prof` and `cluster-prof`, which run the
same R script under [denet](https://github.com/btraven00/denet): `denet --json run
pca.R`. denet must be on `PATH` in the job's environment. With `--json` the JSONL trace
(CPU, memory, threads) goes to stdout and the script's own output to stderr; under
omnibenchmark both land in the job's log. The script runs with the same arguments and
writes the same outputs, and the exit code is the script's.

Phases are logged by the vendored obkit logger (`src/obkit_logger.R`).

## Conda environment export

```sh
pixi run export-env
```

Exports the resolved environment to `envs/seurat.yml`. The environment is named after the repo root folder.
