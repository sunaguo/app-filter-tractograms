<h1 align="center">Subsample streamlines from a tractogram</h1>

<p align="center">
  Randomly subsample streamlines from a tractogram, from the whole tractogram or from each tract of a white matter classification.
</p>

## At a glance

> **Randomly samples a given number or percentage of streamlines from a tractogram (tck). With a white matter classification (wmc), it samples within each tract, optionally only the tracts you name.**

| | |
|---|---|
| **Inputs** | `neuro/track/tck` · `neuro/wmc` (optional) |
| **Outputs** | `neuro/track/tck` · `neuro/wmc` (if a classification is given) · `neuro/tcks` (optional) |
| **Container** | `brainlife/dipy:1.1.1` (python3, nibabel, numpy, scipy) |
| **Resources** | 1 CPU · 16 GB memory · 30 min walltime |

#### Inputs

| Input | Datatype | Required | Description |
|---|---|---|---|
| `track` | `neuro/track/tck` | yes | Tractogram to subsample. |
| `classification` | `neuro/wmc` | no | Classification of the tractogram's streamlines into tracts. Must have one entry per streamline. |

#### Outputs

| Output | Datatype | Description |
|---|---|---|
| `subsampled_track` | `neuro/track/tck` | `subsampled_track/track.tck`, the subsampled tractogram. Also contains `summary.json` with input/output counts per tract. |
| `classification` | `neuro/wmc` | New `classification.mat` for the subsampled tractogram (same tract names and IDs as the input), `tracts/*.json` and `tracts/tracts.json` for the subsampled streamlines (at most 1000 per tract, for visualization), and the remaining files of the input wmc (VTK surfaces) copied unchanged. |
| `tracts_tck` | `neuro/tcks` | One subsampled `.tck` per tract. Only if `save_per_tract` is set. |

<details>
<summary><b>Parameters</b> (5)</summary>

| Parameter | Type | Default | Description |
|---|---|---|---|
| `n_streamlines` | integer | | Number of streamlines to sample (per tract if a classification is given). Takes precedence over `percentage`. |
| `percentage` | number | | Percentage (0-100] of streamlines to sample (per tract if a classification is given). |
| `tracts` | string | all | Comma-separated tract IDs (1-based position in the classification's names) or names to subsample. Needs a classification. |
| `save_per_tract` | boolean | `false` | Also write one tck per tract to `tracts_tck/`. |
| `seed` | integer | random | Random seed for reproducible sampling. |

One of `n_streamlines` or `percentage` is required. A tract with fewer streamlines than requested keeps all of them.  Tracts left out by `tracts` are removed from `tracts/` and `tracts/tracts.json` (`classification.mat` keeps all names and IDs).

</details>

## Running the App

### On brainlife.io

Choose a `neuro/track/tck` tractogram (and optionally a `neuro/wmc` classification), set `n_streamlines` or `percentage`, and press **Execute**.

### Locally

You need [Singularity/Apptainer](https://apptainer.org/), or a Python environment with `nibabel`, `numpy` and `scipy`.

1. Create `config.json` with the paths to your inputs (see `config.json.example`):

   ```json
   {
       "track": "track/track.tck",
       "classification": "classification",
       "n_streamlines": 1000,
       "seed": 1
   }
   ```

   `classification` can be the wmc directory or its `classification.mat`.

2. Run the App:

   ```bash
   ./main
   ```

   or, with your own Python, `python3 main.py`.

## Outputs

```text
subsampled_track/
├── track.tck           the subsampled streamlines
└── summary.json
classification/         only with a classification
├── classification.mat  index for the subsampled streamlines
├── tracts/             rewritten for the subsample, selected tracts only
└── surfaces/           copied from the input wmc
tracts_tck/             only with save_per_tract
└── <tract>.tck
```

## Troubleshooting

- **`classification has N entries but tractogram has M streamlines`**: the classification was made from a different tractogram.
- **`unknown tract '...'`**: names must match the classification's tract names; IDs start at 1.
