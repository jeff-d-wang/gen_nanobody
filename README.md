# gen_nanobody

Targeted de novo nanobody design through backbone generation and sequence optimization.

Pipeline: target structure + epitope hotspots → RFantibody (CDR backbones, framework
fixed) → ProteinMPNN (CDR sequences) → re-prediction without the designed backbone as
template → confidence + geometry + Rosetta interface filters → ranked shortlist.

The final report is [report/main.tex](report/main.tex) (build with `latexmk -pdf main.tex` in `report/`).

## Layout

| Path | What goes there | Owner |
|---|---|---|
| [src/data/](src/data/) | AVIDa labels, $K_D$ curation, SAbDab2 target set, splits, date filtering | C, Charlie |
| [src/generate/](src/generate/) | RFantibody and RFdiffusion wrappers, hotspot specs, sampling sweeps | A, Aidan |
| [src/evaluate/](src/evaluate/) | ProteinMPNN CDR redesign, structure prediction, Rosetta scoring, metrics | B, Jeffery |
| [third_party/](third_party/) | cloned upstream repos, gitignored: `git clone --depth 1 https://github.com/dauparas/ProteinMPNN.git third_party/ProteinMPNN` | shared |
| [configs/](configs/) | one YAML per run; its hash is the run id | shared |
| [data/raw/](data/raw/) | untouched downloads (gitignored) | shared |
| [data/processed/](data/processed/) | splits, cluster representatives, label and $K_D$ tables (gitignored; commit the split CSVs if small) | shared |
| [runs/](runs/) | per-run outputs and manifest, named by config hash (gitignored) | shared |
| [rq2_affinity/](rq2_affinity/) | RQ2 affinity-ranking pipeline, results and source tables | C |
| [results/](results/) | the few tables and figures that go into the report (tracked) | shared |

`runs/` is regenerable and large; `results/` is small and cited by the report. That is the
only reason they are separate.

## Rules that aren't negotiable

Three come straight from the proposal, and breaking them invalidates the experiments:

1. The final-scoring predictor is never used during generation or candidate selection.
2. Bootstrap over nanobody and antigen clusters, not individual sequences.
3. Held-out test data is touched only after thresholds are frozen on the development set.

## Status

Project complete as of Nov 30. Generation, Boltz independent scoring, interface metrics, the
paired hotspot comparison, RQ1 (AVIDa) and RQ2 (affinity ranking) are done and written up in
the report. Descoped, and disclosed in the report: threshold calibration on a development set,
Rosetta interface scoring, the sampling-depth sweep and the shortlist. No compute remains: the
PSC allocation has ended and the AWS instance is retired and must not be recreated. See
[PLAN.md](PLAN.md) for the full record.
