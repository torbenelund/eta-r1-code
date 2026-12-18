# eta-r1-code

Code that reproduces every number, table and figure (main text and supporting information) of

> T. E. Lund, R. Sangill, M. S. Vinding. **Lumping magnetisation transfer into the MP2RAGE inversion efficiency
> yields consistent R1 across protocols and resolutions.** arXiv:[2612.24524](https://arxiv.org/abs/2612.24524) [physics.med-ph], 2026; doi:[10.48550/arXiv.2612.24524](https://doi.org/10.48550/arXiv.2612.24524).

from the public data set, with the R1 maps made by [atr-toolbox](https://github.com/torbenelund/atr-toolbox).

## What you need

* MATLAB R2021a or later (tested with R2025a), with the Image Processing Toolbox and the Statistics and Machine
  Learning Toolbox.
* [SPM25](https://www.fil.ion.ucl.ac.uk/spm/) with the [CAT12](https://neuro-jena.github.io/cat/) toolbox installed
  in `spm/toolbox/CAT`. CAT12 is not run by default, but its surface templates and readers are used.
* [atr-toolbox](https://github.com/torbenelund/atr-toolbox), the version in `requirements.json`.
* About 55 GB of free disk space for `output/`: about 30 GB of results and resampled maps stay, and about 21 GB of
  unpacked copies of the derivatives (`output/tmp/`) are removed at the end (`'KeepTmp', true` keeps them).
* The data set `ds-atr-mp2rage` from OpenNeuro ([ds009211](https://openneuro.org/datasets/ds009211), version 1.0.1,
  doi:[10.18112/openneuro.ds009211.v1.0.1](https://doi.org/10.18112/openneuro.ds009211.v1.0.1)), with its
  derivatives:
  * `derivatives/atr-toolbox`: R1 maps, B1+ maps, tissue maps, NLM-filtered maps and FatNav motion estimates;
  * `derivatives/cat12`: the CAT12 results of the paper (segmentations, central surfaces, cortical samples and
    thickness), made with CAT12 version CAT26.0.rc3 (r3250).

## Reproduce the paper

```matlab
cd eta-r1-code
reproduce('Data', '/path/to/ds-atr-mp2rage', 'Toolbox', '/path/to/atr-toolbox', 'SPM', '/path/to/spm25');
```

The paths are stored in `config/paths.json` (not part of the repository), so later runs need only `reproduce()`. A full run takes about two
hours on a recent laptop. Everything is written to `output/`:

| Folder | Content |
|---|---|
| `output/tex/atr_keys.tex` | every number of the paper as a LaTeX key (`\atrset{key}{value}`), collected from the `keys_*.tex` of the steps |
| `output/tables/` | the LaTeX bodies of the tables |
| `output/figures/` | the figures of the main text and the supporting information (PDF and PNG) |
| `output/results/` | intermediate results (eta scans, eta(R1) line, region tables) |
| `output/derivatives/` | maps made by this code (eta maps, atlas labels, R1 with eta(R1) from tissue) |
| `output/cat12/` | the CAT12 results used (imported from the data set, or made by CAT12) |
| `output/reproduce_report.csv` | each key with its reproduced and published value |

At the end, `reproduce` compares every key with the published value (`tests/reference_keys.tex`) and lists any
that differ. `reproduce('Figures', false)` skips the figures; `reproduce('From', 'cortical_surfaces')` resumes
a run at a given step. `output/tmp/` is removed only when a run finishes, so a run that stops can be resumed
without unpacking the derivatives again.

### Running CAT12 yourself

```matlab
reproduce('RunCAT12', true, 'Out', '/path/to/new/output');
```

segments the reference R1 maps, builds the cortical surfaces and samples them with CAT12 instead of importing the
shared results; the run then takes about 3.5 hours on an Apple M4 Max and needs about 55 GB in `Out`. The thickness
check (CAT12 on R1 maps made with a constant eta, 3 subjects x 18 eta) is imported from the shared results;
`reproduce('RunCAT12', true, 'RunCAT12EtaScan', true, ...)` reruns it as well, which adds about 10 hours and 8 GB.
With CAT26.0.rc3_3250, MATLAB R2025a and macOS on Apple silicon the full rerun reproduced all keys exactly. A
different CAT12 version, platform or MATLAB release need not reproduce the shared results bit for bit, so the report
then also gives the difference of each numeric key from the published value, to be judged against the reported
uncertainties.

## Files

Each module is a class of static methods in the package `+er1`, called as `er1.<module>.<method>(config, ...)`;
`help er1.<module>` lists its methods and `help er1.<module>.<method>` tells what a step reads and writes.

| File | What it does |
|---|---|
| `reproduce.m` | runs every step in order and compares the keys with the published values |
| `+er1/config.m` | the paths (data set, derivatives, CAT12 results, toolbox, SPM, output) and the settings in `config/` |
| `+er1/data.m` | reads the data set, the toolbox derivatives and the maps and results of this code |
| `+er1/inputs.m` | `series_extras` (INV2 magnitudes, earlier Sa2RAGE B1+ map of session 2), `cat12_import` (shared CAT12 results) |
| `+er1/eta_fit.m` | `eta_scan` (eta scan per subject and tissue), `eta_line` (pooled eta(R1) line), `eta_tissue` (R1 maps of model ME) |
| `+er1/eta_checks.m` | `eta_sweep` (tissue R1 against a constant eta), `eta_vs_b1` (best eta against B1+), `leave_one_out` |
| `+er1/eta_spatial.m` | `eta_regions` (atlas regions), `eta_map` (voxel-wise eta), `slab_profile` |
| `+er1/cortex_maps.m` | `cortical_surfaces` (R1 at mid-cortex), `sd_volumes` (spread across protocols in the volume), `eta_thickness` |
| `+er1/b1_source.m` | `self_b1_fit`, `self_b1_600_maps`, `b1_source_numbers`: B1+ fitted from the MP2RAGE protocols themselves |
| `+er1/pd_analyses.m` | `pd_models`, `pd_mtv_regions`: proton density of the models |
| `+er1/supporting.m` | the small analyses behind single statements of the text and the SI |
| `+er1/numbers.m` | tissue R1 ranges, tissue medians and SDs, regional eta, literature values, and `eta_keys`, which writes every number of the paper as a key and the tables |
| `+er1/model.m` | look-up banks and B1+ look-ups on top of `atr.model` (the signal model and look-up tables are those of atr-toolbox) |
| `+er1/tex.m`, `+er1/util.m`, `+er1/fig.m` | LaTeX keys and tables, utilities, figure style |
| `figures/fig_curves.m`, `fig_maps.m`, `fig_tissue.m` | the figures (see below) |
| `config/` | protocols, analysis settings and literature values |
| `tests/reference_keys.tex` | the published values of the keys the paper uses |

## Figures

| Figure | Method | File in `output/figures/` |
|---|---|---|
| 1 | `fig_curves.protocols` | `eta_fig_protocols` |
| 2, 6 | `fig_curves.cross_protocol` | `eta_fig_crossprot_900`, `eta_fig_crossprot_600` |
| 3 | `fig_curves.b1_pulse` | `eta_fig_b1_pulse` |
| 4 | `fig_curves.sweep` | `eta_fig_sweep` |
| 5 | `fig_curves.eta_r1` | `eta_fig_eta_r1` |
| 7, S4 | `fig_maps.cortex` | `eta_fig_cortex`, `eta_si_cortex_sub-01`, `eta_si_cortex_sub-03` |
| 8, S5-S9 | `fig_maps.volume` | `eta_fig_volume900`, `eta_si_volume900_sub-0*`, `eta_si_volume600*` |
| 9 | `fig_tissue.regions` | `eta_fig_regions` |
| S1 | `fig_maps.slab_profile` | `eta_si_slab_profile` |
| S2 | `fig_maps.eta_map` | `eta_si_eta_map` |
| S3 | `fig_curves.leave_one_out` | `eta_fig_loo` |
| S10 | `fig_maps.b1_source_maps` | `eta_si_b1source` |
| S11 | `fig_curves.b1_residual` | `eta_fig_b1_residual` |
| S12 | `fig_tissue.pd_models` | `eta_si_pd_models` |

`er1.fig` holds the style and the layout helpers shared by the figures.

## Citing

Please cite the paper and the archived version of this repository that you used (each version has its own DOI on
Zenodo; all versions: doi:[10.5281/zenodo.25209104](https://doi.org/10.5281/zenodo.25209104)). The R1 maps are made
with atr-toolbox, and
the surfaces with CAT12; please cite them as given in their documentation.

## Acknowledgements

As described in the paper, the code was developed with the assistance of Claude Code (Anthropic; Claude Opus 5.5),
following the Frame–Explore–Refine–Commit (FERC) framework. The author defined the methods, reviewed and validated
all code against the published results, and takes full responsibility for it.

## Licence

MIT (see `LICENSE`). The shared CAT12 results in the data set are made with CAT12, which is GPL licensed.
