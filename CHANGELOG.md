# Changelog

## 2.0.0

The results are unchanged: every key, table, results file, derivative and figure is identical to version 1.0.1
(checked bit for bit on ds009211 1.0.1), except for the new marks in Figures 2 and 6 (see New).

### New

* Figures 2 and 6 (`fig_curves.cross_protocol`): the mean over the protocols of the subject's CSF, GM and WM medians
  is drawn in each histogram panel as a dotted line, with its value under the axis ("tissue mean" in the legend).
  The tissue names sit in the upper right of their bands; the protocol keys are centred over the histograms and the
  subject key over the median column.

### Changed

* Needs atr-toolbox 2.0.0. The copies of toolbox code are gone: the MP2RAGE signal, the contrasts, the look-up tables,
  the ATR look-up and the NLM filter are those of the toolbox (`atr.model.signal`, `atr.model.contrasts`,
  `atr.model.lookup_table`, `atr.model.apply_atr`, `atr.nlm.denoise`, `atr.nlm.first_difference_noise`,
  `atr.nlm.robust_sd`), so a fix there reaches this code too.
* Fewer, deeper modules, all in the package `+er1`: `config` (paths and settings; was `er1_setup` and part of
  `er1.io`), `data` (reading; the rest of `er1.io`), `numbers` (tissue ranges, eta numbers, regions, literature keys
  and `eta_keys`; was `analysis/*.m`), `supporting` (was `analysis/supporting_analyses.m`), `tex` (now also
  `collect_keys` and `read_keys`), and the step classes of `pipeline/` and `analysis/` (`er1.inputs`, `er1.eta_fit`,
  `er1.eta_checks`, `er1.eta_spatial`, `er1.cortex_maps`, `er1.b1_source`, `er1.pd_analyses`). `er1.model` keeps only
  what the paper adds to the toolbox's model (look-up banks, B1+ look-ups, the Sa2RAGE saturation pulse).
* Help texts in one pattern (usage, Inputs, Options, Outputs); full variable names; error ids `er1:...`.
* One function for the grids of `config/analysis.json` (`er1.util.grid`) instead of seven copies of the formula.
* Optional inputs are Name-Value options, validated in `arguments` blocks: `er1.data.derivative` and
  `er1.data.output_file` (`'Suffix'`), `er1.config.protocols`, `er1.pd_analyses.pd_models` and
  `fig_curves.cross_protocol` (`'Session'`), `er1.config.sa2rage_protocol(session, 'Earlier', true)`,
  `er1.fig.save_figure` (`'Resolution'`), `er1.fig.draw_frame` (`'LineWidth'`, `'Colour'`), `er1.fig.nice_ticks`
  (`'MaxBins'`), `er1.util.fit_receive` (`'SigmaVoxels'`, `'Iterations'`) and `er1.model.sa2rage_saturation_mz`
  (`'OffResonance'`, `'Duration'`, `'NutationFrequency'`, default the Sa2RAGE pulse). Inputs of the same kind that
  could be swapped unnoticed are grouped: `er1.model.lookup_table_bank(side, grids)` with `grids.B1`, `.eta`, `.R1`,
  and `er1.data.series_file(config, subject, 'ses-1/C900', descriptionSuffix)`; `er1.model.constant_eta_r1` reads
  the analysis settings itself. Every public function has an `arguments` block.

### Fixed

* `er1.config.setup`: `~` in paths is expanded; a new data set clears stale derivative, CAT12 and output paths; SPM
  is put on the path also when the toolbox already is.
* Complex images and masks are read with the header scaling (`er1.data.read_complex`, `er1.data.read_mask`);
  before, they were read without it (no change for ds009211, where the scaling is 1).
* The unpacked copy of a derivative in `<out>/tmp` is renewed when the derivative is newer.

## 1.0.1

Version cited in the paper (doi:10.5281/zenodo.25209105).
