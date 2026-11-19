# thcxmodel-for-input-current-analysis

Simulation, analysis, and plotting code for biological (Bio) and BNC input currents in a thalamocortical network model.

## Workflow

1. Run the network simulations.
2. Install the Python environment.
3. Run the Python analysis and plotting scripts.
4. Run the PSD, theta–gamma coupling, and figure notebooks.

Analysis requires simulation outputs. To reproduce the manuscript figures only, install the Python environment and run the notebooks in `Python_Code/plot_for_figures` using the bundled data.

## Repository structure

```text
thcxmodel-for-input-current-analysis/
|-- Simulations_Code/
|   |-- Simulations_Data/          # Simulation templates by seed
|   |-- Simulations_Data_STDPOFF/  # STDP-off simulation templates
|   `-- input_waveform/            # Input current waveforms
`-- Python_Code/
    |-- Simulations_Data/          # Subset of simulation outputs
    |-- perf_analysis/             # Performance analysis scripts
    |-- psd_coupling_analysis/     # PSD and coupling notebooks
    `-- plot_for_figures/          # Figure scripts, notebooks, and prepared data
```

All `cd` commands below start from the repository root.

## 1. Run the simulations

Simulations require GNU C++ with OpenMP support. Apple's default `g++` is Clang and does not support the Makefile's `-fopenmp` option. Rebuild the supplied binaries before use.

Templates: `Simulations_Code/Simulations_Data/rand2` through `rand9`. STDP-off templates: `Simulations_Code/Simulations_Data_STDPOFF`. Input waveforms: `Simulations_Code/input_waveform`.

Example for one seed:

```bash
cd Simulations_Code/Simulations_Data/rand2
bash copy_sweep_Bio
bash copy_sweep_hard
for trial in rand_Bio{0..9} rand_hard{0..9}; do
    mkdir -p "$trial/out"
done
bash run_sweep_Bio
bash run_sweep_hard
```

Repeat for the required seeds and conditions. `Bio` denotes biological input; `hard` denotes BNC input. Each trial writes to its `out/` directory.

## 2. Install the Python environment

Run from the repository root:

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install numpy scipy 'matplotlib>=3.9' jupyterlab
```

## 3. Run the Python scripts (.py)

The bundled `Python_Code/Simulations_Data` contains only a subset of outputs. Generate the missing trials before running full analyses. Copy outputs into that tree or update the analysis paths to the generated data.

### Performance analysis

```bash
cd Python_Code/perf_analysis
python Main_perf.py
python plot_mean_performance_time.py
```

Before running:

- In `Main_perf.py`, set `ROOT`, `FILENAMES`, `CONDITION` (`"Bio"` or `"hard"`), and `MAKE_PLOTS`. Each configured seed requires trials 0–9. Results are saved under `ROOT`.
- In `plot_mean_performance_time.py`, set `SIMULATION_ROOT` to the intended data tree.

### Additional plotting scripts

The standalone scripts require additional inputs: `plot_full_cx_signals.py` expects `Python_Code/Sleep_C++`; `plot_seq_example.py` expects trial `params.txt` and uncompressed `time_cx`. Configure their input paths before running.

```bash
cd Python_Code/plot_for_figures
python plot_full_cx_signals.py
python plot_seq_example.py
```

## 4. Run the notebooks (.ipynb)

Launch notebooks from their own directory and run cells from top to bottom.

### PSD and theta–gamma coupling

```bash
cd Python_Code/psd_coupling_analysis
jupyter lab
```

Set the input paths, then run the relevant notebook from top to bottom:

- `calculate_psd.ipynb`
- `calculate_theta_gamma_coupling.ipynb`
- `calculate_theta_gamma_coupling-gamma.ipynb`

Voltage inputs must match the filename used by the notebook (`time_cx` or `time_cx.gz`).

### Reproduce the manuscript figures

The six notebooks use the bundled data; rerunning simulations is unnecessary.

```bash
cd Python_Code/plot_for_figures
jupyter lab
```

Run each notebook from top to bottom, using this directory as its working directory:

- `Performance-comparison-HARDvsBio.ipynb`
- `Performance-comparison-HARDvsSTOPSTDP.ipynb`
- `comparison-single_psd.ipynb`
- `plot_forfigures-raster.ipynb`
- `theta_gamma_coupling_plot.ipynb`
- `theta_gamma_coupling_plot-gamma.ipynb`

The notebooks read prepared NPZ files from `data/` and example simulation outputs from `../Simulations_Data/`. NumPy reads `time_cx.gz` directly; no extraction is needed.
