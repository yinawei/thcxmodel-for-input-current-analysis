# Thalamocortical model for input current analysis

Run each shell block from the repository root in Bash. To plot the supplied examples, start at section 2. To regenerate the simulation outputs, use a separate checkout and start at section 1. Running simulations in the example checkout can overwrite recordings.

## 1. Run the simulations

Use Linux with glibc, GNU g++, OpenMP and Make. The model uses GNU random-number functions. For each trial, the suffix 0–9 selects one of ten waveforms after the time column in the CSV.

| Condition | Input in `Simulations_Code/input_waveform` | Trial prefix |
| --- | --- | --- |
| Biological | `bio10-4.csv` | `rand_Bio` |
| BNC | `HW10.csv` | `rand_hard` |
| Unmodulated gamma | `HW_gamma10-2.csv` | `rand_gamma_hard` |

For Fig. 5a–b, run the no-input and BNC simulations.

```bash
for run in rand2_hardNO rand2_hard; do
    (cd "Simulations_Code/Sleep_C++/$run" && mkdir -p out && make -B run) || break
done
```

For the sequence task, generate trials from the seed-specific templates. The following block runs 80 Bio and 80 BNC simulations with STDP on, 80 BNC simulations with STDP off and 10 gamma controls for seed 3. To test one condition, run only the first call to `run_trials` with a single seed.

```bash
(
set -e
run_trials() (
    cd "Simulations_Code/$1/rand$2"
    bash "copy_sweep_$3"
    for i in {0..9}; do
        (cd "rand_$4$i" && mkdir -p out && make -B run) || exit 1
    done
)
for seed in {2..9}; do
    run_trials Simulations_Data "$seed" hard hard
    run_trials Simulations_Data "$seed" Bio Bio
    run_trials Simulations_Data_STDPOFF "$seed" hard hard
done
run_trials Simulations_Data 3 hard_gamma gamma_hard
)
```

## 2. Install Python dependencies

The [requirements file](Python_Code/requirements.txt) installs all seven packages below.

| Purpose | Packages |
| --- | --- |
| Numerical analysis and signal processing | `numpy`, `scipy` |
| Plotting | `matplotlib>=3.9` |
| Running notebooks | `jupyterlab`, `nbclient`, `ipykernel` |
| Excel export | `openpyxl` |

```bash
python3 -m venv .venv
source .venv/bin/activate
python -m pip install -r Python_Code/requirements.txt
mkdir -p Python_Code/plot_for_figures/figures Python_Code/perf_analysis/figures source_data
```

Optional gamma control verification uses the BNC waveforms and matches energy separately for each channel. The script writes `HW_gamma10-2.regenerated.csv` alongside the archived input.

```bash
python Simulations_Code/input_waveform/create_hw_gamma10.py
```

## 3. Run Python scripts

For the example checkout, restore missing configuration files from the matching templates and decompress voltage recordings. Existing files are preserved. Fig. 5a–b require both sleep runs from section 1 if their recordings are absent.

```bash
(
set -e
cd Simulations_Code
for seed in {2..9}; do
    d="Simulations_Data/rand$seed"
    if [ ! -f "$d/rand_hard1/connection_info2" ]; then
        cp "$d/rand_hardTEMP/connection_info2" "$d/rand_hard1/"
    fi
done
if [ ! -f Simulations_Data/rand3/rand_hard1/params.txt ]; then
    cp Simulations_Data/rand3/rand_hardTEMP/params.txt Simulations_Data/rand3/rand_hard1/
fi
for f in Sleep_C++/*/out/time_cx.gz Simulations_Data/rand3/*/out/time_cx.gz; do
    if [ -f "$f" ] && [ ! -f "${f%.gz}" ]; then gzip -dk "$f"; fi
done
)
```

Generate Fig. 5 and the three Excel workbooks in `source_data/` (5ab, 5c and 5d, respectively).

```bash
python Python_Code/plot_for_figures/plot_full_cx_signals_savesourcedata.py
python Python_Code/plot_for_figures/plot_seq_example_savesourcedata.py
python Python_Code/perf_analysis/plot_mean_performance_time_savesourcedata.py
```

Fig. 5d plots sequence similarity for BNC trial 1 across seeds 2–9 with STDP on. To plot synaptic weights, run `plot_all_weights.py` and `plot_task_weight_time.py` in `Python_Code/perf_analysis`.

For full task performance, first generate trials 0–9 for every seed in the selected condition. In `Python_Code/perf_analysis/Main_perf.py`, set `ROOT` to the STDP-on or STDP-off directory and `CONDITION` to `"Bio"` or `"hard"`. Use `"hard"` for STDP off.

```bash
python Python_Code/perf_analysis/Main_perf.py
```

The script writes `Perf_<condition>_python_8seeds.npz` under the selected simulation root.

## 4. Run notebooks

Start `jupyter lab` at the repository root. Run each notebook from top to bottom with its own directory as the working directory.

### Recalculate from simulations

In `Python_Code/psd_coupling_analysis` run

- `calculate_psd.ipynb` for Bio trials 0–9, seeds 2–6. For BNC, switch the trial path to `rand_hard` and change the aggregate output filename before rerunning.
- `calculate_theta_gamma_coupling.ipynb` for Bio versus BNC, seed 3, trials 0–9. For gamma versus BNC, switch both `filepath_bio` and `savefilename` to the commented gamma alternatives and rerun.

### Plot the results

In `Python_Code/plot_for_figures`, the performance and coupling notebooks read prepared NPZ files from `data/`. To use new results, point their input variables to the new archives. For STDP off, the plotting archive is named `Perf_hard_python_stdpoff_8seeds.npz`. Check filename capitalization on Linux.

| Notebook | Input |
| --- | --- |
| `Performance-comparison-HARDvsBio.ipynb` | Bio and BNC performance |
| `Performance-comparison-HARDvsSTOPSTDP.ipynb` | BNC performance with STDP on and off |
| `theta_gamma_coupling_plot.ipynb` | Bio versus BNC coupling |
| `theta_gamma_coupling_plot-gamma.ipynb` | Gamma versus BNC coupling |
| `comparison-single_psd.ipynb` | `psd_data.npz` in the Bio and BNC seed 3, trial 1 output directories |
| `plot_forfigures-raster.ipynb` | Seed 3, trial 1 voltage, spike and current recordings |

Figures are saved in the respective Python subdirectories under `figures/`.

## Tested environment and runtime

The supplied examples were tested on macOS 26.7.3 (Apple M5 Pro, 64 GiB RAM) with an x86_64 Python 3.9.20 environment, NumPy 2.0.2, SciPy 1.13.1, Matplotlib 3.9.4 and openpyxl 3.1.5. The table reports wall time for a single sequential run using the Agg backend. Each script or notebook ran in its own Python process.

| Task | Approximate time |
| --- | ---: |
| Regenerate and verify gamma controls | 2 s |
| Fig. 5a–b and Excel export | 8 s |
| Fig. 5c and Excel export | 4 s |
| Fig. 5d and Excel export | 13 s |
| Both synaptic weight scripts | 2 s |
| Six plotting notebooks, executed as Python cells | 7 s |
| Total | 36 s |

These timings exclude installation, decompression, Jupyter startup, full network simulations and recalculation of all performance and coupling statistics. Linux simulation runtime and compiler version were not measured in this test.

The reference Bio–BNC coupling results were reproduced separately using Python 3.9.7, NumPy 1.21.2 and SciPy 1.7.3 (MI p = 0.2201, MVL p = 0.4080). Numerical library versions can affect phase binning. Use this reference environment when checking the archived statistics.

## Model attribution

The thalamocortical network model was adapted from the computational model developed by Wei et al. (2020).

[Original repository](https://github.com/bazhlab-ucsd/sleep-sws-stimulation)

The present implementation extends the original model to investigate the effects of biological and BNC-generated rhythmic inputs on cortical dynamics and memory consolidation.

All original author attribution notices have been retained.

## Reference

Wei et al. (2020). [Stimulation Augments Spike Sequence Replay and Memory Consolidation during Slow-Wave Sleep](https://doi.org/10.1523/JNEUROSCI.1427-19.2019). *Journal of Neuroscience*, **40**(4), 811–824.
