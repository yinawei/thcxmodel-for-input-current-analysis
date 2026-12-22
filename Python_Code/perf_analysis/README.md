# Recall performance

Follow the [repository setup and example preparation](../../README.md) before running these commands from the repository root.

## Fig. 5d from the supplied examples

```bash
python Python_Code/perf_analysis/plot_mean_performance_time_savesourcedata.py
```

This uses BNC trial 1 for seeds 2–9 with STDP on. It plots mean sequence similarity at each recall probe and writes `source_data/SourceData_Figure_5d.xlsx`. Figures are saved under `Python_Code/perf_analysis/figures/`.

## Task performance from full simulations

Generate trials 0–9 for every seed from 2 through 9. In `Main_perf.py`, select one configuration per run.

| Input | ROOT under Simulations_Code | CONDITION |
| --- | --- | --- |
| BNC | Simulations_Data | `"hard"` |
| Biological | Simulations_Data | `"Bio"` |
| BNC with STDP off | Simulations_Data_STDPOFF | `"hard"` |

Set `MAKE_PLOTS = False` for noninteractive analysis. Then run

```bash
python Python_Code/perf_analysis/Main_perf.py
```

The script counts scores below 80% as zero when averaging task performance over all recall trials. It writes `Perf_<condition>_python_8seeds.npz` under the selected root. The archive contains `Baseline`, `Before` and `After`. To plot new results, point the performance notebooks to these files.
