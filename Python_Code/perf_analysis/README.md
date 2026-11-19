# Performance analysis

From this directory, configure `ROOT`, `FILENAMES`, `CONDITION` (`"Bio"` or `"hard"`), and `MAKE_PLOTS` in `Main_perf.py`, then run:

```bash
python Main_perf.py
```

Each configured seed requires trials 0–9 with `out/spike_time`. Results are written to `ROOT`.

To plot performance over time, configure `SIMULATION_ROOT` in `plot_mean_performance_time.py`, then run:

```bash
python plot_mean_performance_time.py
```

See the [repository README](../../README.md) for installation and simulation commands.
