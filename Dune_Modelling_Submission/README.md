# Water supply and sandworm persistence in a local Dune greening trial

DESE71019 Modelling and Simulation

| File | Contents |
| --- | --- |
| [Report (PDF)](Dune_Modelling_Report.pdf) | Final English coursework report |
| [Wolfram notebook](Dune_Modelling.nb) | Explicit Wolfram equations and runnable solvers for M1–M3, saved results and an interactive phase portrait |
| [code/](code/) | Wolfram model files, Wolfram figure export, command-line runner and Python checks |
| [data/](data/) | Numerical results, solver settings, the M2 basin grid and independent checks |
| [figures/](figures/) | System diagram and all figures used in the report |

## Reproduce the results

Open `Dune_Modelling.nb` in Wolfram. Each model section shows its equations, an executable `NDSolveValue` example and saved outputs. The notebook embeds all nine report figures and a static preview of its `Manipulate` phase portrait. Wolfram can run the saved controls for habitat inflow and the two initial populations. Keep the files in their existing relative locations when reevaluating the notebook from a fresh kernel. The three full model runs write to `data/` and were verified with Wolfram 15.0.1.

From the submission directory, the notebook cells that regenerate the report data can be run in a terminal:

```sh
WolframKernel -noinit -noprompt -script code/run_all.wls
```

If `WolframKernel` is outside your PATH, use its full path. For a standard macOS installation of Wolfram, this is `/Applications/Wolfram.app/Contents/MacOS/WolframKernel`.

All nine report figures are exported from Wolfram (`code/export_figures.wls`); the Python scripts provide the independent solver checks. To regenerate the figures, run `wolframscript -file code/export_figures.wls`, or `Get` the file from a notebook; the images are written to `figures/mma/`. The Python commands below reproduce the earlier versions of the figures alongside the checks. The M2 script uses the [2,601-point basin grid](data/m2_basin.csv) at a managed inflow of 2,500 m³/year. The [M3 metrics](data/m3_metrics.json) record the 20-year inflow tests, the 10- and 40-year comparisons and the same-phase history gaps for two perturbed sandworm prehistories. The M1 and M3 scripts also run the independent DOP853 and Radau checks. The scripts were verified with Python 3.13, NumPy 2.3.1, SciPy 1.16.0 and Matplotlib 3.10.3.

```sh
python3 code/system_scope.py
python3 code/plot_m1.py
python3 code/plot_m2.py
python3 code/m3_verify_plot.py
```

The [M2 results](data/m2_results.json) include the four 4,000-year constant-inflow continuations at 2,500 m³/year, the sealing thresholds, and the event times for reaching 40 sandworms. Run times depend on the machine. The report gives the irrigation and population criteria.
