# Denmark COVID-19 SIR models

[Visit the Paper](https://docs.google.com/document/d/1dZTI67JPBjJHe_e2zEfpxi6HKEjp7dViN9Phi_DcdOo/edit?usp=sharing)

Julia fits SIR, two-rate SIR, and SIRS to Denmark case reports from November 28, 2021, through November 27, 2022. Blue figures compare annual fits, four-week forecasts, and compartment behavior.

## Run

Install Julia 1.10.10 or a compatible later version. Open a terminal inside the extracted `denmark-sir` folder.

First run: install the recorded packages using an internet connection.

```bash
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. covid_sir.jl
```

Later runs require only the second command. Initial package compilation can take several minutes. The included dataset allows later runs without a data download. Results overwrite CSV files under `results/`; five blue charts are saved as PNG and PDF under `figures/`.

Regenerate figures without fitting:

```bash
julia --project=. plot_results.jl
```

## Code

| File | Purpose |
|---|---|
| `covid_sir.jl` | Equations, numerical solution, parameter fitting, main entry point |
| `data_io.jl` | Source-data selection, weekly aggregation, CSV output |
| `analysis.jl` | Annual fits, forecasts, sensitivity, numerical checks |
| `plot_results.jl` | Blue figures generated directly in Julia |
| `Project.toml`, `Manifest.toml` | Package requirements and recorded versions |
| `docs/` | Paper additions, paragraph replacements, and copy locations |

The function `derivative` writes the equations directly using Julia’s Greek variable names:

```julia
dS = -β*S*I/P + ω*R
dI =  β*S*I/P - γ*I
dR =  γ*I - ω*R
dC =  ρ*β*S*I/P
```

Numerical integration uses fractions with P = 1 internally, then converts outputs back to people. Optim.jl supplies Nelder–Mead fitting. Plots.jl creates the figures. Fitting uses 12 initial guesses, fixed recovery/reporting assumptions, and a separate eight-week training/four-week forecast experiment.

## Interpretation and sources

Reported cases include multiple variants. SIR captures the main winter wave but misses later reports. Testing changes limit biological interpretation. The 180-day SIRS protection duration is an assumption, not a measured immunity estimate.

Source: [JHU CSSE COVID-19 data](https://github.com/CSSEGISandData/COVID-19), CC BY 4.0. Exact source URL and checksum: `data/provenance.txt`. Attribution: `DATA_ATTRIBUTION.md`.

Optional independent verification requires Python with NumPy, pandas, and SciPy:

```bash
python -m pip install -r requirements_optional.txt
python verify_results.py
```

![Annual model comparison](figures/02_model_comparison.png)
