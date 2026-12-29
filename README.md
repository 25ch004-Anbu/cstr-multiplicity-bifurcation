# `B-02` — Non-Isothermal Exothermic CSTR Multiple Steady States & Bifurcation Map Workbench

![Python 3.11+](https://img.shields.io/badge/python-3.11%2B-blue.svg)
![License: MIT](https://img.shields.io/badge/license-MIT-green.svg)
![Version](https://img.shields.io/badge/version-1.0.0-teal.svg)
![Cost](https://img.shields.io/badge/execution-₹0_open_source-brightgreen.svg)

> **Domain:** Reaction Engineering & Reactors | **Tier:** Intermediate | **Priority Score:** 7.66/10 (Rank #51)  
> **Contribution Class:** `Standard Implementation + Stability Analysis` | **Data Provenance:** `deterministic_dynamical_system`

## Engineering Problem
Exothermic industrial reactors (polymerization, nitration, sulfonation) exhibit ignition/extinction hysteresis and abrupt runaway jumps across narrow coolant-temperature or residence-time margins.

## Scope & Implementation Summary
Non-isothermal exothermic CSTR multiple steady-state solver, Van Heerden heat-generation vs heat-removal curve, Jacobian eigenvalue stability, and Hopf/limit-cycle bifurcation screening.

## Mathematical Model & Governing Equations
- Mass balance: $\frac{dC}{dt} = \frac{C_f - C}{\tau} - k(T)C$
- Energy balance: $\frac{dT}{dt} = \frac{T_f - T}{\tau} + \frac{(-\Delta H_r)}{\rho C_p}k(T)C - \frac{UA}{V\rho C_p}(T - T_c)$

## Verification Plot
![Verification Plot](results/overview.png)



## Quickstart (₹0 Local Reproduction)
```bash
git clone https://github.com/25ch004-Anbu/cstr-multiplicity-bifurcation.git
cd cstr-multiplicity-bifurcation
python -m pip install -e ".[dev]"
ruff check src tests
pytest -v
python -m cstr_bifurc.cli --out-dir results
```

## Repository Layout
```text
cstr-multiplicity-bifurcation/
├── src/cstr_bifurc/          # Pure typed engineering model & CLI
├── tests/                   # Unit tests, conservation & benchmark checks
├── docs/LIMITATIONS.md      # Honest scope, bounds & upgrade path
├── results/                 # Reproducible summary JSON, report & PNG figure
├── .github/workflows/ci.yml # Automated ruff + pytest CI
├── CITATION.cff
├── LICENSE
└── pyproject.toml
```

## Known Limitations & Honest Scope
See [docs/LIMITATIONS.md](docs/LIMITATIONS.md). All computational results are strictly separated from unperformed physical lab measurements; zero experimental/CFD/GPU data is fabricated.

## References
- Uppal, A., Ray, W. H., & Poore, A. B. (1974). *Chem. Eng. Sci.*, 29(4), 967-985.

## Citation
Cite using [`CITATION.cff`](CITATION.cff) — `https://github.com/25ch004-Anbu/cstr-multiplicity-bifurcation`.
