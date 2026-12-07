# Kinetic Modeling of Bioethanol Fermentation

M.Sc. Bioengineering thesis project. Andrews substrate-inhibition kinetics +
Response Surface Methodology for *S. cerevisiae* bioethanol fermentation,
covering batch, fed-batch, and continuous modes.

## Structure

```
thesis_bioethanol_fermentation/
├── docs/                     Reference material
│   ├── Bioethanol_Fermentation_Kinetic_Framework-2.pdf   the math framework
│   ├── assumptions_and_placeholders.md                    parameter assumptions/placeholders log (source)
│   ├── assumptions_and_placeholders.pdf                   same, rendered via scripts/build_docs_pdf.sh
│   └── sensitivity_analyses.md                            supervisor-requested sensitivity analyses
├── src/fermentation/         Installable package - the actual model code
│   ├── __init__.py
│   ├── params.py             parameter dict, toggles, operating conditions
│   ├── kinetics.py           mu(S,P,T,pH) and its four component factors
│   ├── batch.py               batch-mode ODE system + solve_ivp wrapper
│   ├── fedbatch.py            fed-batch ODE system
│   ├── continuous.py          continuous ODE system + washout analysis
│   ├── rsm.py                 CCD construction, design evaluation, optimum finding
│   ├── analysis.py            common metrics (titre, ethanol mass, yield on sugar consumed,
│   │                          residual sugar, productivity), steady state, washout, validation
│   ├── ccd_study.py           one CCD/RSM study per mode: fit, candidate, direct search,
│   │                          out-of-sample validation (used by notebooks 04-07)
│   └── plotting.py           shared plotting / mass-balance-check helpers
├── notebooks/                 One notebook per fermentation mode / phase
│   ├── 01_batch_model.ipynb        batch model + sanity check
│   ├── 02_fedbatch_model.ipynb     fed-batch model + sanity check
│   ├── 03_continuous_model.ipynb   continuous model, steady state, washout curve
│   ├── 04_batch_ccd.ipynb          batch CCD/RSM + target-titre map + sensitivity
│   ├── 05_fedbatch_ccd.ipynb       fed-batch CCD/RSM + harvest metrics by objective
│   ├── 06_continuous_ccd.ipynb     continuous CCD/RSM + washout map and margin
│   └── 07_cross_mode_summary.ipynb common metrics, yield checks, surrogate validation
├── results/
│   ├── figures/                Generated plots
│   └── tables/                 Generated tables (CCD designs, RSM coefficients)
├── scripts/
│   └── build_docs_pdf.sh           renders the markdown docs to PDF
├── tests/                      Unit tests for kinetics/ODE functions
├── requirements.txt
└── .gitignore
```

## Design notes

- `src/fermentation/` holds the real logic as plain, testable Python modules.
  Notebooks import from it rather than redefining functions inline, so the
  same `mu()` and ODE functions are reused across batch/fed-batch/continuous
  and across notebooks without copy-paste drift.
- Parameters are split in `params.py` into fixed (literature-sourced, with
  citation in a comment) vs. open/placeholder (beta, ms — no literature
  value yet), per the framework doc. alpha is derived as Yps/Yxs so that
  ethanol per gram of sugar consumed never exceeds Yps = 0.431 g/g
  (below the 0.511 g/g stoichiometric maximum); the rate terms shared by
  all three modes are in `kinetics.reaction_rates()`.
- All CCDs use T = 30-42 C, the range over which the temperature
  parameters were measured; the earlier 25-45 C designs are rerun in each
  notebook as a sensitivity analysis.
- `toggles` in `params.py` let me turn maintenance, non-growth-associated
  ethanol production, and cell death on/off for the with/without sensitivity
  comparison.

## Setup

```bash
python -m venv .venv
source .venv/bin/activate
pip install -r requirements.txt
```

## Status

- [x] Batch mode: state variables + parameters
- [x] Batch mode: mu(S,P,T,pH)
- [x] Batch mode: dX/dt, dS/dt, dP/dt
- [x] Batch mode: solve_ivp integration + sanity check
- [x] Fed-batch mode
- [x] Continuous mode
- [x] RSM / CCD design (all three modes: notebooks 04-06)
- [x] Predicted optimum per mode, each verified against the real simulator
- [x] Yield-consistent ethanol formation, common metrics, washout map, out-of-sample surrogate validation (Dec 2026 revision)
- [ ] Fit `Yps`/`Yxs` (and so alpha), `beta`, `ms` against real time-course data (currently literature/placeholder values)
