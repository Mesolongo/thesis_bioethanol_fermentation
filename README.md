# Kinetic Modeling of Bioethanol Fermentation

M.Sc. Bioengineering thesis project. Andrews substrate-inhibition kinetics +
Response Surface Methodology for *S. cerevisiae* bioethanol fermentation,
covering batch, fed-batch, and continuous modes.

## Structure

```
thesis_bioethanol_fermentation/
├── docs/                     Reference material
│   ├── Bioethanol_Fermentation_Kinetic_Framework-2.pdf   the math framework
│   ├── batch_mode_coding_prompt.md                        batch coding-phase brief
│   ├── rsm_ccd_coding_prompt.md                           RSM/CCD coding-phase brief (all 3 modes)
│   └── assumptions_and_placeholders.pdf                   parameter assumptions/placeholders log
├── src/fermentation/         Installable package - the actual model code
│   ├── __init__.py
│   ├── params.py             parameter dict, toggles, operating conditions
│   ├── kinetics.py           mu(S,P,T,pH) and its four component factors
│   ├── batch.py               batch-mode ODE system + solve_ivp wrapper
│   ├── fedbatch.py            fed-batch ODE system
│   ├── continuous.py          continuous ODE system + washout analysis
│   └── plotting.py           shared plotting / mass-balance-check helpers
├── notebooks/                 One notebook per fermentation mode / phase
│   ├── 01_batch_model.ipynb
│   ├── 02_fedbatch_model.ipynb
│   ├── 03_continuous_model.ipynb
│   └── 04_rsm_ccd_design.ipynb
├── data/
│   ├── raw/                   Any experimental/literature data as-received
│   └── processed/             Cleaned data used for fitting/validation
├── results/
│   ├── figures/                Generated plots
│   └── tables/                 Generated tables (e.g. RSM/CCD outputs)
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
  citation in a comment) vs. open/placeholder (alpha, beta, ms — no
  literature value yet), per the framework doc.
- `toggles` in `params.py` let you turn maintenance and non-growth-associated
  ethanol production on/off for the with/without sensitivity comparison.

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
- [ ] RSM / CCD design
