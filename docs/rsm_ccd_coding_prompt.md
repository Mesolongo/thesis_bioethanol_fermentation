# Context

I'm continuing an M.Sc. Bioengineering thesis project: kinetic modeling of bioethanol fermentation by *S. cerevisiae* (Andrews substrate inhibition + Response Surface Methodology), implemented in Python with `scipy.integrate.solve_ivp`. Repo: `thesis_bioethanol_fermentation`, already on GitHub, connected here as a local folder.

Batch, fed-batch, and continuous modes are all fully built and working:

- `src/fermentation/params.py` — `params` (literature-sourced values, clearly separated from explicitly-flagged placeholders), `toggles`, `conditions` (batch T/pH), `fedbatch_conditions` (V0/F0/Sfeed, constant-feed strategy), `continuous_conditions` (D/Sfeed), `continuous_toggles` (copy of `toggles` with `cell_death_on=True`)
- `src/fermentation/kinetics.py` — four-factor `mu(S,P,T,pH)`, unchanged across all three modes
- `src/fermentation/batch.py` — `batch_odes` + `run_batch()`
- `src/fermentation/fedbatch.py` — `feed_rate()` (constant-F0 strategy), `fedbatch_odes()` + `run_fedbatch()`
- `src/fermentation/continuous.py` — `continuous_odes()` + `run_continuous()` + `washout_scan()`
- `src/fermentation/plotting.py` — `plot_batch`/`plot_fedbatch`/`plot_continuous`/`plot_washout_curve`, `sanity_check`/`sanity_check_fedbatch`/`sanity_check_continuous`
- `notebooks/01_batch_model.ipynb`, `02_fedbatch_model.ipynb`, `03_continuous_model.ipynb` — all executed, run clean end to end
- `docs/Bioethanol_Fermentation_Kinetic_Framework-2.pdf` — full math framework with citations (Section 2.1 batch, 2.2 fed-batch, 2.3 continuous, Section 3 parameter table, Section 4 simplification options)
- `docs/batch_mode_coding_prompt.md` — original coding-phase brief (batch only, superseded in scope by this document)
- `docs/assumptions_and_placeholders.pdf` — log of every parameter that ISN'T a direct literature value, with rationale, now covering all three modes (Sections 1–2 batch literature/placeholders, 3 pH detail, 4 toggles, 5 batch conditions, 6 fed-batch additions, 7 continuous additions, 8 calibration/results log) — update this whenever a parameter changes, same pattern going forward

Please read through the docs and existing src files first to pick up context before we continue.

**How I want to work:** step by step, one piece at a time, not a finished script dumped all at once. Explain the reasoning/math behind each piece as we build it. Let me write/adjust code myself where possible — but if I say I'm stuck or ask you to just write something, go ahead and give me the code directly rather than only hints. Flag judgment-call/placeholder values explicitly rather than presenting them as sourced. When there's a genuine design/scope decision that isn't derivable from the framework doc, ask me before deciding rather than picking for me.

# What's already known about a couple of the numbers involved

At the illustrative continuous-mode operating point, `washout_scan()` located the washout point empirically at approximately D≈0.15–0.16 h⁻¹ (consistent with a ~0.251 h⁻¹ best-case ceiling from the Andrews term alone at P=0). This matters directly for setting a continuous-mode CCD range on D — any upper bound needs to stay clear of that.

# Next step: RSM / Central Composite Design (CCD), all three modes

My framework doc's CCD ranges — T 25–45°C, pH 4.0–7.0, S0 100–200 g/L, X0 0.5–2.5 g/L — were written with **batch mode specifically** in mind; those are the four factors that make sense for a batch run, and batch mode's factors/ranges are already fixed, no new decision needed there.

**Scope has expanded**: my supervisor asked me to build RSM designs for all three modes — batch, fed-batch, and continuous — not batch alone. Before any code, I want to work through the open design questions this raises, mode by mode:

- **Fed-batch factors**: candidates are T, pH, and some subset of F0, Sfeed, V0. None of these have CCD ranges anywhere in my framework doc — it only worked out ranges for batch. Need to decide which become RSM factors (probably not all of T/pH/F0/Sfeed/V0 at once — five factors is a lot for one CCD) and what ranges are defensible given the F0/Sfeed over-feeding behavior already observed in notebook 02.
- **Continuous factors**: candidates are T, pH, D, Sfeed. Same problem — no ranges specified in the framework doc, and D's upper bound is constrained by the washout point above.
- **Response variable(s)** per mode: batch/fed-batch naturally give a final-time response (e.g. ethanol titer at a fixed end time); continuous is different in kind — its natural response is a *steady-state* value (P* or volumetric productivity D·P*), not a fixed-time endpoint, so the response definition itself needs deciding, not just its value.
- **Structure**: one shared CCD/RSM notebook covering all three modes, or three separate designs (likely three, given the different factor sets and response definitions, but worth confirming).

Start by helping me settle the fed-batch and continuous factor/range/response questions above, then we'll build CCD generation, wire each design point up to `run_batch()`/`run_fedbatch()`/`run_continuous()` (or `washout_scan()`-style steady-state extraction for continuous) to get responses, and then fit the RSM regression for each mode.
