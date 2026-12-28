# Tumor Growth, Drug Resistance, and Adaptive Therapy

> **Research sandbox:** This project is an educational and reproducible computer
> model of cancer treatment. It is **not** a validated patient model, a medical
> recommendation, or a clinical trial tool.

## What this project is about

Cancer is not always made of identical cells. A tumor may contain:

- **Drug-sensitive cells**, which respond well to chemotherapy.
- **Drug-resistant cells**, which survive more effectively during treatment.
- Many intermediate biological states that this simple model combines into
  those two groups.

Chemotherapy may kill sensitive cells very efficiently. If resistant cells are
already present or arise during treatment, removing the sensitive population can
leave more resources and less competition for resistant cells. This is often
described as **clonal selection** which means that treatment does not necessarily create every
resistant cell, but it can favor the resistant population by eliminating its
competitors.

The central question in this project is:

> **Under what conditions might changing chemotherapy dose over time outperform
> constant or fixed periodic treatment, without assuming that more drug is always
> better?**

This is the idea behind **adaptive therapy**. Instead of trying to destroy the
tumor immediately, an adaptive schedule may pause or reduce treatment while the
tumor is small. In this model, surviving sensitive cells can then compete with
resistant cells and slow their growth.

## Research objective

This project compares four theoretical treatment strategies:

| Strategy | How it works |
| No treatment | Tumor grows according to the chosen growth rule |
| Continuous | Drug input remains constant |
| Periodic | Drug is given in fixed on/off cycles |
| Adaptive | Drug is turned on or off according to simulated tumor burden |

The project asks whether adaptive treatment is better under some combinations of:

- initial resistant-cell fraction;
- resistance-associated fitness cost;
- sensitive-to-resistant transition rate;
- tumor carrying capacity;
- sensitive/resistant competition;
- drug killing strength and clearance;
- tumor size thresholds that start or stop treatment.

“Better” has to be defined clearly. This project reports several outcomes:

- time to progression;
- duration spent below a progression threshold;
- total tumor-burden area over time;
- final resistant-cell fraction;
- cumulative administered drug input;
- simulated drug concentration over time.

## Main scientific hypothesis

Adaptive therapy may help when:

1. resistant cells grow more slowly than sensitive cells without treatment;
2. resistant cells face competition from sensitive cells;
3. sensitive cells remain present because treatment is not completely maximal;
4. the tumor burden can be measured and used to control treatment.

Adaptive treatment may be ineffective or worse when:

- resistant cells have no meaningful fitness cost;
- competition is weak or spatially limited;
- nearly all cells are already resistant;
- transition to resistance is very rapid;
- control thresholds are poorly chosen;
- the reduced drug exposure allows uncontrolled tumor growth.

There is no single guaranteed advantage. The purpose of this package is to identify
which assumptions produce which outcomes and show why.

## How the model works

The baseline model has three changing quantities:

| Symbol | Meaning | Units |
| `S` | Sensitive cancer cells | 10^9-cell equivalents |
| `R` | Resistant cancer cells | 10^9-cell equivalents |
| `C` | Simulated drug concentration | Relative reference units |

The model tracks how these quantities change over time:
dS/dt = sensitive growth - sensitive drug killing
        - background death - transition to resistance
dR/dt = resistant growth - resistant drug killing
        - background death + transition from sensitive cells
dC/dt = drug input - clearance


The actual equations are:
dS/dt = [gS(S + alpha_R_to_S R) - dS - kS(C)] S - mu S
dR/dt = [gR(R + alpha_S_to_R S) - dR - kR(C)] R + mu S
dC/dt = u(t) - kel C
k_i(C) = kmax_i C / (EC50 + C)

### Biological meaning of each term

- **`gS` and `gR`** describe how fast each population grows.
- **`rS`** is the sensitive-cell growth rate.
- **`rR = rS × (1 - fitness_cost)`** is the resistant-cell growth rate. For
  example, a 20% fitness cost gives the resistant population 80% of the sensitive
  growth rate.
- **`K`** is the carrying capacity: the population level constrained by limited
  space and resources.
- **`alpha_R_to_S`** describes how resistant cells affect sensitive-cell growth.
- **`alpha_S_to_R`** describes how sensitive cells affect resistant-cell growth.
- **`mu`** is the sensitive-to-resistant phenotype transition rate.
- **`kS(C)` and `kR(C)`** are drug-killing terms for each population.
- **`kmax_i`** is the maximum possible killing rate for population `i`.
- **`EC50`** is the drug concentration at which killing reaches half of its maximum.
- **`u(t)`** is the treatment schedule: how much drug is added at time `t`.
- **`kel`** is the rate at which drug is cleared.

The transition term is one-way and conserves cell number: sensitive cells leave
the `S` population and enter the `R` population. The model does not distinguish
genetic mutation from reversible phenotypic switching.

### Growth rules

The package includes three common growth laws:

| Growth rule | What it assumes | When it is useful |
| Exponential | Growth does not slow with population size | Small tumors or short observation windows |
| Logistic | Growth slows as the population approaches `K` | Early stages of limited-resource growth |
| Gompertz | Growth slows strongly and continuously | Tumor curves that show decreasing growth speed |

Each rule is a mathematical approximation, not proof of a biological mechanism.

## What adaptive therapy does in this implementation

The adaptive controller uses tumor burden and hysteresis:
If burden reaches the start threshold, turn treatment on.
If burden falls to the stop threshold, turn treatment off.


The start threshold is higher than the stop threshold. This avoids rapid
switching around one boundary.

The controller is conservative with respect to information:

- it does not directly observe sensitive and resistant cell counts;
- it reacts only to simulated total tumor burden;
- it uses a fixed start and stop threshold;
- it is updated during the numerical simulation.

## Fair treatment comparisons

Two schedules can be biologically different even if their raw drug totals are
the same.

This project separates:

- **Administered drug input:** total drug added by the schedule.
- **Drug concentration:** modeled concentration after administration and clearance.
- **Drug concentration area under the curve (AUC):** exposure through time.
- **Tumor-burden AUC:** burden accumulated through time.

Before comparing schedules:

1. Match continuous and periodic schedules using cumulative administered input.
2. Match the adaptive schedule approximately by searching candidate drug input rates.
3. Report the adaptive dose-matching residual.
4. Report drug concentration AUC separately from administered input.
5. Use paired parameter values when comparing uncertainty between schedules.

This prevents a result caused mainly by different total exposure from being
mistaken for a result caused by treatment timing.

## What the project measures

The simulation reports:

- **Time to progression:** first sampled time at which total tumor burden reaches
  the configured threshold.
- **Duration below progression:** total time spent below the threshold.
- **Tumor-burden AUC:** cumulative tumor burden over the simulated follow-up.
- **Final resistant fraction:** resistant population divided by total population
  at the final time point.
- **Cumulative administered drug:** integral of the model’s drug input schedule.
- **Drug concentration AUC:** integral of the modeled concentration trajectory.

The model does not interpret these quantities as clinical outcomes. They are
research comparison metrics.

## Example of the intended workflow

1. Choose a growth rule and parameter set.
2. Choose initial tumor burden and resistant fraction.
3. Run no treatment.
4. Run continuous treatment.
5. Run periodic treatment with the same administered drug budget.
6. Run adaptive treatment and report its dose-matching residual.
7. Compare sensitive, resistant, total burden, drug input, and drug concentration.
8. Repeat across initial resistant fractions, fitness costs, competition strengths,
   and adaptive thresholds.
9. Identify parameter regimes where adaptive treatment is advantageous,
   ineffective, or detrimental.
10. Check solver convergence and controller resolution.

The demo notebook demonstrates this workflow.

## Quick start

### Windows

```powershell
py -m venv .venv
.\.venv\Scripts\Activate.ps1
python -m pip install -e ".[notebook,test]"
python -m pytest
python -m jupyter lab
```

Open [the demonstration notebook](notebooks/adaptive_therapy_demo.ipynb).

For the exact local Python 3.13 environment used during development:

```powershell
python -m pip install -r requirements-lock.txt
python -m pip install -e .
```

The lock file is platform-specific. The main project dependencies are NumPy,
SciPy, pandas, Matplotlib, and Jupyter.

## Project structure

```text
src/tumorgrowth/
  config.py          - model parameters and simulation settings
  models.py          - tumor and drug ordinary differential equations
  schedules.py       - no-treatment and treatment strategies
  dose_matching.py   - exposure-matching utilities
  simulation.py      - solve_ivp integration and outcome calculations
  sensitivity.py     - parameter sweeps and rank-based screening
  statistics.py      - summaries and uncertainty comparisons
  visualization.py   - scientific plots

notebooks/
  adaptive_therapy_demo.ipynb

tests/
  model and schedule regression tests

.github/workflows/
  tests.yml
```

## Scientific analyses included

The package supports:

- one-at-a-time parameter sweeps;
- seeded parameter-perturbation ensembles;
- paired schedule comparisons using identical parameter draws;
- resistant-fraction and fitness-cost parameter maps;
- sensitive/resistant trajectories;
- phase-space trajectories;
- drug schedules and concentration plots;
- outcome-comparison plots;
- uncertainty interval plots;
- adaptive-schedule dose matching;
- solver and output-step resolution checks.

The uncertainty ensemble is a **sensitivity scenario**, not a Bayesian posterior
or a patient-population confidence interval. A parameter sweep shows how the
model responds under its chosen assumptions. It does not prove that a real tumor
has the same behavior.

## Verified demonstration behavior

The local test suite currently passes 12 tests, and the demonstration notebook
executes without an error.

In the illustrative 240-day example:

| Strategy | First progression time | Final resistant fraction | Tumor-burden AUC | Administered drug |
|---|---:|---:|---:|---:|
| No treatment | Day 124 | 0.6% | 154.4 | 0.0 |
| Continuous | Not reached | 1.9% | 112.9 | 4.8 |
| Periodic, dose matched | Day 209 | 1.8% | 115.6 | 4.8 |
| Adaptive, approximately dose matched | Not reached | 1.8% | 117.3 | 4.8 |

These numbers come from hypothetical parameters and should not be interpreted
as estimates of patient response. Their purpose is to show which outputs the
framework produces and how equal exposure can still produce different scheduling
effects.

The exact adaptive input rate and dose-matching residual are printed by the
notebook. If the grid does not place the exact target sufficiently close, results
should not be described as perfectly dose matched.

## Limitations

The baseline model intentionally omits much biological complexity:

- tissue spatial structure and metastasis;
- immune and stromal interactions;
- realistic pharmacokinetics beyond one drug compartment;
- drug toxicity and adherence;
- oxygen, nutrient, and microenvironment gradients;
- angiogenesis;
- multiple resistant clones and simultaneous drug combinations;
- patient-to-patient biological variability;
- genetic and epigenetic processes as separate mechanisms;
- stochastic extinction and mutation at low cell numbers.

The model assumes homogeneous mixing and well-defined phenotypes. Real tumors
are heterogeneous and may contain reversible resistance states. Therefore:

- fit results may be structurally or practically non-identifiable;
- one treatment schedule should not be generalized to every cancer;
- a good model fit does not establish causality;
- model behavior cannot be used to make patient-specific decisions;
- uncertainty should be reported at every step.

As in all simplified tumor models, biological parameters should be estimated from
validated longitudinal data before they are used as scientific evidence.

## Data for future calibration

No external dataset is bundled or fitted by this project. Potential sources include:

- [Project Data Sphere](https://www.projectdatasphere.org/) for oncology clinical
  trial datasets, subject to access and availability;
- [The Cancer Imaging Archive](https://www.cancerimagingarchive.net/) for serial
  cancer imaging collections;
- [NCI Genomic Data Commons](https://portal.gdc.cancer.gov/) for molecular cancer
  data;
- Supplementary data from published preclinical adaptive-therapy experiments.

Before calibration, the project would need:

- a measurable tumor-burden outcome;
- drug dose and timing;
- drug concentration or an explicit pharmacokinetic model;
- resistant-population measurements or a defensible proxy;
- measurement error and observation timing;
- inclusion and censoring rules;
- patient or subject-level longitudinal data.

## References

The literature list is grouped below by contribution.

### Tumor growth

- Benzekry S, Lamont C, Beheshti A, et al. “Classical Mathematical Models for
  Description and Prediction of Experimental Tumor Growth.” *PLoS Computational
  Biology* 10(8), e1003800 (2014).
  [doi:10.1371/journal.pcbi.1003800](https://doi.org/10.1371/journal.pcbi.1003800)

### Cancer drug resistance

- Holohan C, Van Schaeybroeck S, Longley DB, Johnston PG. “Cancer drug resistance:
  an evolving paradigm.” *Nature Reviews Cancer* 13, 714–726 (2013).
  [doi:10.1038/nrc3599](https://doi.org/10.1038/nrc3599)
- Marusyk A, Polyak K. “Tumor heterogeneity: causes and consequences.”
  *Biochimica et Biophysica Acta* 1805(1), 105–117 (2010).
  [doi:10.1016/j.bbcan.2009.11.002](https://doi.org/10.1016/j.bbcan.2009.11.002)

### Adaptive therapy and evolutionary models

- Gatenby RA, Silva AS, Gillies RJ, Frieden BR. “Adaptive therapy.”
  *Cancer Research* 69(11), 4894–4903 (2009).
  [doi:10.1158/0008-5472.CAN-08-3658](https://doi.org/10.1158/0008-5472.CAN-08-3658)
- Enriquez-Navas PM, Kam Y, Das T, et al. “Exploiting evolutionary principles to
  prolong tumor control in preclinical models of breast cancer.”
  *Science Translational Medicine* 8(327), 327ra24 (2016).
  [doi:10.1126/scitranslmed.aad7842](https://doi.org/10.1126/scitranslmed.aad7842)
- Zhang J, Cunningham JJ, Brown JS, Gatenby RA. “Integrating evolutionary
  dynamics into treatment of metastatic castrate-resistant prostate cancer.”
  *Nature Communications* 8, 1816 (2017).
  [doi:10.1038/s41467-017-01968-5](https://doi.org/10.1038/s41467-017-01968-5)
- West JB, You L, Brown JS, et al. “Towards Multidrug Adaptive Therapy.”
  *Cancer Research* 80(8), 1578–1589 (2020).
  [doi:10.1158/0008-5472.CAN-19-2669](https://doi.org/10.1158/0008-5472.CAN-19-2669)

## Further questions/projects
1. Build a heatmap of adaptive versus periodic tumor-burden AUC across initial
   resistant fraction and fitness cost.
2. Add one new parameter, such as mutation rate or drug clearance.
3. Compare logistic and Gompertz growth under identical schedules.
4. Test whether changing the adaptive threshold changes the result.
5. Check whether sparse total-burden observations can estimate competition and
   resistance parameters.
6. Add a branching-process model only after defining the biological events and
   transition probabilities explicitly.

The goal is not only to produce a plot. The goal is to show a clear prediction,
test it across parameters, and identify assumptions that could change the result.
