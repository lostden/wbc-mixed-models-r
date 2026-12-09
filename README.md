# White blood cell modelling in R

![Synthetic eosinophil contours, with simulated observations and model means](figures/cover.png)

An R research-code portfolio by **Manas Agarwal**, developed through a white-blood-cell
research project with Professor Didier Devaurs using Generation Scotland data.

**Every graph in this public repository uses invented data.** The real observations,
participant exclusions, fitted research objects and unpublished results remain private.
These illustrations demonstrate the methods; they are not Generation Scotland findings.

## What is here

- **Original R analysis code:** the bounded mixed-model search, optimizer checks,
  participant-blocked cross-validation and the eight direct-age model specifications.
- **Rollback sensitivity analysis:** paired exclusion-policy comparisons, mean-curve
  differences, age contrasts, participant bootstrap intervals and prediction metrics.
- **Scientific figures in R:** density contours, repeated observations, fixed-effect means
  and uncertainty intervals. Eosinophils and monocytes use log Y displays, with matched
  female/male ranges for each cell type.
- **A runnable synthetic example:** it calls the original eight-model fitting script,
  rather than replacing the analysis with a mock webpage.

All executable code in this repository is R. There is no JavaScript or TypeScript application.
See [source provenance and release changes](docs/SOURCE_MAP.md) for exactly what was retained.

## Run the public example

From the repository root, with R installed:

```r
install.packages(c("lme4", "MASS"))
```

```sh
Rscript scripts/check_setup.R
Rscript tests/check_code.R
Rscript scripts/run_demo.R
```

The demo generates invented repeat measurements, fits the eight specifications using
`research/Eight_Selected_Lmer_Models.R`, and writes the cover and graphs to `figures/`.
Local data, fitted objects, diagnostics and session information go to a new, Git-ignored
`runs/synthetic-.../` folder. It does not access or refit the private research dataset.

## Explore the graphs

![Eight synthetic contour panels](figures/contour_overview.png)

| Cell | Female | Male |
|---|---|---|
| Eosinophils | [Contour](figures/contour_F_eosi.png) | [Contour](figures/contour_M_eosi.png) |
| Lymphocytes | [Contour](figures/contour_F_lymp.png) | [Contour](figures/contour_M_lymp.png) |
| Monocytes | [Contour](figures/contour_F_mono.png) | [Contour](figures/contour_M_mono.png) |
| Neutrophils | [Contour](figures/contour_F_neut.png) | [Contour](figures/contour_M_neut.png) |

[Eight fitted mean curves with uncertainty](figures/mean_curve_overview.png)

Contours show concentrations of observations; the dark model line estimates a mean.
These need not coincide. Density is estimated per percentage point, with reflection at zero.
Log axes change the display, not the response used for fitting. Only naturally closed
contours above the lowest simulated measurement are displayed, and every simulated
observation remains in the plot. A contour level is a fraction of peak density,
**not** a percentage of observations enclosed, a confidence interval or an outlier rule.

## Model definitions

The age convention is `age = year + (month - 1)/12 - (birth_year + 0.5)`.
Primary predictors are `a = (age - 50)/10` and `b = (birth_year - 1950)/10`.
Responses are cell shares of the four-cell total, multiplied by 100. Models use ML
(`REML = FALSE`), with no logarithmic transformation of the fitted response.

| Sex / cell | ID | Fixed age degree | Random effects | Exact formula |
|---|---|---:|---|---|
| Female eosinophils | M027 | 3 | Correlated intercept and age slope | `eosi_pp ~ a + I(a^2) + I(a^3) + (1 + a \| id)` |
| Female lymphocytes | M035 | 3 | Correlated intercept and age slope | `lymp_pp ~ (a + I(a^2) + I(a^3)) * b + (1 + a \| id)` |
| Female monocytes | M003 | 3 | Intercept only | `mono_pp ~ a + I(a^2) + I(a^3) + (1 \| id)` |
| Female neutrophils | M047 | 3 | Uncorrelated intercept and age slope | `neut_pp ~ (a + I(a^2) + I(a^3)) * b + (1 + a \|\| id)` |
| Male eosinophils | M037 | 1 | Uncorrelated intercept and age slope | `eosi_pp ~ a + (1 + a \|\| id)` |
| Male lymphocytes | M038 | 2 | Uncorrelated intercept and age slope | `lymp_pp ~ a + I(a^2) + (1 + a \|\| id)` |
| Male monocytes | M038 | 2 | Uncorrelated intercept and age slope | `mono_pp ~ a + I(a^2) + (1 + a \|\| id)` |
| Male neutrophils | M038 | 2 | Uncorrelated intercept and age slope | `neut_pp ~ a + I(a^2) + (1 + a \|\| id)` |

[Machine-readable exact calls](research/Eight_Selected_Model_Definitions.csv)

## Research code map

| Location | Purpose |
|---|---|
| `research/Eight_Selected_Lmer_Models.R` | Fit the eight unchanged primary specifications |
| `research/master/expanded_lmer/analysis/` | Primary search, optimizer recovery and internal CV |
| `research/master/expanded_lmer/figures/` | Original model and diagnostic graphics |
| `research/rollback/` | Exclusion sensitivity, paired bootstrap, comparisons and verification |
| `research/visualisation/` | Original density and contour-display workflows |
| `R/`, `scripts/`, `tests/` | Public input adapters, simulation, plotting and checks |

The primary search has 12 fixed patterns × 13 random structures × eight groups.
It is intentionally **not run by the demo**. Large and historical runners require explicit
opt-in. Historical decomposed-age code remains labelled separately and is not a primary
analysis. Research scripts need their authorized inputs and private saved artifacts;
see [running the research code](docs/RESEARCH_WORKFLOW.md).

## Interpretation and project status

This is ongoing methodological work, not a clinical tool or a claim of publication readiness.
Internal post-selection cross-validation is not independent validation. Mean bands are
pointwise and conditional on the model, not individual prediction intervals. Age and
birth-year associations do not establish causal aging effects. Separate fitted shares
are not constrained to sum to 100%, and close model alternatives remain relevant.

The public synthetic example does not establish robustness of the research models.
Actual research findings will only be added after the required review and release clearance.

## Attribution and data access

Research project: Manas Agarwal, with Professor Didier Devaurs. Generation Scotland is
the source resource for the private research, not for the public simulated examples.
This is a personal project repository, not an official Generation Scotland release.

AI tools assisted with coding, debugging, documentation and presentation preparation.
The retained statistical implementation and public scientific graphs are R code; execution
status is documented in [verification](docs/VERIFICATION.md).

Generation Scotland data are controlled-access; this repository grants no access to or
redistribution rights over them. See the [official access guidance](https://genscot.ed.ac.uk/for-researchers/access).
No open-source license for the inherited research code is asserted pending confirmation
of the relevant rights. See [data and release boundaries](docs/DATA_AND_RELEASE.md).
