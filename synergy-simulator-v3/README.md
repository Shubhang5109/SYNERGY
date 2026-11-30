# SYNERGY Simulator v3

A static website that runs the SYNERGY model (a stochastic nonlinear dynamical framework for antibiotic–phytochemical interactions) in the browser. The user enters their own strain, antibiotic, plant preparation, interaction and timing values (13 visible inputs, the rest under Advanced) and receives predicted trajectories, interaction readouts, plain-language interpretation, and CSV, DOCX and PDF downloads.

Authors of the model: Shubhang Jha, Rachana Yadav, Sandeep Kumar, Rachit Chaudhary, Deepa Khare (corresponding author).

## Deploy on GitHub Pages
1. Create a repository and upload the contents of this folder (so that `index.html` is in the repository root; keep `.nojekyll`).
2. Open **Settings → Pages**, choose **Deploy from a branch**, select `main` and `/ (root)`, and save.
3. The site is served at `https://<user>.github.io/<repository>/`.

There is no build step, no server and no external request: the DOCX and PDF libraries are included in `vendor/`.

## Run locally
Open `index.html` in a browser, or serve the folder (`python3 -m http.server`) and open `http://localhost:8000`.

## Structure
| Path | Content |
|---|---|
| `index.html` | All pages (About, Simulator, Model, Limitations, Reference) |
| `css/style.css` | Styling |
| `js/engine.js` | Model equations: mean-field ODE (Eq. 3), engagement (Eq. 9), hazard (Eqs. 10–12), K* (Eq. 6), resistance functional (Eqs. 28–29), tau-leaping, consistency checks |
| `js/analysis.js` | Reference calibration, input validation, derived readouts, interpretation text |
| `js/charts.js`, `js/export.js`, `js/app.js` | Graphs, CSV/DOCX/PDF export, interface |
| `vendor/` | docx 8.5.0 and jsPDF 2.5.2 (MIT licensed) |
| `js/fit.js`, `js/estimate.js` | Estimation (least squares, Fisher-information intervals, identifiability), checkerboard screening, design advisor, Estimate and Design tabs |
| `tests/` | Node tests |

## Tests
`npm install` then `npm test` (model engine), `npm run test:fit` (estimation, identifiability and design on synthetic data), `npm run test:docx`, `npm run test:ui` (whole interface in jsdom).

## Workflow
1. **Estimate**: enter basic values and your time-kill counts (and optional checkerboard MICs); potency, efficacy, onset time and half-engagement concentration are estimated with intervals and identifiability checks.
2. **Design**: the model proposes conditions, sampling times and replicates for the next experiment.
3. **Simulator**: trajectories, interpretation and reports for any parameter values, including the estimated ones.

## Inputs (Simulator)
Strain: growth rate, inoculum. Antibiotic: MIC alone, maximal killing rate, dose, half-life. Plant preparation: dose, half-life, concentration for half-maximal engagement. Interaction: potency (fold-reduction of the MIC), efficacy (killing-rate multiplier), onset time. Timing: delay (negative = antibiotic first), read time. The antibiotic half-effect concentration is derived from the entered MIC through Eq. 13.

## Demo values and scope
The values loaded at start are demonstration values reconstructed from the reference simulation figures (K* = 0.6739 /h, kappaA = 1 /h, CA = 2 mg/L, hA = 2, phi = ln 4, theta = 2, tau = 3 h, Ce = 1 mg/L, he = 2, sigma = 0.04 /h, rho = 0.2 /h, zeta = 0, Kc = 1e9 CFU/mL); the **Reference** tab compares them with the figures. They are not fitted to laboratory data; enter your own values. Resistance settings are illustrative. See the **Limitations** tab.
