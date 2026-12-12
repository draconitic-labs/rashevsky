# Rashevsky

[![CI](https://github.com/draconitic-labs/rashevsky/actions/workflows/ci.yml/badge.svg)](https://github.com/draconitic-labs/rashevsky/actions/workflows/ci.yml)
[![Release](https://img.shields.io/github/v/release/draconitic-labs/rashevsky)](https://github.com/draconitic-labs/rashevsky/releases/latest)
[![License: MIT](https://img.shields.io/badge/license-MIT-blue)](LICENSE)
[![Live demo](https://img.shields.io/badge/demo-live-ff1745)](https://draconitic-labs.github.io/rashevsky/)

Rashevsky reads SBML models of metabolism. Its Rust engine supports both constraint-based and kinetic models. Use it from the desktop, command line, Python or Rust.

[Open the browser demo](https://draconitic-labs.github.io/rashevsky/) to explore the bundled iCH360 map. The calculation runs in the page.

![The flux map of the iCH360 model of E. coli, drawn by the desktop workbench](docs/screenshots/map.png)

The project takes its name from Nicolas Rashevsky (1899–1972), founder of mathematical biophysics.

## Install

[Download a Linux package](https://github.com/draconitic-labs/rashevsky/releases/latest) for the desktop (RPM or DEB), the command-line binary or a Python wheel. Linux is the only platform built and tested so far. The packages use system libraries. An AppImage would bundle about 190 of them.

For a source build, start in the repository root with Rust, CMake, a C++ compiler and libclang. The build compiles HiGHS locally.

### Desktop

The window needs WebKitGTK 4.1 at runtime. Its development files are optional. On Fedora, use the following commands.

```
sudo dnf install webkit2gtk4.1 cmake clang-libs   # or the equivalents for your system
desktop/scripts/install.sh
```

The installer adds **Rashevsky** to the applications menu and desktop. Drop an SBML file on the icon to open it. Right-click for shortcuts to the built-in views and validation results.

### Command line

```
cargo install --path crates/rashevsky-cli
```

### Python

Activate a virtual environment with Python 3.9 or later.

```
pip install maturin && maturin develop --release
```

## Supported models and files

**Constraint-based models** support flux balance analysis, parsimonious FBA, flux variability, loopless FBA and CycleFreeFlux, MOMA and ROOM, single and double gene or reaction deletions, synthetic lethal pairs, production envelopes, minimal media, dynamic FBA, flux sampling (CHRR, OptGP) with convergence diagnostics, thermodynamics-based flux analysis, enzyme constraints in the style of GECKO, and metabolic task checks in the format of RAVEN and Human-GEM.

**Kinetic models** use SBML core Levels 2 and 3, including rules, events, delays, conversion factors and `rateOf`. Rodas4 and variable-order BDF use analytic Jacobians for stiff integration. The engine also covers steady states with moiety conservation, metabolic control analysis, local and global sensitivity, parameter estimation with profile likelihood and stochastic simulation (Gillespie and tau-leaping).

**File formats** include SBML Level 3 with FBC and groups (read and write), Escher maps and flux data. Flux overlays work with the metabolism map at [biochemistry.draconitic.com](https://biochemistry.draconitic.com).

## Desktop workbench

| | |
| --- | --- |
| ![Deleting a reaction reroutes flux](docs/screenshots/knockout.png) | ![Knockout screen](docs/screenshots/screen.png) |
| ![Control coefficients of yeast glycolysis](docs/screenshots/control.png) | ![Human-GEM on the human metabolism atlas](docs/screenshots/atlas.png) |

Use `1` to `8` to switch workspaces, `/` to search and `0` to fit the map. `Esc` closes the panel. `k` deletes the selection. Double-clicking a reaction deletes it too.

## Use

### Command line

Analysis commands print JSON. Pass `--out` to write the result to a file.

```
rashevsky fba models/ich360/iCH360.xml.gz
rashevsky fba model.xml --ko-gene b4025 --bound EX_o2_e=0:1000
rashevsky fva iML1515.xml.gz --fraction 0.9
rashevsky deletion iML1515.xml.gz --kind gene --order 1
rashevsky envelope model.xml --control EX_o2_e --target EX_ac_e
rashevsky sample model.xml --method chrr --fraction 0.9
rashevsky tasks Human-GEM.xml metabolicTasks_Essential.txt
rashevsky simulate models/teusink/BIOMD0000000064.xml --end 20 --method bdf
rashevsky mca models/teusink/BIOMD0000000064.xml
rashevsky sobol models/teusink/BIOMD0000000064.xml --range KmPFKF6P=0.05:0.2:log --range gR=2:10 --output GLK
rashevsky fit model.xml --start k1=0.5 --data measured.csv --profile k1
rashevsky --help
```

### Python

```python
import rashevsky as rv

model = rv.read_sbml("models/ich360/iCH360.xml.gz")
model.fba()["objective"]                                  # 0.8656
model.fba(knockout_genes=["b4025"])["objective"]          # 0.8632
model.fva(fraction=0.9, reactions=["PFK"])                # {"PFK": (low, high)}
model.single_gene_deletion()                              # {gene: growth}

glycolysis = rv.KineticModel.read_sbml("models/teusink/BIOMD0000000064.xml")
glycolysis.simulate(end=20, method="bdf", symbols=["G6P", "ATP"])
glycolysis.mca()["flux_control"]
glycolysis.local_sensitivity(["gR"])["flux"]
glycolysis.sobol([{"name": "gR", "low": 2, "high": 10}], "vGLK", samples=512)["total"]
```

[notebooks/knockout_screen.ipynb](notebooks/knockout_screen.ipynb) ranks every single and double deletion for succinate production.

### Rust

```rust
use rashevsky::{Model, cb};

let model = Model::read_sbml("models/ich360/iCH360.xml.gz")?;
let growth = cb::fba(&model)?.objective;
```

## Validation

The [validation report](docs/VALIDATION.md) compares published results and independent tools on the same inputs. It includes the commands behind each result.

| Check | Reference | Result |
| --- | --- | --- |
| Bundled iCH360 | COBRApy on 15 analyses, among them all 63,190 gene pairs | all within tolerance, growth 0.865627 |
| `e_coli_core` growth | 0.8739 1/h, BiGG and COBRApy | 0.873922, equal to COBRApy within 1e-11 |
| Flux variability | COBRApy, tolerance 1e-6 on `e_coli_core`, 1e-5 on iML1515 | largest difference 4e-12 and 1.8e-6 |
| iML1515 gene essentiality | Keio screens, Monk et al. 2017 (93.4 %) | 93.48 % of 23,617 phenotypes. One row differs from the paper, traced to the model file |
| Human-GEM | 57 essential tasks, Robinson et al. 2020 | 57 of 57, same verdicts as RAVEN |
| Recon3D | COBRApy | same objective within 1e-15, all 2,248 gene deletions within 5e-14 relative |
| Enzyme constraints | Published `eciML1515`, 7 conditions | within 2e-14 of an optimum certified by a dual bound |
| Yeast glycolysis | Teusink et al. 2000, libRoadRunner | same steady state within 1e-14 |
| Control coefficients | COPASI | largest difference 4e-7 for flux, 2e-6 for concentration |
| Control theorems | exact | hold to 6e-12 on five published models |
| SBML semantic suite | SBML Test Suite 3.5.0 | 1,700 of 1,700 applicable cases, with either integrator, and after writing and re-reading each model |
| Stochastic suite | DSMTS | all 39 cases. Case 00003 is decided by its exact law, because its kurtosis of 96 makes the suite's variance test depend on the random stream |

## Known limits

**Model coverage**

- Rashevsky refuses required SBML packages it cannot interpret, including `comp` and `distrib` when in use. Flux analyses reject FBC version 3 user constraints and quadratic objectives.
- Community models, ME-models and 13C flux analysis fall outside the supported scope.
- The thermodynamic energy export in `scripts/export_thermo.py` covers only iCH360 (186 reactions).
- The source for Table 4 of Teusink et al. 2000 was the BioModels curators' notes. The publisher's site returned HTTP 403.

**Numerical results**

- Tau-leaping is first-order. A low-copy species with fast turnover beside a large population can stay biased at any `epsilon`. In the test case the true mean is 1, compared with 1.45 here and 1.81 in GillesPy2. The direct method gives the correct result.
- A non-affine time trigger can be missed if its window is narrower than the finest grid. State-driven windows shorter than a sixteenth of a step can also be missed.
- Stochastic models with rate rules are approximate. The engine rejects rates that vary continuously with time.
- `fit` searches locally. A profile reports any lower point it finds and stops there.
- The browser's dense simplex can overshoot a row when a rate falls below its 1e-8 pivot tolerance. If the dual bound is inconclusive, the demo reports `Unknown`. The default HiGHS solver resolves this case.
- The desktop's default sampling run (seed 1) shows one red tile. The largest Geweke z is 5.3 against a limit of 5. It affects one of four chains for `EAR120x` and `EAR120y`, both skewed near zero. Other series stay under 3.2. R-hat is 1.004 and five other seeds give 2.8 to 3.8.

## Repository

| Path | Contents |
| --- | --- |
| `crates/rashevsky` | The engine |
| `crates/rashevsky-cli` | The `rashevsky` command |
| `crates/rashevsky-py` | Python bindings |
| `crates/rashevsky-wasm`, [`web/`](web/README.md) | The WebAssembly demo |
| `desktop/` | The desktop workbench, a [wisp](https://github.com/draconitic-labs/wisp) window around WebKitGTK |
| `models/` | Bundled models |
| `licenses/`, `THIRD-PARTY-NOTICES.md` | Licences for linked software |
| `validation/` | Scripts that compare the engine with its references, and their results |
| [`docs/MODEL.md`](docs/MODEL.md) | Every equation and method, with references |
| [`docs/VALIDATION.md`](docs/VALIDATION.md) | Every validation number, with its command |

## Methods and data

Cite the method papers listed in [the model reference](docs/MODEL.md) and the models you use, whether bundled or downloaded.

The engine uses the [MIT licence](LICENSE). The authors of iCH360 also release their model under MIT. The model draws reactions from iML1515, which BiGG Models distributes for educational, research and non-profit use. Commercial use of iCH360 remains an open question. Read the [data notes](docs/DATA.md#ich360-and-bigg) before redistributing it.

BiGG's terms apply directly to downloads such as `e_coli_core` and iML1515. See [third-party notices](THIRD-PARTY-NOTICES.md) for linked software.
