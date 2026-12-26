# SCXRD Flow

[简体中文](README.zh-CN.md) · [Run guide](docs/run.md) · [Generated data](examples/README.md) · [Stable wheel v0.2.0](https://github.com/Auseam/scxrd-flow/releases/tag/v0.2.0)

Local, reviewable processing from diffraction frames to a set of refinement trials. Use a separately installed APEX environment for indexing, SAINT integration and SADABS scaling. Continue with SHELXT, SHELXL and an analysis of the indices shared by the fits. Already have a reflection table? Start at HKLF 4.

**Validation scope.** The APEX interface imports were checked locally. The frame-to-table path was exercised with simulated interfaces. End-to-end detector-frame processing with native SAINT and SADABS remains unverified. The generated HKL example was run through native SHELXT and SHELXL, including a baseline and four trial refinements. This is a software check with invented observations. No physical structure has been validated.

## 14-stage post-fit review

The [review guide](docs/robustness.md) covers scan health, model refits, influential observations and sensitivity to analysis choices. Eleven core stages and three optional checks produce an evidence report for human review. Run this example from a source checkout with Python 3.11 or later.

```shell
python -m pip install ".[review]"
```

From a private working directory outside the checkout, run the example.

```shell
python -m scxrd_flow suite review-example --demo
python -m scxrd_flow suite review-example --verify
```

Open `review-example/channels/review.md` to compare observed and predicted means, differences and ratios. The CSV files retain the original groups and their uncertainties. Each SVG shows one branch on its own support or on exactly the same groups as every other branch. Verification rebuilds the evidence from the supplied input.

The [experimental spot screen](docs/screen.md) looks for repeatable offsets across scans. To try it with generated data, run `python -m scxrd_flow screen spot-example --demo`. These additions are on `main` (0.3.0.dev0). Use the [previous guide](https://github.com/Auseam/scxrd-flow/blob/v0.2.0/docs/robustness.md) and v0.2.0 software to check older review folders. Keep all run folders private.

## Try the stable workflow without instrument software

Download the [Python wheel](https://github.com/Auseam/scxrd-flow/releases/download/v0.2.0/scxrd_flow-0.2.0-py3-none-any.whl) into the current directory. Use Python 3.11+ in an environment of your choice.

```shell
python -m pip install --no-index ./scxrd_flow-0.2.0-py3-none-any.whl
python -m scxrd_flow demo walkthrough
python -m scxrd_flow status walkthrough/run
```

Open `walkthrough/run/analyse-0001/review.md` locally. The report and receipt identify a simulation. The demo uses placeholders and launches no external programs. Its frame files are not detector images. For a native test, use the [generated observation example](examples/README.md).

## What happens in a run

| Stage | Evidence to review |
| --- | --- |
| `start` | Input copies, frozen plan, frame inventory and content digests |
| `integrate` | Index selected frames or use a same-acquisition P4P, then check scan coverage, per-scan INI resolution, RAW files, global log and output P4P |
| `scale` | Run SADABS with a user-supplied point group. Request unmerged output, compare index and batch counts against RAW, retain ABS and scaling diagnostics |
| `solve` | Optional SHELXT solutions, each kept with its own reflection file |
| `refine` | Explicit solution choice or supplied model, then SHELXL baseline, listing, final parameters and LIST 4 FCF |
| `stress` | Separate SHELXL fits with user-specified weights, extinction, resolution limits or cycle counts |
| `analyse` | R1, wR2, goodness of fit, residual extrema when available, shared indices, paired residuals and optional checkCIF text summary |

Each native step is requested by name. A failed attempt retains its directory. `status` checks the completed steps before continuation. The last state is `human_review`. The workflow never selects a structure by the lowest residual.

### Scope and privacy

- Bring your own authorized installation. The [run guide](docs/run.md) covers setup, limitations and troubleshooting. This project ships no commercial software, credentials, activation information or measurement data.
- Use a private work area outside your source checkout. Runtime directories contain input copies, structure files, native logs, metadata and possibly local paths. Treat the entire directory as confidential. Never attach it to an issue.
- The bridge calls local Python interfaces, including version-sensitive integration hooks. Inspect the local runtime and outputs before scientific use. Coverage counts do not prove that a correction or a model is appropriate.
- Supply your own reviewed instruction file and explicit settings. The tool does not infer chemistry, assign a final space group, remove observations to improve agreement or submit anything to checkCIF.

## Development

The orchestration package uses Python's standard library. Install tests from a source checkout with `python -m pip install ".[test]"` and run `python -m pytest -q`. Native programs are separate. The example reflection generator uses Gemmi and NumPy. The review extra uses NumPy and SciPy.

[Source](src/scxrd_flow/) · [Tests](tests/) · [External programs and attribution](NOTICE.md) · [MIT](LICENSE-MIT) or [Apache-2.0](LICENSE-APACHE)
