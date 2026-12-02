# Contributing

## Setup

You need an NVIDIA GPU with CUDA 12.

```
python -m venv .venv
.venv/Scripts/activate        # Linux/macOS: source .venv/bin/activate
pip install -e .              # or: pip install -r requirements.txt
```

## Before you commit

Run the verification suite and make sure everything passes:

```
python main.py --test all
```

It runs 56 tests (about 60-75 minutes on a Quadro P1000); [docs/verification.md](docs/verification.md) lists
what each one checks. While working on one module, run its test alone, e.g. `python main.py --test multigroup`.
Changes to the solver should keep the energy conservation error at round-off (around 1e-13) and div B at
round-off with constrained transport.

## Documentation

The README is the front page; the details live in `docs/`, one page per topic. When you add or change a module,
update its page and add its test to `docs/verification.md`. Write formulas as GitHub math (`$...$` inline,
` ```math ` blocks for displayed equations) and check the page renders on GitHub.

## Results and data

- Saved sweep results live in `experiments/data/`; the paper figures are generated from them
  (`python paper/make_figures.py`).
- Large regenerated output (VTK frames, `frames.npz`, `rmi_output_gpu/`) is not tracked; see `.gitignore`.
- If a change alters results, rerun the affected sweep and commit the new data with the code that produced it.
