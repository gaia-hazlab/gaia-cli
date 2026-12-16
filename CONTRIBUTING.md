# Contributing to gaia-cli

Thanks for helping! Report bugs, request datasets or ask questions in a [GitHub issue](https://github.com/gaia-hazlab/gaia-cli/issues); check existing issues first.

Pull requests are welcome. Keep each one small and focused on one change, and reference any related issue in its description (e.g. "Closes #123").

## Setup

The environment is managed with [pixi](https://pixi.sh):

```bash
git clone https://github.com/YOURACCOUNT/gaia-cli.git   # your fork
cd gaia-cli
git remote add upstream https://github.com/gaia-hazlab/gaia-cli.git
pixi install
pixi run gaia --help
```

Add dependencies with `pixi add <package>` and commit both `pyproject.toml` and `pixi.lock`.

Some datasets need tokens in the environment (`SYNOPTIC_TOKEN`, `ARRAYLAKE_TOKEN`, `EARTHDATA_TOKEN`); writing to object storage needs S3 credentials. See [dev/README.md](dev/README.md).

## Before you open a pull request

CI runs these, so run them locally first:

```bash
pixi run lint         # ruff on src/ and tests/, mdformat on Markdown
pixi run typecheck    # ty
pixi run coverage     # tests; fails below 90% line coverage
pixi run strip-notebooks  # if you changed examples/*.ipynb: commit them without outputs
```

Other tasks:

```bash
pixi run test-online  # network smoke tests (tokens enable more of them)
pixi run docs         # preview the user docs at http://localhost:3000, running the notebooks
pixi task list        # every task
```

CI also builds the docs, running the example notebooks; see "Example notebooks" in [dev/README.md](dev/README.md) for how that works and the tokens it needs.

## Code style

- [ruff](https://docs.astral.sh/ruff/) lints and formats the code (`pixi run lint`).
- [mdformat](https://mdformat.readthedocs.io) formats Markdown with one paragraph per line, so a diff shows the paragraph that changed. Don't wrap lines by hand.
- Prefer xarray operations (`sel`, `where`, `groupby` with grouper objects such as `BinGrouper`, `resample`, broadcasting over named dims) to converting to NumPy arrays with `.values` and indexing by hand, in code and notebooks alike.
- Staged data uses SI units: convert imperial sources at load time, and name depths in centimetres (`soil_moisture_51cm`).

## Where things go

- Code: `src/gaia_cli/`, one module per data source in `datasets/`. Adding a dataset: follow [dev/adding-a-dataset.md](dev/adding-a-dataset.md).
- Tests: `tests/`. Tests that need the network are marked `@pytest.mark.online`.
- User docs: `docs/` (MyST, published to GitHub Pages from `main`). Keep them concise.
- Developer notes (design, roadmap, per-dataset details): [dev/](dev/README.md).
- Scratch outputs: `s3://gaia-scratch/` on Kopah, not `s3://gaia/scratch/`.

## Using AI tools

If you use AI coding assistants, [AGENTS.md](AGENTS.md) gives them project-specific instructions (`CLAUDE.md` includes it and this guide). You are responsible for reviewing, running and understanding any code you submit.
