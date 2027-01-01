# Contributing to OptBench

Questions, bug reports, and requests for a new code or problem go to the GitHub issue tracker at <https://github.com/lode-org/optbench/issues>.
Open an issue before a large change.
Name the problem id and the template id in that issue first.

## Pull requests

Open a pull request against `main` for each change.
Keep one pull request to one purpose.
The repository carries the Massachusetts Institute of Technology (MIT) License in [LICENSE](LICENSE).
Offer a pull request under that same license.

## Checks

The check workflow in `.github/workflows/check.yml` runs on every pull request and on a push to `main` or `develop`.
Run the same commands from a clone before you push.
The stored campaign and asv measurements are in the Hugging Face dataset
[HaoZeke/optbench-results](https://huggingface.co/datasets/HaoZeke/optbench-results).
`uv run optbench results fetch` restores the revision pinned in
`results/store.toml`.

```bash
uv run optbench results fetch
uv run --group eam pytest
uv run optbench check
uv run cog --check --diff docs/source/conf.py optbench/__init__.py pixi.toml
```

From the same clone, the check command scans the docs, the site text, and the board files.
The scan rejects words that the site leaves unused.
`pyproject.toml` records the version.
Refresh the generated copies after a version change.

```bash
uv run cog -r docs/source/conf.py optbench/__init__.py pixi.toml
```

The same workflow builds the site and measures page weight.

```bash
uv run optbench results fetch
pixi run -e docs html
pixi run -e docs sitesize
```

The board plots workflow in `.github/workflows/board-plots.yml` draws the Portable Network Graphics (PNG) and WebP thumbnails and uploads them as `board-plots`.
It runs on a pull request and on a push to `main` or `develop`.

```bash
uv run optbench board render
```

The pages build publishes those thumbnails with the site rather than tracking them in git.
The published paths are under `_static/board/` on <https://lode-org.github.io/optbench/>.

## Docs

Site prose lives in Org under `docs/orgmode`.
`pixi run -e docs rst` exports that Org to reStructuredText under `docs/source`.
`pixi run -e docs html` runs the export before Sphinx.
`uv run python -m optbench.site` writes the rank tables.
Those tables go into `docs/include/` and into `docs/orgmode/generated/`.
The same command also writes `docs/orgmode/codes.org`.
Edit `optbench/site.py` when a table should change.
Leave the generated files untouched.

## Newsfragments

Each pull request adds one short Markdown file under `newsfragments/`.
Name the file by date and topic, for example `newsfragments/20261105-citation.md`.
Say what changed, in a few sentences, for a reader of the site or a user of the `optbench` command.

## Releases

A release has a version number and a signed tag `vX.Y.Z` on `main`.

1. Set `version` in `pyproject.toml`, write the copies with the cog command above and `uv.lock` with `uv lock`.
2. Set `version` and `date-released` in `CITATION.cff`.
3. Move the notes under `newsfragments/` into [CHANGELOG.md](CHANGELOG.md) and delete those files.
4. Wait for the checks on `develop`, move `main` to the same commit and tag it.

## Scores and codes

A new score comes from one `benchmark.dat`.
Produce that file with `uv run optbench run`, the problem id, and the template id, on every start in the problem.
The problem file defines the stop and the geometries.
The template sets only the client.
Read `docs/asv.md` for the steps another code uses to add an asv track.

## Contributing with kitline

A kit is an mbox of the commits plus a bundle of those same commits.

Run `kitline stamp` on the message file, then commit the output it prints.

```bash
kitline stamp -F msg > stamped
git commit -F stamped
```

`kitline stamp -F msg` reads `msg` and prints that message with one `Kitline-Change` trailer.
One commit carries one trailer.

Each review round grades the heads against `main` and reads the trailer.

```bash
kitline triage . --trunk main --out plan.org
kitline track
```

`kitline triage . --trunk main --out plan.org` writes `plan.org` from the checkout.
`DROP` is already upstream.
`STACKS` groups the heads that remain.
`ORDER` lists a parent before its child.
`kitline track` prints the `Kitline-Change` id on `HEAD`.
A revision argument names the commit to read.

A new optimizer row starts from a pin in `codes/registry.toml` and a template under `templates/`.
`optbench/campaign.py` loads `templates/<id>.toml`.
The template needs `id` and `engine`.
`run` follows `engine` to a runner in that module, or to `optbench.engines.find` for a module in `optbench/engines`.
The problem file under `problems/` states the stop and the geometries.
The template states the client.
A module in `optbench/engines` exposes `ENGINE`, `available`, and `run`.
`optbench/engines/__init__.py` imports those modules and registers them in `_MODULES` and `ENGINES`.
The pin is a separate entry in `codes/registry.toml`.
The template is a separate file under `templates/`.
`uv run optbench run PROBLEM TEMPLATE` writes `./benchmark.dat` on every start in the problem.
`uv run optbench run PROBLEM TEMPLATE --output results/campaign/NAME.dat` writes that file under `results/campaign/`.
`optbench/board.py` reads the files in `results/campaign` and the tracks in `results/asv`.
`uv run python -m optbench.site` writes the rank tables under `docs/include/` and `docs/orgmode/generated/`.
`uv run optbench check` compares those tables with the board.
It fails when the template `code` and `commit` name no pin in `codes/registry.toml`.
`docs/asv.md` lists the steps that add an asv track for the pin.
`uv run optbench board` writes the ranked table.
A ranked row is one code, one version, and one method or preset. Adjusted settings stay on the ranked table.
A row with fewer starts than the problem's full set stays off the ranked table.
`docs/design/par2.md` defines `tuning`. Adjusted settings stay on the ranked table.
