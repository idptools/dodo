# Building DODO's documentation

The documentation is built with [Sphinx](https://www.sphinx-doc.org/), the
[furo](https://github.com/pradyunsg/furo) theme and
[MyST](https://myst-parser.readthedocs.io/) for the Markdown pages. The API reference is generated
from the docstrings by autosummary, from the list of modules in `api/index.rst`.

Install the package with its `docs` extra, from the top of the repository:

```bash
python -m pip install -e ".[docs]"
```

Then build, with warnings as errors — the same command CI runs:

```bash
python -m sphinx -b html -W docs docs/_build/html
```

Open `docs/_build/html/index.html`. Both `docs/_build/` and the generated `docs/api/generated/`
are git-ignored.

The pages are `index.md`, `algorithm.md`, `guide.md` and `validation.md`, configured by
`conf.py`. Every `python` fence in `guide.md` and `index.md`, and in the top-level `README.md`,
is executed by `tests/unit/test_documentation.py`, so an example that stops working fails the
suite. Shell fences are not executed by anything; run them when you change them.

[Read the Docs](https://readthedocs.org/) builds the same pages from `readthedocs.yml` at the top
of the repository, which installs the package with the `docs` extra and fails on warnings.
