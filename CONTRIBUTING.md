# Contributing

Questions, ideas and reports of problems are welcome as [issues](https://github.com/PyGnssLab/pygnsslab/issues). For a problem
please add the command, the output, and if possible the observation file.

## Working on the code

```bash
git clone https://github.com/PyGnssLab/pygnsslab.git
cd pygnsslab
pip install -e ".[dev]"
pytest                               # no network needed
python docs/check_guide.py           # runs the examples of the user guide (downloads data)
pip install -r docs/requirements.txt && sphinx-build -W -b dirhtml docs docs/_build/html      # the documentation as on the website
python theory/check_examples.py      # runs the examples of the theory book
```

## Where a new model, format or method is connected

`src/pygnsslab/extensions.py` has one list for every kind of exchangeable part: geoid models, projections, frames, file formats, archives,
troposphere and ionosphere models, corrections, weights, cycle slip detectors, integer search, network methods, noise models, engines
and more. To add one to the library:

1. Write the function or class in the module where it belongs, with the interface that is stated in the list (`pygnsslab extensions` prints
   them, [docs/extending.md](docs/extending.md) has an example of each).
2. Add one line, `"name": ("module:function", "description")`. Settings, command line, listings and error messages follow from it.
3. `tests/test_extensions.py` checks the entry against its interface by itself.

The engines are not touched. If a method does not fit into any list, add the list: a new `Registry` in `extensions.py`, and
`extensions.<kind>.resolve(value)` where the method is called, instead of an `if` on the name. Something that only you need is a plugin
and does not have to be part of pygnsslab at all.

## What belongs to a new method

The software, its documentation, the theory book and the website say the same thing. A method, model or format is finished when all
of them are up to date:

- [ ] **Code** with tests. The results of existing defaults do not change unless that is the purpose of the change and the
      changelog says so.
- [ ] **Validation** against something independent (published coordinates or products, another program, a simulation with known
      truth), as a script in `studies/` that others can repeat. Settings are chosen on some data and confirmed on
      other data. Report what does not work as well.
- [ ] **Sources**: the publication or standard in the docstring of the module and in `docs/references.md`, looked up at its
      publisher. Values from own measurements are marked as such.
- [ ] **Documentation** (`docs/`: guide, features, accuracy, limitations) and **changelog**; the README only for what everybody has to know. The website follows by itself
      when the change is on `main` (`.github/workflows/docs.yml`).
- [ ] **Theory book** (`theory/`): the derivation, an example, an exercise, and the entry under "Where this is used". Statements that are not
      derived or measured need a citation in the text, `(Marini, 1972)`; `python theory/citations.py --write` links it with the bibliography.
- [ ] **Turkish edition of the book** (`theory/tr`): `python theory/translation.py` names the paragraphs whose English text changed; the top of that file says
      how they are translated. The figures of both languages are drawn by the same programs; new labels go to `theory/tr/figures/texts.json`.
- [ ] **Website** ([pygnsslab.github.io](https://github.com/PyGnssLab/pygnsslab.github.io)): the overview, the limits, their Turkish texts
      (`tools/start_tr.json`), and the pages of the theory book (`tools/build_book.mjs`).

## The public interface

[docs/interface.md](docs/interface.md) lists the names that others can rely on. `tests/test_interface.py` fails if a name, an argument or a default value changes. If the change is
intended, `python tests/test_interface.py --write` records it; a name that disappears gets an entry in `src/pygnsslab/_renamed.py` or a decorator from there, and the changelog says so.

## Before a release

- [ ] The version in `pyproject.toml`, `src/pygnsslab/__init__.py` and `CITATION.cff` (there also the date) and the heading in the changelog.
- [ ] The complete test suite, the examples of the guide (`python docs/check_guide.py`) and of the book (`python theory/check_examples.py`) run.
- [ ] The accuracy table is computed again (`studies/accuracy_matrix`, some hours) and compared with the one of the release before
      (`python matrix.py compare`). Every row that changed is explained in the changelog, or the change is a mistake.
- [ ] The numbers in the README, the documentation (`docs/index.md`, `docs/accuracy.md`), the book and the website are those of the new table.

Then publish a release on GitHub with the tag `v` and the version, for example `v0.9.1`. The workflow `publish` builds the package and sends it to PyPI. A version on PyPI cannot be replaced: a mistake needs a new number.

Code, comments and documents are written in English. Numbers have a decimal point.
