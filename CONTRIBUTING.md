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
python theory/check_examples.py      # runs the examples of the theory book
```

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
- [ ] **User guide** (`docs/`), **README** (features, command line, limitations) and **changelog**.
- [ ] **Theory book** (`theory/`): the derivation, an example, an exercise, and the entry under "Where this is used".
- [ ] **Website** ([pygnsslab.github.io](https://github.com/PyGnssLab/pygnsslab.github.io)): the overview, the limits, and the
      pages of the theory book (`tools/build_book.mjs`).

Code, comments and documents are written in English. Numbers have a decimal point.
