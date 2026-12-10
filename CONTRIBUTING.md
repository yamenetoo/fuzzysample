# Contributing to fuzzysample

Thank you for considering a contribution. Bug reports, new methods, documentation
improvements and additional tests are all welcome.

## Reporting a problem

Open an [issue](https://github.com/yamenetoo/fuzzysample/issues) and include

- the `fuzzysample`, NumPy, SciPy and Python versions (`fuzzysample.__version__`);
- a minimal script that reproduces the problem, with a fixed `seed`;
- the expected and the observed result.

## Development setup

```bash
git clone https://github.com/yamenetoo/fuzzysample
cd fuzzysample
pip install -e ".[all]"
pytest
```

## Guidelines for pull requests

1. **One topic per pull request.** Open an issue first for larger changes.
2. **Tests.** Every new function needs tests in `tests/`. A method that comes with a
   theoretical guarantee needs a test that checks the guarantee numerically.
3. **Vectorisation.** Functions act element-wise on whole samples. Avoid Python loops over
   the numbers of a sample.
4. **Documentation.** Write a docstring stating the definition that is implemented. Cite
   its source by key (`[Author2020]`) and add the full entry to
   `src/fuzzysample/references.py`. Then regenerate the API reference with
   `python tools/gen_api.py`.
5. **Changelog.** Add a line to `CHANGELOG.md` under the next version.

By contributing you agree that your work is released under the MIT License of the project.
