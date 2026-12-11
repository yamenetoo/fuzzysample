<p align="center"><img src="logo/icon.svg" alt="fuzzysample logo" width="120"></p>

# fuzzysample documentation

`fuzzysample` simulates samples of fuzzy numbers whose randomness is tied to a given probability distribution in an exact and verifiable way, and provides the arithmetic, distances and statistical methods needed to analyse them.

| Page | Contents |
|---|---|
| [User guide](user-guide.md) | Concepts, the generators, specifying spreads and shapes, working with samples, epistemic inference |
| [Distances](distances.md) | Crisp, signed and fuzzy-valued distances, with guidance on choosing one |
| [Fuzzy regression](regression.md) | Possibilistic, least-squares and quantile regression with a fuzzy response |
| [Ranking](ranking.md) | Ranking indices, sorting and possibility degrees |
| [Intuitionistic fuzzy numbers](ifn.md) | Membership and non-membership, random IFNs, arithmetic, Li's ranking, distances |
| [Interval-valued fuzzy numbers](ivfn.md) | IVFN containers, generation, arithmetic, distances and statistics |
| [Theory](theory.md) | Statements and proofs of the results the generators rely on |
| [API reference](api.md) | Signatures and docstrings of every public function and class |
| [References](references.md) | Bibliography cited throughout the code and documentation, and related software |
| [Changelog](changelog.md) | Release notes |

## Design principles

1. **Ground truth by construction.** Every generator states which quantity follows the target distribution, and that statement holds exactly; `ks_check` and the [theory](theory.md) make it verifiable.
2. **Vectorised containers.** A sample of *n* fuzzy numbers is a handful of NumPy arrays, so operations scale to millions of numbers.
3. **Traceable methods.** Each function cites the work it implements, by key, in its docstring; the [references](references.md) give the full entries.
4. **Tested claims.** Every result in the theory note has a numerical test in `tests/`.

## Building the API reference

`docs/api.md` is generated from the docstrings:

```bash
python tools/gen_api.py
```

---

[Documentation home](index.md) · [User guide](user-guide.md) · [Distances](distances.md) · [Interval-valued fuzzy numbers](ivfn.md) · [Theory](theory.md) · [API reference](api.md) · [References](references.md)
