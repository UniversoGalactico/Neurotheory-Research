# NeuroTheory: memory in linear decay models

NT-001 compares a weighted mixture of parallel linear decay processes with a single decay matched for stationary output variance. In the documented white-input model, the mixture trades some short-lag recall for stronger long-lag recall without increasing total squared correlation. This is a synthetic mathematical example, not validation of a model of human or biological memory.

- [Model, assumptions, and derivation](research/NT-001/theory.md)
- [Reading list and leads for future validation](research/NT-001/literature.md)

## Reproduce the example

Tested with Python 3.12.16. These commands use only the standard library; no external datasets, accounts, or downloads are needed. Run from the top-level project directory:

```sh
python3 -m unittest discover -s tests -v
python3 research/NT-001/experiment.py
python3 research/NT-001/dual.py
```

The tests cover the baseline, scaling/optimal delay examples, innovation and weighted variants. The first script produces JSON with model predictions and a seeded simulation. In the tested snapshot, the first predicted crossing was at lag 4 for the documented example. The last script reports numerical bounds and the gap for one fixed model case.

## What this does not establish

The comparison depends on the specified assumptions, metrics, and matched baseline in the model note. It is not a universal claim that delays improve memory. Simulation supports a numerical check under the selected parameters; it is not a proof. The included bound calculation is scoped to its specified case, not a general validation of the other research branches. This snapshot contains no external biological datasets or results, and no claim of literature priority or novelty has been independently verified.

## License and authorship

The original software and documentation are provided under the [MIT License](LICENSE). See [authorship and scope](AUTHORSHIP.md) for the disclosure about ChatGPT and the maintainer's review.
