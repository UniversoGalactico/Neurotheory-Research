# Neurotheory: delayed-copy memory

This research prototype explores memory in small, idealized dynamical systems. NT-001 asks whether coupling a memory trace to a delayed copy can change how well it recovers previous inputs in a linear stochastic model. This release contains a small synthetic reproduction, not a biological model validation.

- [Model, assumptions, and derivation](research/NT-001/theory.md)
- [Reading list and leads for future validation](research/NT-001/literature.md)

## Reproduce the example

Tested with Python 3.12.16. These commands use only the standard library; no external datasets, accounts, or downloads are needed. Run from the top-level project directory:

```sh
python3 -m unittest discover -s tests -v
python3 research/NT-001/experiment.py > experiment-output.json
python3 research/NT-001/dual.py
```

The tests cover the baseline, scaling/optimal delay examples, innovation and weighted variants. The first script produces JSON with model predictions and a seeded simulation. In the tested snapshot, the first predicted crossing was at lag 4 for the documented example. The last script reports numerical bounds and the gap for one fixed model case.

## What this does not establish

The comparison depends on the specified assumptions, metrics, and matched baseline in the model note. It is not a universal claim that delays improve memory. Simulation supports a numerical check under the selected parameters; it is not a proof. The included bound calculation is scoped to its specified case, not a general validation of the other research branches. This snapshot contains no external biological datasets or results, and no claim of literature priority or novelty has been independently verified.

## License and authorship

The original software and documentation are provided under the [MIT License](LICENSE). See [authorship and scope](AUTHORSHIP.md) for the disclosure about ChatGPT and the maintainer's review.
