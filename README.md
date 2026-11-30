# Cyclotomic Observer Suite

Eight reproducible experiments on finite observations in cyclotomic rings. They cover quadratic-phase discrimination, special linear congruence towers, relative norms and Fourier shell ranks, class numbers, golden-map overlaps, modular Gram recovery, Stickelberger indices, and lag acquisition from simulated spectra.

## Run the experiments

Install [uv](https://docs.astral.sh/uv/) and run from the repository root.

```sh
uv run --locked python run_all.py
```

The runner writes eight JSON receipts and regenerates the [results summary](receipts/SUMMARY.md). The [original specification results](receipts/original-specification/SUMMARY.md) record the initial tests and the three predictions that failed.

## Read the research

- [Manuscript draft](MANUSCRIPT.md) develops the first five experiments and their proofs.
- [Seeing What Single Measurements Miss in Post-Quantum Rings](Seeing_What_Single_Measurements_Miss_in_Post-Quantum_Rings.md) introduces the observer experiments.
- [Multi-Copy Phase Linearization, Congruence-Tower Obstructions, and Iwasawa Boundaries](Multi-Copy_Phase_Linearization__Congruence-Tower_Obstructions__and_Iwasawa_Boundaries_in_Power-of-Two_Cyclotomic_Rings.md) gives a longer account.

The parameter-ring calculations concern specified phase ensembles. The spectral acquisition results are finite simulations with explicit access assumptions and resource limits.
