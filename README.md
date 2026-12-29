# Linear-optical Bell measurements and heralded photonic states

**YuYangSun** · Theory manuscripts and reproducibility materials

The Bell analyzers use equiprobable dual-rail inputs, static lossless passive optics, full photon-number resolution and zero-error declarations. Reported analyzer probabilities include all rejected outcomes in the denominator and assume that the specified input is available. The preparation study has a different denominator and allows feedback at the source.

| Paper | Manuscript | What is established or being tested |
|---|---|---|
| 1 · [Zenodo](https://doi.org/10.5281/zenodo.25682751) | [Optimal dual-rail Bell measurements with even numbers of ancillary photons](paper1/main.pdf) | A binary port rule, parity decoding and three passively inequivalent optimal auxiliary states at every even budget of at least four photons. |
| 2 · [Zenodo](https://doi.org/10.5281/zenodo.25682759) | [Mode and circuit costs of optimal linear-optical Bell measurements](paper2/main.pdf) | Minimum two-mode depth at even budgets. At 5/6, 16 modes and 24 gates for a specified three-branch input. With the input rotated at the source, 14 analyzer gates suffice and are necessary. |
| 3 · [Archived working paper](paper3/README.md) | [Heralding photonic qutrit GHZ states by local feed-forward on a ring](paper3/main.pdf) | Four-qutrit preparation from twelve ready single photons. The ideal rate is 4096/14348907 with conditional local interferometers and monitored filters. Optimality refers to the ring and corrections specified in the paper. See [filter monitor inefficiency](paper3/monitor-efficiency.md). |
| 4 · [Zenodo](https://doi.org/10.5281/zenodo.25686117) | [A sharp 75% bound for optical Bell measurements with two independent pairs and matched analyzers](paper4/main.pdf) | A restricted upper bound with an attaining example. Unrelated analyzers and unrestricted rail mixing remain open. |
| 5 · Working paper | [Odd ancillary photon numbers in optical Bell measurements](paper5/main.pdf) | A one-photon upper bound below 0.5872188476, a failure-cost inequality, and [provisional calculations for larger odd budgets](paper5/odd-notes/README.md) in Chinese. The all-odd conjecture remains open. |

These manuscripts have not been peer reviewed. None reports a laboratory realization. All use REVTeX in Physical Review A style. OpenAI Codex assisted with mathematical development, preparation of the manuscripts and verification software. The early literature includes [Grice](https://doi.org/10.1103/PhysRevA.84.042331) and [Olivo and Grosshans](https://doi.org/10.1103/PhysRevA.98.042323). Papers 1 and 2 address the known [photon-number bound](https://doi.org/10.5281/zenodo.22027980) and [even-number construction and equality conditions](https://doi.org/10.5281/zenodo.25481703). Paper 3 compares with [Chin, Ryu and Kim](https://doi.org/10.1103/PhysRevLett.133.253601).

## Reproducing the checks

Use Python 3.10 or newer with assertions enabled. The main check in paper 5 requires NumPy. The other checks use the standard library. From the repository root run

```sh
python -B paper1/verify.py
python -B paper2/verify.py
python -B paper3/verify.py
python -B paper3/tritter.py
python -B paper3/twoport.py
python -B paper3/monitor.py
python -B paper4/verify.py
python -B paper5/verify.py
cd paper5/odd-notes
python -B check_order.py
python -B verify_large.py
```

The last two checks cover scalar inequalities and interval subdivisions. The first of these writes `order.csv` anew. Neither proves the preceding analytical reductions. The one-photon certificate uses the frozen integer data in `paper5/complex_cert.json.gz`. The optical examples and finite checks complement the analytical arguments.

To rebuild a paper, enter its directory and run `pdflatex -halt-on-error main.tex` until the references stabilize, normally three passes. Use a TeX installation with REVTeX 4.2, Latin Modern, microtype, hyperref and booktabs.

## Reuse

The manuscripts of papers 1 and 2 (PDF and manuscript text) are licensed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/) by YuYangSun. The published [Paper 4 PDF](https://doi.org/10.5281/zenodo.25686117) also uses CC BY 4.0. Other files are outside the scope of these grants.
