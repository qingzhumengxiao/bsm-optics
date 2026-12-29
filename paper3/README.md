# Heralding photonic qutrit GHZ states by local feed-forward on a ring

**YuYangSun · Paper 3 · Archived working paper**

[Read the paper](main.pdf) · [Download the paper, source and checks](https://github.com/qingzhumengxiao/bsm-optics/raw/main/paper3/Paper3-YuYangSun.zip) · [Read the three-round supplement](three-rounds.md)

The source prepares four photons entangled across three paths per photon. Twelve synchronized single photons enter four three-mode interferometers. Four stations each detect two photons from the tapped light. The eight detections, the conditional optical settings and the vacuum checks at the filter ports together herald the state. The four photons delivered to the next device remain undetected.

The manuscript gives an ideal heralding probability of $4096/14348907$, approximately **0.02855% per trial with all twelve inputs ready**. Its optimality statement is restricted to the ring and output corrections defined in the manuscript. The separately documented three-round protocol allows a station to stop extracting light after its second detection, which changes that restriction.

This is a theoretical working paper without peer review or experimental validation. The quoted probability excludes input preparation, propagation loss and detector imperfections. It describes the source alone. The success probability of a subsequent Bell measurement has a different denominator.

## Files

| File | Contents |
| --- | --- |
| [main.pdf](main.pdf) | Manuscript and appendix |
| [main.tex](main.tex) and [appendix.tex](appendix.tex) | REVTeX sources |
| [verify.py](verify.py), [tritter.py](tritter.py) and [twoport.py](twoport.py) | Checks of the manuscript calculations |
| [monitor-efficiency.md](monitor-efficiency.md) and [monitor.py](monitor.py) | Earlier note isolating missed photons at the filter monitors |
| [three-rounds.md](three-rounds.md) | Supplement on interruptible extraction, with an explicit count table |

The manuscript and the original check files are preserved from [the archived repository revision](https://github.com/qingzhumengxiao/bsm-optics/tree/069c15f0c4f40f4e70593aa914a9cfef86ee4709/paper3). The supplement is separate from that manuscript. The download includes a SHA-256 manifest.

## Reading the checks

Run these commands from the directory containing the paper with Python 3.10 or later and assertions enabled.

```text
python -B verify.py
python -B tritter.py
python -B twoport.py
python -B monitor.py
```

To rebuild the paper, run `pdflatex -halt-on-error main.tex` until cross-references stabilize. The project uses REVTeX 4.2. The manuscript and repository document the role of AI assistance.
