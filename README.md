# PC-90320 | Non-Gaussian improvement below the Gaussian zero-rate point

[Paper](proof.pdf) · [Source and references](submission/proof.md) · [Work log](log.md) · [Selected technical events](trace/actions.jsonl)

**Partial solution.** A finite-energy sine modulation of a displaced squeezed-state mixture beats the Gaussian coherent information ceiling throughout 1/√8 < σ² ≤ 1/e. The proof uses a bounded two-band interference measurement, keeps the outside probability and verifies finite energy. The improvement can be very small. No exact intermediate capacity is claimed.

## Reproduction

Use Python 3.12.3 with assertions, NumPy 2.5.5, SciPy 1.18.1 and mpmath 1.3.0:

```sh
OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 python3 -B submission/check.py
```

Compare [output](check_output.txt). Only exact rational bounds are used to certify the numerical inequality (7). Direct wavefunction evaluation and the 180-digit calculation are separate diagnostics.

The [proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/3030) calibration was also run:

```sh
curl -fsSL https://raw.githubusercontent.com/QingyunQian/OpenProblemHunter/439520ec2ebf7bb07d8052cdbc7f79704f131855/proposals/gaussian-random-displacement-capacity/verify.py -o verify.py
OPENBLAS_NUM_THREADS=1 python3 -I -B verify.py
```

See [calibration.txt](calibration.txt). The program has no mode for the continuous non-Gaussian ensemble in Eq. (1). In particular, a small Fock cutoff would not reproduce the stated example.

Rebuild with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal 50% solver contributions: supervision and computational resources. OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, diagnostics and writing. Original text/data CC BY 4.0, code Apache-2.0.
