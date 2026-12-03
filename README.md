# Efficient Replicable Prediction with Expert Advice

Author: Xiang Li (Hanyang University ERICA)

This repository holds the preprint, the LaTeX source and the numerical check scripts for the paper. The paper studies prediction with expert advice when two runs of the learner share a random tape and must choose the same expert on every round with high probability.

## Contents

| Path | What it is |
| --- | --- |
| `paper/Paper-1_Efficient_Replicable_Prediction_with_Expert_Advice.pdf` | The paper (46 pages: main text, references, appendices with all proofs). |
| `latex/` | LaTeX source. Entry point `main.tex`. Includes the COLT 2026 class files, the vector figure `two_expert_rates.pdf` and the `algorithmic` style file needed to compile. |
| `code/check_constants.py` | Checks six explicit constants stated in the proofs (failure budget, a dyadic integral inequality, the `T >= 278` threshold, and constants of the two-expert MIX and dartboard proofs), using mpmath at 50 digits. |
| `code/check_main_theorem.py` | Numerical checks related to the main-theorem proof: displayed bounds and intermediate arithmetic, the parameter relations on a grid of `(n, T, rho)`, and the deterministic lemmas on concrete cost sequences. |
| `LICENSE` | MIT license for the code. |
| `LICENSE-CC-BY-4.0.txt` | CC BY 4.0 license for the paper. |

The paper has no empirical experiments; it is a theory paper. The scripts in `code/` verify arithmetic and inequalities used in the proofs. They are checks, not proofs.

## How to run

Check scripts (Python 3.9 or later):

```sh
python3 -m venv .venv && . .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 code/check_constants.py
python3 code/check_main_theorem.py
```

Each script prints `PASSED <k> checks` and exits with an error if a check fails. Do not run them with `python3 -O`; they refuse to start in that mode. `check_main_theorem.py` may print a harmless NumPy overflow warning for a large exponent that is clipped by `min(1, .)`.

Rebuild the PDF with [Tectonic](https://tectonic-typesetting.github.io/):

```sh
cd latex
tectonic -X compile main.tex
```

## License

Code (`code/`): MIT, see `LICENSE`. Paper (PDF and text of the sources): CC BY 4.0, see `LICENSE-CC-BY-4.0.txt`. The style files in `latex/` (`jmlr.cls`, `colt2026.cls`, `jmlrutils.sty`, `algorithmic.sty`) come from their original authors and keep their own licenses.

## Citation

The preprint is archived on Zenodo: DOI [10.5281/zenodo.24769538](https://doi.org/10.5281/zenodo.24769538).

```bibtex
@misc{li2026replicable,
  author = {Li, Xiang},
  title  = {Efficient Replicable Prediction with Expert Advice},
  year   = {2026},
  doi    = {10.5281/zenodo.24769538},
  note   = {Preprint, Zenodo}
}
```
