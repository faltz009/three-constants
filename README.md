# Three constants from one geometric structure

Walter Henrique Alves da Silva · December 2026

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25427265.svg)](https://doi.org/10.5281/zenodo.25427265)

The fine-structure constant, the proton-to-electron mass ratio and the strength of gravity, from one set of integers.

- **Paper:** [10.5281/zenodo.25427265](https://doi.org/10.5281/zenodo.25427265) · [three-constants.pdf](paper/three-constants.pdf) ([source](paper/three-constants.tex))
- **Lean proofs:** [lean/](lean/) (Lean 4 core, no Mathlib, no `sorry`)
- **Reproduce:** [checks/](checks/) and [results/](results/), walkthrough in [notes/THREE_CONSTANTS.md](notes/THREE_CONSTANTS.md)
- **Original paper, with Sam A. Senchal:** [The Shape of Reality](https://github.com/faltz009/whitepapers/tree/main/The%20Shape%20of%20Reality)

## What the Lean proves

Every integer in the three formulas, derived. Lean 4, zero `sorry`.

| | Theorem |
|---|---|
| Space has three dimensions: n(n−1)(n−2)(n+1) = 24 has the single solution n = 3 | `dim_three_unique_calibration` |
| The trefoil is the one torus knot with an integer inverse Chern–Simons invariant, and that integer is 6 | `trefoil_unique_integer_inv_cs`, `trefoil_inv_cs_eq_six` |
| Three half-turns acting on the eight ways space changes shape give the charges (0,0,0,⅓,⅓,⅓,1,1): total 3, five charged, eight in all | `geometric_spectrum`, `carrier_values` |
| Anomaly cancellation fixes the hypercharges 1/6, −1/2, −2/3, 1/3 | `hypercharges_forced` |
| The 64 input–output maps, weighted at both ends, total 88 | `carrier_trace` |
| The S⁴ shells sum to ζ(5)/30 per reference map, with the remainder bounded | `pure_fifth`, `per_reference_map`, `s4_zetaConf6_error` |
| Trefoil, closure and dimension together force n = 3, five charged directions and pqr = 30 | `calibrated_counts` |

The numerical values with π and e are in [checks/](checks/), the knot invariants in [particle_zoo_snappy_certificates.py](checks/particle_zoo_snappy_certificates.py).

## Run

```sh
cd lean && lake build && cd ..
bash checks/check_three_constants.sh
python3 checks/reproduce.py
```

## Cite

```bibtex
@misc{alvesdasilva_three_constants_2026,
  title  = {Can one geometric structure connect electromagnetism, matter and gravity?},
  author = {Alves da Silva, Walter Henrique},
  year   = {2026},
  doi    = {10.5281/zenodo.25427265}
}
```
