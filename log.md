# Search and verification log

## Copy search

The master minimizes Ing with joint entropy normalized to one. It identifies original masks under the swaps of A with B and C with D. Auxiliary coordinates stay separate. Summing four relabeled blocks lifts the dual back to arbitrary original laws.

The four-step Chang program from the task gave 19/124. Three projections on the old margin ABCDTUVW (mask 975) gave 127/832. The source and conditioning masks were (1, 838), (4, 963) and (64, 783). Testing larger margins and joint sources removed some optimal extensions without lowering the objective. The useful change was to keep the first new copy in the master so subsequent conditioning sets could include it.

| Search stage | Bound |
|:---|---:|
| Copy A given 838, then project C and T with this copy available | 119/780 |
| Copy A twice, given 838 then 1862, before projecting | 313/2052 |
| Keep both A copies and the C copy given 4035; first separation round | 743/4872 |
| Same master after five rounds | 61/400 |

`scratch/branch.py` extends the ten-variable master on successively larger margins. For each candidate it fixes the old entropy coordinates and minimizes the conditional mutual information required to vanish by independence. A positive minimum yields a violated inequality on the old coordinates. The replay adds one batch at a time. Only the T projection given 7951 on margin 8143 remains in the final support. The full program is in `Proof.md`.

## Exact extraction

At the final point, a second LP fixes the target to 400 Ing + 61 H(ABCD) in symmetry-reduced coordinates. It minimizes the sum of the nonnegative weights on tight Shannon and projected rows, leaving equality weights free. `scratch/exact.py` solves the coefficient equations on the selected support over the rationals, substitutes the projected proof and clears denominators. The four relabelings give 616 terms each and integer coefficients (s, c) = (1600, 244).

The independent expansion gives 61/400. The strict comparisons are 61 × 1212 = 73932 < 74000 = 185 × 400 and 61 × 124 = 7564 < 7600 = 19 × 400.

## Official checker

The focused replay reproduced the submitted bytes. The standard output of `verify.py` was identical under `-B`, `-BO` and `-BOO`.

`submission/certificate.json` is 60,307 bytes. SHA-256: `c3f6d18f0d3cebf988127a242d82c504624e66fbb603d1827a81b4dfd42de657`.

Output from unmodified `tests/run_check.py`:

```text
{"valid": true, "level": "A", "milestone": "L3", "score": 0.1525, "objective": 0.1525, "exact_objective": "61/400", "improves_record": true, "message": "Certified M <= 61/400."}
{"reward": 0.1525, "valid": 1, "milestone": "L3", "score": 0.1525}
```
