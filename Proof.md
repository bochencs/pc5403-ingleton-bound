# An eight-step copy bound for normalized Ingleton violation

**Theorem.** For any jointly distributed finite-valued random variables A, B, C and D,

```math
400\ \mathrm{Ing}+61\ H(ABCD)\geq 0,
\qquad
\mathrm{Ing}=I(A;B\mid C)+I(A;B\mid D)+I(C;D)-I(A;B).
```

Consequently, over laws of positive joint entropy,

```math
M=\sup\frac{-\mathrm{Ing}}{H(ABCD)}\leq\frac{61}{400}
<\frac{185}{1212}<\frac{19}{124}.
```

The differences from the two comparison values are respectively 17/121200 and 9/12400.

## 1. Extension of a law

Write a copy step as a source tuple, a conditioning tuple and a fresh tuple. Given the entire old tuple O, source P and conditioning tuple K drawn from O, draw F from the conditional law of P given K independently of the old variables given K. Multiplying the old mass function by this kernel preserves its marginal. The kernel on a null conditioning event is immaterial. In particular,

```math
I(F;O\setminus K\mid K)=0.
```

Conditionally on K, the pair (P,F) has a product law with identical factors. Swapping the two tuples preserves their joint law with K. For any sets of positions J and L and any subtuple Q of K this yields

```math
H(P_J F_L Q)-H(F_J P_L Q)=0.
```

The position sets can overlap. The swap is of the two whole tuples, not of separately chosen component pairs.

## 2. One asymmetric program

Number the variables in the order A, B, C, D, R, S, T, U, V, W, X, Y, Z, L starting at zero. The first four steps are the Chang baseline in the task. The last four conditioning sets omit R and S. The crucial change from separate copies is that Y is conditioned on X, Z on both X and Y, and L on X, Y and Z.

| Step | Source | Given | Given mask | Fresh |
|---:|:---|:---|---:|:---|
| 0 | BD | AC | 5 | RS |
| 1 | CD | ABS | 35 | TU |
| 2 | B | ACRST | 117 | V |
| 3 | B | CRSTV | 372 | W |
| 4 | A | BCTVW | 838 | X |
| 5 | A | BCTVWX | 1862 | Y |
| 6 | C | ABTUVWXY | 4035 | Z |
| 7 | T | ABCDVWXYZ | 7951 | L |

Each new sample is independent of **all** old variables outside the conditioning set given that set. To use a smaller old margin E containing the source and conditioning variables, the certificate uses the chain rule

```math
-I(F;E\setminus K\mid K)
=-I(F;O\setminus K\mid K)+I(F;O\setminus E\mid E).
```

Thus a negative independence multiplier on a margin becomes the same negative multiplier on a full equality and a positive Shannon multiplier. For steps 4 through 7 the masks of E are 975, 1999, 4047 and 8143. In each case the omitted set is RS, mask 48.

## 3. Integer identity

The companion file `submission/certificate.json` (60,307 bytes, SHA-256 `c3f6d18f0d3cebf988127a242d82c504624e66fbb603d1827a81b4dfd42de657`) gives the complete coefficients. This section specifies the finite arithmetic for checking them. Interpret a mask as the sum of the powers of two of its variable IDs. Let e(S) denote a unit vector in the entropy coordinate S, with e of the empty set defined to be zero. Write juxtaposition for union. Use

```math
q(P,Q,K)=e(PK)+e(QK)-e(PQK)-e(K).
```

In the first block start at zero and add the following vectors multiplied by the second entry of each term:

| Type | Vector | Count |
|:---|:---|---:|
| `entropy` | e(PK) − e(K) | 5 |
| `mutual` | q(P,Q,K) | 468 |
| `independence` | q(F,O minus K,K) for the indexed step | 8 |
| `exchange` | difference of the two unit vectors in the swap identity | 135 |

Every multiplier in the first two classes is nonnegative, so their contribution evaluated on the extension is nonnegative by the Shannon inequalities. The last two classes evaluate to zero by Section 1. All coordinates with masks greater than 15 cancel. In increasing order of masks 1 through 15, the remaining coefficient vector is

```text
-458 -342 400 -61 580 464 -644 61 376 180 -156 -400 -37 37 61
```

The other three blocks relabel the originals by swapping C and D, swapping A and B, and performing both swaps, respectively. Ordered source positions are preserved under relabeling. Each block starts from the same original law and introduces its own auxiliaries. Only their reduced vectors are added; the original law need not be symmetric.

For example, the four coefficients on AC, BC, AD and BD sum to 580 + 464 + 376 + 180 = 1600. Each of those coordinates receives exactly this sum over the four relabelings. The singleton C and D coefficients cancel, as do the ACD and BCD coefficients. The entire sum is

```math
1600\ \mathrm{Ing}+244\ H(ABCD).
```

In mask order the vector for Ing is `(-1,-1,1,0,1,1,-1,0,1,1,-1,-1,0,0,0)`. Dividing the nonnegative sum by four proves the theorem. `verify.py` performs this expansion using integer arithmetic.

## References

- J. Chang, *Improved Bounds on the Ingleton Score of Four Random Variables*, arXiv:2610.05168 (2026), Section VII, Theorem 2, Eqs. (21)–(22) (establishing the four-copy bound $M \le 19/124$).
