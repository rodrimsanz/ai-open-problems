# How many T gates does multiplication in GF(8) need?

[![tests](../../../actions/workflows/tests.yml/badge.svg)](../../../actions/workflows/tests.yml)

**Result.** 29, for circuits built only from CNOT and T gates: no helper qubits, no measurements and no Hadamard gates in the middle (the *phase-polynomial model*, defined below). AlphaTensor-Quantum had found circuits with 29 T gates [3]. This folder contains a computer-assisted proof that 28 are not enough in this model.

**Status.** Preprint, not peer reviewed: [`paper/gf8_tcount.pdf`](paper/gf8_tcount.pdf). A peer-reviewed table reports 23 for the same multiplier. Both cannot be right, see [Lower numbers in the literature](#lower-numbers-in-the-literature).

![A 29-term decomposition](figures/solution.png)

*A minimal circuit. Rows: the qubits of the inputs a, b and of the output c. Each column is one T gate, applied to the parity (XOR) of the marked qubits. CNOT gates compute these parities and are not counted.*

## The question in plain words

**What a T gate costs.** A quantum computer that corrects its errors can do some gates cheaply: CNOT, Hadamard and S, the *Clifford gates*. Circuits made only of these gates can be simulated on a laptop. The T gate gives the missing power, and it is expensive: each one uses up a special state that has to be purified first. One estimate is about 100 times the cost of a CNOT between neighbouring qubits [3]. So circuits are compared by their number of T gates, the *T-count*. It is like counting only the calls to the slowest function of a program.

**Why GF(8).** GF(8) is an arithmetic with eight numbers, each stored in 3 bits. Addition is XOR, and every number except 0 has an inverse. Fields of the same family, but with hundreds of bits, are used in elliptic-curve cryptography, and multiplication in them is a building block of the quantum attack on it [10]. The minimum T-count was known for GF(4): it is 17 [3]. GF(8) is the next case, and its value was asked as an open problem in the first two versions of [7] (October 2026). The circuit acts on 9 qubits:

```math
|a,b,c\rangle \mapsto |a,b,c\oplus ab\rangle, \qquad a,b,c\in \mathrm{GF}(8).
```

**What was known, what is new.**

| | T gates | Source |
|---|---|---|
| Enough | 29 | AlphaTensor-Quantum [3], checked again here |
| Needed, before | 20 | Mazumder [7], versions 1 and 2 |
| Needed, now | 29 | this work, in the model below |

**The model.** The circuit has CNOT and T gates on the 9 qubits. Clifford gates are free, but Hadamard gates may appear only on the register c, at the start and at the end. Helper qubits that start in 0 would not change the answer in this model [7]. The result says nothing about circuits with measurements, where the cost can be lower, or about circuits with Hadamard gates in the middle, where the question is open [7].

## Lower numbers in the literature

![Published values for GF(8)](figures/reported.png)

Three published numbers are below 29. A reader should know what each one means.

| Value | Where | What it means |
|---|---|---|
| 12 | AlphaTensor-Quantum, with gadgets [3] | Another cost model. The circuit has 6 Toffoli gates, uses extra qubits and measurements, and each Toffoli is counted as the cost of two T gates. No conflict |
| 27 | VarTODD, one of its two families of inputs [6] | Not field multiplication. The input files of that run have *zero divisors*: two nonzero numbers whose product is 0, for example $x\cdot(1+x+x^2)=0$. This is impossible in a field. The first author of [6] confirmed the error, which affects all the inputs of that family, and published corrected files. With their other family of inputs they also get 29 |
| 23 | FastTODD, table 3 of [4], peer reviewed | The same model as here, so it disagrees with this work. Not explained, see below |

**About the 23.** The circuit is not public, so nobody can check it directly. This is what was done instead, in [`reported_values/`](reported_values/):

- The input circuit was built again from the paper that describes it [5]. It is a correct GF(8) multiplier and has 6 CCZ gates, the number given in the table.
- FastTODD and its predecessor TODD were programmed again from their papers and run 4 800 times on this input, with random choices. The best result was 29 T gates, never fewer. Two other groups report 29 for optimisers of this type on correct GF(8) inputs [6, 9], one of them with the original FastTODD program [6].
- Two more SAT searches, written separately from the main one and from each other, find no solution with 23 or fewer T gates.

In that table, GF(8) is also the only field where the FastTODD column is better than AlphaTensor-Quantum. All this suggests that the 23 is not a circuit for this multiplier, but it does not prove it: an error here that all the checks missed is still possible. A correct circuit with 28 T gates or fewer would refute this work, and it can be tested in a second (`phase_check` in [`tcount/field.py`](tcount/field.py)).

## How the proof works

A circuit that applies T gates to the parities $y_1,\dots,y_t$ (each $y_j$ is a column of 9 bits) implements the multiplier, up to Clifford gates, exactly when [1, 2]

```math
\sum_{j=1}^{t} y_j\otimes y_j\otimes y_j = S \pmod 2 .
```

Here $S$ is a $9\times9\times9$ table of 0s and 1s that marks the terms $a_i b_j c_k$ of the product. The T-count is the smallest possible $t$. A script checks the 29 columns of the figure above on all 512 inputs in less than a second. To show that no smaller $t$ works takes three steps.

**Step 1. Fewer than 21 is impossible, by a counting argument.** Put the vectors $y_j$ side by side in a table with 9 rows and $t$ columns. Each XOR of rows is a word of $t$ bits. For field multiplication all these 511 words have an even number of ones, and at least 8 of them. This is an error-correcting code with $2^9=512$ words, and short codes cannot have so many words so far apart. Both facts are from Mazumder [7, versions 1 and 2], who gets $t\ge20$ from them and also proposes the stronger bound of Delsarte [8]. Here that bound is computed and stored as exact fractions. It gives $t\ge21$.

![Step 1](figures/code.png)

**Step 2. Symmetry leaves five cases.** The tensor $S$ has 882 symmetries: multiplying the registers by constants of the field, squaring, and exchanging the three registers. They split the 511 possible columns into five groups, called orbits. A solution can be moved so that it contains a chosen column of the first orbit that it meets. So there are five smaller searches instead of a big one.

![Step 2](figures/orbits.png)

**Step 3. A computer search excludes 21 to 28.** In each case the unknown is a table of bits, and the equation above becomes a logic puzzle for a SAT solver. When the solver (CaDiCaL) answers "no solution", it also writes a proof (in DRAT format), and a separate small program, `drat-trim` [12], checks that proof. There are 16 large proofs. The hardest cases are cut into 277 139 small ones, and a script checks that no piece is missing.

![Step 3](figures/search.png)

## How it was checked, and what you still have to trust

| Part of the proof | Evidence |
|---|---|
| 29 T gates are enough | Exact check on all 512 inputs, by two separate programs |
| 20 are not | Certificate in exact fractions, checked by two separate programs |
| Five cases are enough | All 882 symmetries are tested one by one |
| 21 to 26 are not, nor 27 and 28 in case 4 | 16 large DRAT proofs. Anyone can make them again and get identical files. 14 of the 16 were repeated in December 2026 |
| 27 and 28 are not, in cases 0 to 3 | 277 139 small DRAT proofs, each checked when it was made. A script confirms that they cover everything, and a random sample of 365 was proved again |
| 21 to 28, cross-check | An earlier search with another formula and another solver, but the same symmetries and the same way of cutting, gave the same answer without proofs |

The separate programs are in [`independent_check/`](independent_check/). They were written without reading `tcount/` or `scripts/`. They repeat the exact checks of the 29 T gates, the bounds of step 1, the five cases, and the search up to 25 T gates in every case, with another formula and new DRAT proofs. The sizes 26 to 28 were not repeated this way, because they need the 60 hours. To repeat one case: `python independent_check/sat_gf8.py 3 23 4 desc` (3 = GF(8), 23 T gates, case 4). It needs the program CaDiCaL 1.9.5, with its path in the variable `CADICAL`.

What you still have to trust:

- **The formulas given to the solver.** They are tested (hidden solutions are found, small cases agree with brute force), but the translation from the equation to the formula is not formally proved.
- **The log of the small proofs.** The 277 139 proofs were not kept: the log only says that each one was checked. Repeating all of them takes about 60 hours on one core.
- **`drat-trim`**, a small and widely used program.

## Other results in the paper

- **All field sizes.** Step 1 works for every GF($2^m$): at least 14, 21, 29, 36, 44, 51, 59, 67, 74 T gates for $m=2,\dots,10$, and about $8.18m$ for large $m$. The earlier bound [7] is 14, 20, 28, 34, 41, 47, 56, 62, 69 and about $7m$. For the fields of the NIST binary curves ($m=163, 233, 283, 409, 571$) exact certificates give 1300, 1867, 2273, 3296, 4615, in the same model.
- **Two other benchmarks.** The values 23 (`barenco_toff_4`) and 25 (`nc_toff_5`) of AlphaTensor-Quantum [3] are optimal in the same model (linear programming plus SAT with checked proofs). The 23 of this line is another circuit, not GF(8).

![Bounds for m = 2 to 10](figures/bounds.png)

*Left: what is known for each field. The diamonds are from [6] (version 2) and were not checked here. Right: how much this work raises the lower bound of [7].*

## Check it yourself

| What | Command | Time, one core |
|---|---|---|
| Quick check: everything that is cheap, plus two of the SAT proofs | `python verify.py` | 1 min |
| Unit tests | `python -m pytest tests reported_values` | 15 s |
| 50 random small proofs again | `python scripts/07_gf8_r28_cubes.py sample 50` | 1 min |
| The 16 large proofs again | `python scripts/06_gf8_full_drat.py` | 35 min, up to 1.6 GB of disk |
| All the small proofs again | `python scripts/07_gf8_r28_cubes.py run` | about 60 hours |

Setup:

```bash
pip install -r requirements.txt               # and requirements-dev.txt for the tests, matplotlib for the figures
git clone https://github.com/marijnheule/drat-trim
gcc -std=gnu99 -O2 -o drat-trim/drat-trim drat-trim/drat-trim.c
export DRAT_TRIM=$PWD/drat-trim/drat-trim     # without it, the SAT proofs are skipped
```

<details>
<summary>Every claim of the paper and the script that checks it</summary>

| Script | Claim | Time |
|---|---|---|
| `01_upper_bounds.py` | The solutions with 17, 29 and 39 T gates for GF(4), GF(8) and GF(16) are correct on all inputs | 1 s |
| `02_slice_ranks.py` | The rank behind step 1 is $2m$ (numerical check, $m=2,\dots,5$) | 1 s |
| `03_delsarte.py` | Lower bounds 14, 21, ..., 74 for $m=2,\dots,10$, exact certificates | 1 s |
| `04_mrrw.py` | About $8.18m$ T gates are needed for large $m$ | 1 s |
| `05_symmetry.py` | 882 symmetries and five orbits, of sizes 21, 49, 147, 147, 147 | 2 s |
| `06_gf8_full_drat.py` | No solution with 21 to 26 T gates, nor with 27 or 28 in case 4. 16 DRAT proofs | 35 min |
| `07_gf8_r28_cubes.py` | No solution with 27 or 28 T gates in cases 0 to 3. 277 139 DRAT proofs | see above |
| `08_gf8_r28_coverage.py` | These 277 139 pieces cover every possibility | 10 s |
| `09_atq_equivalence.py` | The GF(8) tensor of AlphaTensor-Quantum is the same one in other coordinates, and its ten 29-term solutions are correct | 1 s |
| `10_wedderburn_monotonicity.py` | The AlphaTensor-Quantum circuits for $m=4,\dots,10$ are for GF($2^m$) multiplication; comparison between fields | 5 s |
| `11_benchmarks_lp.py` | Bounds 19 and 21 for `barenco_toff_4` and `nc_toff_5` | 1 s |
| `12_benchmarks_sat.py` | No solution below 23 and 25 for them, with DRAT proofs | 1 h |
| `13_vartodd_fingerprints.py` | The VarTODD input behind the 27 has zero divisors | 1 s |
| `14_crypto_fields.py` | Bounds for the fields of the NIST curves, exact integers | 3 min |

`00_fetch_external.sh` downloads the external input files again and compares them. The large formulas and proofs are regenerated byte by byte: their SHA-256 hashes are in `data/` (made with python-sat 1.9.dev25 and drat-trim commit `2e3b2dc`).

</details>

## Files

```
paper/                    the preprint (tex and pdf)
notebook.ipynb            guided tour: the field, the 29 terms, the code bound, small SAT runs
tcount/                   field.py (tensor, exact checks), group.py (symmetries), encode.py (SAT encoding),
                          cubes.py (how the large cases are cut), drat.py (CaDiCaL and drat-trim)
scripts/                  one script per claim (list above)
verify.py, tests/         quick check and unit tests
independent_check/        the main steps programmed a second time, from the definitions
reported_values/          study of the reported value 23
data/                     decompositions, certificates, logs and hashes of the SAT runs
external/                 unchanged input files of AlphaTensor-Quantum and VarTODD (see SOURCES.md)
supplementary/first_run/  logs of the first run, which had no proofs (not needed)
make_figures.py, style.py the figures of this page
```

A decomposition file lists one column per entry, as an integer: bit $i$ is qubit $i$, in the order $a_0,a_1,\dots,b_0,\dots,c_0,\dots$. The fields use $x^2+x+1$, $x^3+x+1$ and $x^4+x+1$.

## References

1. M. Amy and M. Mosca, *T-count optimization and Reed-Muller codes*, IEEE Trans. Inf. Theory 65(8), 4771 (2019), [arXiv:1601.07363](https://arxiv.org/abs/1601.07363).
2. L. E. Heyfron and E. T. Campbell, *An efficient quantum compiler that reduces T count*, Quantum Sci. Technol. 4, 015004 (2018), [arXiv:1712.01557](https://arxiv.org/abs/1712.01557).
3. F. J. R. Ruiz et al., *Quantum circuit optimization with AlphaTensor*, Nature Machine Intelligence 7, 374 (2025), [arXiv:2402.14396](https://arxiv.org/abs/2402.14396). GF(8) and GF(4) are in table 2.
4. V. Vandaele, *Lower T-count with faster algorithms*, Quantum 9, 1860 (2025), [arXiv:2407.08695](https://arxiv.org/abs/2407.08695).
5. V. Vandaele, *Quantum binary field multiplication with subquadratic Toffoli gate count and low space-time cost*, [arXiv:2501.16136](https://arxiv.org/abs/2501.16136) (2025).
6. D. Fisher et al., *LLM-guided evolutionary search for algebraic T-count optimization*, [arXiv:2603.29894](https://arxiv.org/abs/2603.29894) (2026), version 2. Corrected inputs: branch `decomposition_generation_fix` of [github.com/DanilkaFish/VarTodd](https://github.com/DanilkaFish/VarTodd), commit `ad7df68`.
7. A. R. Mazumder, *Exact T-counts of CCZ layers from an isotropy bound*, [arXiv:2610.01024](https://arxiv.org/abs/2610.01024) (2026). The bounds for field multiplication are in [version 1](https://arxiv.org/abs/2610.01024v1) and [version 2](https://arxiv.org/abs/2610.01024v2). Version 3 leaves them for a separate paper.
8. P. Delsarte, *An algebraic approach to the association schemes of coding theory*, Philips Res. Rep. Suppl. 10 (1973).
9. K. Khoruzhii, P. Gelß and S. Pokutta, *Tensor decomposition for non-Clifford gate minimization*, [arXiv:2602.15285](https://arxiv.org/abs/2602.15285) (2026), version 2.
10. G. Banegas, D. J. Bernstein, I. van Hoof and T. Lange, *Concrete quantum cryptanalysis of binary elliptic curves*, IACR TCHES 2021(1), 451.
11. R. J. McEliece, E. R. Rodemich, H. Rumsey and L. R. Welch, *New upper bounds on the rate of a code via the Delsarte-MacWilliams inequalities*, IEEE Trans. Inf. Theory 23(2), 157 (1977).
12. N. Wetzler, M. J. H. Heule and W. A. Hunt, *DRAT-trim: efficient checking and trimming using expressive clausal proofs*, SAT 2014, LNCS 8561, 422.

## Citation and licence

See [`CITATION.cff`](../CITATION.cff) at the top of the repository. Code and data: MIT. Paper: CC BY 4.0. `external/`: the original licences (Apache-2.0 and MIT).
