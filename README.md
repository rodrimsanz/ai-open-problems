# AI open problems

[![tests](../../actions/workflows/tests.yml/badge.svg)](../../actions/workflows/tests.yml)

Small and precise open questions that I attacked with the help of AI tools. Each folder states one question exactly, gives the answer that was found and its limits, and contains the scripts that check it. You should not need to trust me or the AI.

![The multiplier of GF(8) with 29 T gates](gf8-tcount/figures/solution.png)

*Problem 1: a circuit that multiplies in GF(8) with 29 T gates. Each column is one T gate.*

## Problems

| Question | Answer | Status |
|---|---|---|
| [How many T gates does multiplication in GF(8) need?](gf8-tcount/) The T gate is the expensive gate of an error-corrected quantum computer | 29, for circuits of CNOT and T gates without helper qubits, measurements or Hadamard gates in the middle. 29 was known to be enough. The new part is that 28 are not: the lower bound was 20. Also new: lower bounds for every GF(2<sup>m</sup>), about 8.18m T gates for large m, with exact certificates up to the fields of the NIST curves | Computer-assisted proof, not peer reviewed. A published table reports 23, which disagrees; [what was done about it](gf8-tcount/README.md#lower-numbers-in-the-literature) |

To check it in about a minute:

```bash
cd gf8-tcount
pip install -r requirements.txt
python verify.py
```

The complete proof takes longer: about 35 minutes for its 16 large parts and 60 hours for the 277 139 small ones, on one core.

## Rules for an entry

1. **The question has a source.** It was asked in a paper, and the folder says where. The folder also says what was known before and by whom.
2. **The claim carries its model.** If the answer holds only under some conditions, they are in the same sentence.
3. **"It exists" comes with the object.** A short script checks it exactly.
4. **"It does not exist" comes with a certificate.** Exact fractions, or solver proofs that a separate checker verifies. "The solver said no" is not enough.
5. **A second check from scratch.** The main steps are programmed again without reading the first version.
6. **Open doubts are written down.** This includes published results that disagree, and everything that was computed only once.

## How AI was used

AI tools helped at every stage: reading the literature, proposing ideas, writing code, running the searches, drafting the text, and looking for errors in all of it. The rules above exist because these tools make mistakes, and because these topics are close to my work but not my speciality. The checks found real errors, for example earlier work that the first draft did not credit. If you find another one, please open an issue.

## Licence

Code and data: MIT, see [`LICENSE`](LICENSE). Papers: CC BY 4.0. The files in `external/` folders keep their own licences. To cite, see [`CITATION.cff`](CITATION.cff).
