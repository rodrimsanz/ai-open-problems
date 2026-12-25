"""Draw the figures of the README from the files in data/ and external/: python make_figures.py"""

import gzip
import json
import math
from collections import Counter
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import FancyBboxPatch, Rectangle
from scipy.optimize import linprog

from style import CORAL, INK, MUSTARD, ROSE, SKY, SLATE, TEAL, dots, use_style
from tcount.field import code_weights, read_cols, reduce_factors
from tcount.group import ORBS

HERE = Path(__file__).parent
DATA, EXT, FOLDER = HERE / "data", HERE / "external", HERE / "figures"
REGISTERS = (("a", CORAL), ("b", SLATE), ("c", TEAL))
ORBIT_COLOURS = (MUSTARD, CORAL, SLATE, TEAL, "#9a7bb5")
REPORTED = {7: 101, 9: 139, 10: 157}   # Fisher et al., arXiv:2603.29894 v2, Table I (not checked here)
REPORTED_23 = "23: FastTODD\ncircuit not public,\nnot reproduced"


def solution():
    """The 29 parity vectors of data/gf8_T29.txt as a 9 x 29 grid, one colour per register."""
    cols = sorted(read_cols(DATA / "gf8_T29.txt"))
    fig, ax = plt.subplots(figsize=(11, 3.6))
    for j, y in enumerate(cols):
        for q in range(9):
            colour = REGISTERS[q // 3][1]
            if (y >> q) & 1:
                ax.add_patch(Rectangle((j + 0.08, q + 0.08), 0.84, 0.84, fc=colour, ec=INK, lw=1.1))
            else:
                ax.add_patch(Rectangle((j + 0.08, q + 0.08), 0.84, 0.84, fc="white", ec="#d5d5d5", lw=0.8))
    ax.set(xlim=(-0.2, 29.2), ylim=(9.1, -0.1), aspect="equal")
    ax.set_yticks(np.arange(9) + 0.5, [f"{name}$_{i}$" for name, _ in REGISTERS for i in range(3)])
    for q, label in enumerate(ax.get_yticklabels()):
        label.set_color(REGISTERS[q // 3][1])
    ax.set_xticks(np.arange(0, 29, 4) + 0.5, [str(k) for k in range(1, 30, 4)])
    ax.tick_params(length=0)
    for side in ("left", "bottom"):
        ax.spines[side].set_visible(False)
    ax.set_xlabel("T gate")
    ax.set_title("29 T gates are enough: each column is one T gate, applied to the parity of the marked qubits")
    return fig


def lp_max(n, d):
    """Largest size of an even binary code of length n and distance >= d allowed by the Delsarte LP (float)."""
    K = [[sum((-1) ** j * math.comb(w, j) * math.comb(n - w, i - j) for j in range(i + 1)) for i in range(n + 1)]
         for w in range(n + 1)]
    W = [w for w in range(d, n + 1) if w % 2 == 0]
    A = [[-K[w][i] / math.comb(n, i) for w in W] for i in range(1, n + 1)]
    r = linprog(-np.ones(len(W)), A_ub=A, b_ub=np.ones(n), bounds=[(0, None)] * len(W), method="highs")
    return 1 - r.fun


def code():
    """Step 1: the code of the 29-term solution, and the Delsarte bound on such codes."""
    cols = read_cols(DATA / "gf8_T29.txt")
    weights = Counter(sum(bin(z & y).count("1") & 1 for y in cols) for z in range(1, 512))
    assert min(weights) >= 8 and all(w % 2 == 0 for w in weights) and code_weights(9, cols) == set(weights)
    fig, axes = plt.subplots(1, 2, figsize=(11, 3.9), width_ratios=(1, 1.15))
    w = sorted(weights)
    axes[0].bar(w, [weights[k] for k in w], width=1.4, color=CORAL, ec=INK, lw=1.1)
    axes[0].axvspan(-0.5, 7.5, color=ROSE, zorder=0)
    axes[0].text(3.5, max(weights.values()) * 0.55, "weights\nbelow 8\nare\nimpossible", ha="center", fontsize=10)
    axes[0].set(xlim=(-0.5, 29.5), xlabel="weight of the codeword (number of 1s)", ylabel="codewords",
                title="The 511 codewords of the solution: all even, all ≥ 8")
    lengths = np.arange(12, 27)
    sizes = np.array([lp_max(int(n), 8) for n in lengths])
    short = lengths <= 20
    axes[1].axhline(512, color=INK, ls="--", lw=1.2)
    axes[1].text(11.8, 640, "needed: 2$^9$ = 512 codewords", fontsize=10, va="bottom")
    axes[1].semilogy(lengths[short], sizes[short], ls="", label="up to 20 T gates: too few", **dots(MUSTARD))
    axes[1].semilogy(lengths[~short], sizes[~short], ls="", label="21 or more: allowed", **dots(TEAL))
    axes[1].set(xlabel="length of the code = number of T gates", ylabel="largest number of codewords",
                title="Delsarte bound: the code needs at least 21 T gates", ylim=(2, 3e4), xticks=[12, 16, 20, 24])
    axes[1].legend(fontsize=9.5, loc="lower right")
    return fig


def griesmer(m):
    """Earlier lower bound: shortest binary code with 2^(3m) words and distance 2m + 2 (Mazumder, arXiv:2610.01024 v1)."""
    return sum(math.ceil((2 * m + 2) / 2**i) for i in range(3 * m))


def bounds():
    """Lower and upper bounds on the T-count of GF(2^m) multiplication, m = 2..10."""
    ms = np.arange(2, 11)
    cert = json.load(open(DATA / "delsarte_certificates.json"))
    delsarte = np.array([cert[str(m)]["tau_lower_bound"] for m in ms])
    old = np.array([griesmer(int(m)) for m in ms])
    atq = np.load(EXT / "alphatensor_quantum" / "multiplication_finite_fields_no_gadgets.npz")
    upper = np.array([min(len(reduce_factors(Y)) for Y in atq[f"gf_2pow{m}_mult_comp{2 if m <= 3 else 1}"])
                      for m in ms])
    fig, axes = plt.subplots(1, 2, figsize=(11, 4), width_ratios=(1.25, 1))
    ax = axes[0]
    ax.fill_between(ms, np.where(ms <= 3, upper, delsarte), upper, color=SKY, zorder=0, label="open gap")
    ax.plot(ms, upper, label="circuits of AlphaTensor-Quantum (checked here)", **dots(CORAL))
    ax.plot(list(REPORTED), list(REPORTED.values()), ls="", marker="D", color="white", mec=INK, mew=1.1,
            label="smaller circuits reported later (not checked here)")
    ax.plot(ms, delsarte, label="lower bound for every m (step 1)", **dots(TEAL))
    ax.plot([2, 3], [17, 29], ls="", marker="*", ms=16, color=MUSTARD, mec=INK, mew=1.1,
            label="exact: m = 2 (known), m = 3 (this work)")
    ax.set(xlabel="m (the field has $2^m$ elements)", ylabel="T gates", ylim=(0, 215),
           title="T-count of multiplication in GF($2^m$)")
    ax.legend(fontsize=9.5, loc="upper left")
    lp = delsarte - old
    axes[1].bar(ms, lp, 0.62, color=TEAL, ec=INK, lw=1.1, label="better code bound (step 1)")
    axes[1].bar(3, 29 - delsarte[1], 0.62, bottom=lp[1], color=MUSTARD, ec=INK, lw=1.1, label="SAT search (step 3)")
    axes[1].set(xlabel="m", ylabel="T gates", ylim=(0, 12), xticks=ms,
                title="Gain over the earlier lower bound")
    axes[1].legend(fontsize=9.5, loc="upper right")
    return fig


def reported():
    """The T-counts published for GF(8), and the sizes that are excluded in the model of this work."""
    fig, ax = plt.subplots(figsize=(11, 3.4))
    published = [(12, SKY, "s", "12: AlphaTensor-Quantum\nother cost model,\nwith measurements"), (23, ROSE, "o", REPORTED_23),
                 (27, ROSE, "o", "27: VarTODD\nthe input is not\nGF(8) multiplication")]
    for x, colour, marker, text in published:
        ax.plot(x, 2, marker=marker, ms=11, color=colour, mec=INK, mew=1.1)
        ax.text(x, 2.35, text, ha="center", va="bottom", fontsize=10)
    ax.plot(29, 2, marker="*", ms=18, color=MUSTARD, mec=INK, mew=1.1)
    ax.text(29.7, 2, "29: AlphaTensor-Quantum\nvalid, checked here", va="center", fontsize=10)
    bars = [(9.5, 19.5, "#d9d9d9", "1 to 19: excluded by Mazumder"), (19.5, 20.5, TEAL, "20"),
            (20.5, 28.5, CORAL, "21 to 28: excluded by the SAT search")]
    for left, right, colour, text in bars:
        ax.add_patch(Rectangle((left, 0.45), right - left, 0.7, fc=colour, ec=INK, lw=1.1))
        ax.text((left + right) / 2, 0.8, text, ha="center", va="center", fontsize=10)
    ax.set(xlim=(9.5, 34.5), ylim=(0.15, 3.6), xticks=range(10, 31, 2), xlabel="number of T gates",
           title="GF(8): the T-counts in the literature, and the sizes that are impossible in the model used here")
    ax.set_yticks([0.8, 2], ["impossible", "published"])
    ax.tick_params(axis="y", length=0)
    ax.spines["left"].set_visible(False)
    return fig


def orbits():
    """Step 2: the five orbits of the order-882 symmetry group, with the 29 vectors of the solution marked."""
    sol = set(read_cols(DATA / "gf8_T29.txt"))
    shapes = [(3, 7), (7, 7), (7, 21), (7, 21), (7, 21)]
    fig, ax = plt.subplots(figsize=(11, 4.2))
    x0 = 0
    for i, (orbit, (rows, width), colour) in enumerate(zip(ORBS, shapes, ORBIT_COLOURS)):
        for k, y in enumerate(orbit):
            r, c = divmod(k, width)
            used = y in sol
            ax.add_patch(Rectangle((x0 + c, -r), 0.82, 0.82, fc=colour if used else "white",
                                   ec=INK if used else colour, lw=1.1 if used else 0.9))
        hits = sum(y in sol for y in orbit)
        ax.text(x0, 1.2, f"orbit {i}: {len(orbit)}", fontsize=11, color=INK)
        ax.text(x0, -7.4, f"{hits} used", fontsize=10.5, color=INK, va="top")
        x0 += width + 1.6
    ax.set(xlim=(-0.5, x0 - 1.2), ylim=(-8.6, 2.2), aspect="equal")
    ax.axis("off")
    ax.set_title("The 511 nonzero parity vectors fall into five orbits of the symmetry group (filled: used by the "
                 "solution)")
    return fig


def search():
    """Step 3: which sizes are excluded by which method, and the size of the DRAT proofs."""
    runs = [json.loads(line) for line in open(DATA / "gf8_full_drat.jsonl")]
    leaves = Counter()
    with gzip.open(DATA / "gf8_r28_cubes.jsonl.gz", "rt") as f:
        for line in f:
            d = json.loads(line)
            leaves[d["case"]] += d["res"] == "UNSAT-VERIFIED"
    direct = {(d["r"], d["case"]) for d in runs if d["result"] == "UNSAT-VERIFIED"}
    fig, axes = plt.subplots(1, 2, figsize=(12, 4.2), width_ratios=(2.1, 1))
    ax = axes[0]

    def box(x, y, w, colour, text=""):
        ax.add_patch(FancyBboxPatch((x + 0.08, y + 0.1), w - 0.16, 0.8, boxstyle="round,pad=0,rounding_size=0.18",
                                    fc=colour, ec=INK, lw=1.1))
        if text:
            ax.text(x + w / 2, y + 0.5, text, ha="center", va="center", fontsize=8.5)

    ax.add_patch(Rectangle((0.5, -0.5), 20, 5, fc=MUSTARD, ec=INK, lw=1.1))
    ax.text(10.5, 2.0, "excluded by the code bound\n(Delsarte certificate, step 1)", ha="center", va="center",
            fontsize=10.5)
    for case in range(5):
        for r in (22, 24, 26, 28):
            if (r, case) in direct:
                box(r - 1.5, case - 0.5, 2, TEAL)
            elif r == 28:
                box(r - 1.5, case - 0.5, 2, CORAL, f"{leaves[case]:,}".replace(",", " "))

    ax.plot(29, 1, marker="*", ms=17, color=MUSTARD, markeredgecolor=INK, markeredgewidth=1.1)
    ax.set(xlim=(0.3, 29.8), ylim=(4.7, -0.7), xlabel="number of T gates",
           title="Every size below 29 is excluded, in each of the five cases")
    ax.set_xticks([1, 5, 10, 15, 20, 21.5, 23.5, 25.5, 27.5, 29], ["1", "5", "10", "15", "20", "21-22", "23-24",
                                                                 "25-26", "27-28", "29"], fontsize=9.5)
    ax.set_yticks(range(5), [f"case {i}" for i in range(5)])
    ax.spines["left"].set_visible(False)
    ax.tick_params(axis="y", length=0)
    handles = [Rectangle((0, 0), 1, 1, fc=TEAL, ec=INK), Rectangle((0, 0), 1, 1, fc=CORAL, ec=INK),
               plt.Line2D([], [], ls="", marker="*", ms=13, color=MUSTARD, markeredgecolor=INK)]
    ax.legend(handles, ["one SAT run per box, its DRAT proof checked by drat-trim",
                        "split into cubes (number shown), each with a checked DRAT proof",
                        "the 29-term solution of the figure above (it falls in case 1)"],
              fontsize=9.5, loc="upper center", bbox_to_anchor=(0.5, -0.17), ncol=1)
    for case, colour in zip(range(5), ORBIT_COLOURS):
        pts = sorted((d["r"], d["proof_MB"]) for d in runs if d["case"] == case)
        axes[1].semilogy(*zip(*pts), label=f"case {case}", **dots(colour, ms=6))
    axes[1].set(xlabel="instance r (sizes r − 1 and r)", ylabel="DRAT proof (MB)", xticks=(22, 24, 26, 28),
                title="Size of the 16 unsplit proofs")
    axes[1].legend(fontsize=9.5, loc="upper left")
    return fig


def main():
    use_style()
    FOLDER.mkdir(exist_ok=True)
    for draw in (solution, reported, code, orbits, search, bounds):
        fig = draw()
        fig.savefig(FOLDER / f"{draw.__name__}.png")
        plt.close(fig)
        print("saved", draw.__name__)


if __name__ == "__main__":
    main()
