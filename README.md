# Two triple points in a six-site alternating Gaussian chain

[中文导读](docs/phase-zh.md) · [Proof draft](docs/extension.md) · [Transition table](results/transitions.csv) · [Cover log](results/gap-cover.txt) · [Derivative checks](results/gap-curve.txt)

**Research draft, 15 December 2026.** In a unit cell of six alternating sites, how does the ground state change when both the minimum gap $h$ and the Gaussian parameter $s$ vary? The proposed classification covers $0<h\le0.06$ and $9\le s\le22$. Independent review is pending.

![Four competing contact types and two triple points](docs/phases.png)

A number in a block pattern counts consecutive sites linked by gaps of exactly $h$. For example, 5 + 1 is a packed group of five with one isolated site. The two extra patterns enter just over 5.6% of a period.

| Gap | Proposed ground states in order of increasing $s$ |
| --- | --- |
| $0<h<h_1$ | A (3 + 3) → B (3 + 1 + 1 + 1) |
| $h_1<h<h_2$ | A → C (4 + 1 + 1) → B |
| $h_2<h\le0.06$ | A → D (5 + 1) → C → B |

At $h_1\approx0.05627897709$, A, B and C tie at $s\approx20.990599$. At $h_2\approx0.05731881695$, A, C and D tie at $s\approx20.853407$. See the [full argument](docs/extension.md) for the intervals, equality cases and a small-gap expansion.

### Reproduce the variable-gap calculation

Run from the repository root with Python 3.10+ and assertions enabled. No third-party libraries are required for the checks.

```sh
python -B gap_cover.py
python -B gap_curve.py
python -B phase_table.py
python -B -m unittest discover -s tests -v
```

The cover checks 3,777,030 nodes. The curve script verifies the local maxima and orders the competing scores. The table script regenerates 31 crossing brackets. The tests include a separate direct-space energy calculation. The optional figure script **plot_phases.py** uses Matplotlib and Microsoft YaHei on Windows. Set **CJK_FONT** and optionally **CJK_FONT_BOLD** to local font paths on other systems. The figure is illustrative. The interval argument does not rely on plot resolution.

## Original fixed-gap calculation

[中文研究笔记 · PDF](docs/note-zh.pdf) · [Proof and verification](docs/proof.md) · [Reference run](results/reference.txt)

![Two periodic cells showing the competing configurations](docs/configurations.svg)

Six sites of alternating sign repeat with period one. Every gap, including the wraparound gap, is at least $h=10^{-3}$. For the Gaussian $e^{-s x^2}$, when does the best pair of packed triples first cease to be globally optimal?

The proposed transition is confined to

$$21.7705678424 < s_* < 21.7705678425.$$

| Range within $9 \leq s \leq 22$ | Proposed minimizing geometry |
| --- | --- |
| Below the threshold | Two antipodal packed triples |
| At the threshold | Both geometries tie |
| Above the threshold | One packed triple and three isolated sites |

Geometries are identified up to translation, reflection, cyclic shifts and simultaneous reversal of all signs. No assertion is made for arbitrary gap floors or particle counts.

### Reproduce the fixed-gap calculation

Use Python 3.10+ with its standard library. Keep assertions enabled. Run from the repository root.

```sh
python -B -m unittest discover -s tests -v
python -B chains_check.py
```

The reference run used CPython 3.12.1. The search visits **245,588 nodes**, with 152 terminal boxes localized to the same neighborhood. The number of boxes does not count distinct solutions. The final line includes a machine-dependent runtime.

- [chains_check.py](chains_check.py) recomputes the bounds and exhausts the indicated box cover. Its separate four-site calculation is a baseline check.
- [tests/test_real_space.py](tests/test_real_space.py) checks the crossing signs with a second implementation based on periodic image sums, and tests the symmetry and interval routines.
- [docs/proof.md](docs/proof.md) explains which arguments must be checked by a reader. Passing the program alone cannot verify these arguments.

## Provenance and limitations

1. Bétermin, Knüpfer and Nolte, [Note on Crystallization for Alternating Particle Chains](https://doi.org/10.1007/s10955-020-02603-2), *Journal of Statistical Physics* 181 (2020), 803–815. Model and original conjecture.
2. [xiujiang4/alternating-particle-chains](https://github.com/xiujiang4/alternating-particle-chains). Prior four-site Gaussian counterexample.
3. [yuri77521/alternating-gaussian-chains, v1.2.0](https://github.com/yuri77521/alternating-gaussian-chains/tree/a41420dbe3e3cfa64066db3298a013a9b8baebac). The normalization, contact-block approach and endpoint results are prior work. See [the question concerning the first defeat and coexistence](https://github.com/yuri77521/alternating-gaussian-chains/blob/a41420dbe3e3cfa64066db3298a013a9b8baebac/paper/evidence.tex).

**AI disclosure.** OpenAI ChatGPT/Codex identified the question, developed the proposed argument, and generated the checker, tests and exposition. The repository documents an exploratory calculation. It carries no assertion of human authorship, priority, peer review, or formal verification. Earlier Lean proofs in the cited projects do not certify this extension.
