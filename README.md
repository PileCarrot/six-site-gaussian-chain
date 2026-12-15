# Coexistence in a six-site alternating Gaussian chain

[中文研究笔记 · PDF](docs/note-zh.pdf) · [Proof and verification](docs/proof.md) · [Reference run](results/reference.txt)

**Research draft, 15 December 2026.** A computer-assisted candidate proof for a fixed minimum gap. Independent mathematical review is pending.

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

## Reproduce the checks

Use Python 3.10+ with its standard library. Keep assertions enabled. Run from the repository root.

```sh
python -B -m unittest discover -s tests -v
python -B chains_check.py
```

The reference run used CPython 3.12.1. The search visits **245,588 nodes**, with 152 terminal boxes localized to the same neighborhood. The number of boxes does not count distinct solutions. The final line includes a machine-dependent runtime.

- [chains_check.py](chains_check.py) recomputes the bounds and exhausts the indicated box cover. Its separate four-site calculation is a baseline check.
- [tests/test_real_space.py](tests/test_real_space.py) checks the crossing signs with a second implementation based on periodic image sums, and tests the symmetry and interval routines.
- [docs/proof.md](docs/proof.md) explains which arguments must be checked by a reader. Passing the program alone cannot verify these arguments.

## 中文概览

本项目研究最小间距为周期千分之一的六粒子链。候选结论是，在指定范围内，最低能量排法只切换一次，临界点上两种排法共存。此前研究已经给出了两端的最优构型。本仓库尝试定位中间的切换点并排除第三类竞争者。证明和程序仍待独立复核。

## Provenance and limitations

1. Bétermin, Knüpfer and Nolte, [Note on Crystallization for Alternating Particle Chains](https://doi.org/10.1007/s10955-020-02603-2), *Journal of Statistical Physics* 181 (2020), 803–815. Model and original conjecture.
2. [xiujiang4/alternating-particle-chains](https://github.com/xiujiang4/alternating-particle-chains). Prior four-site Gaussian counterexample.
3. [yuri77521/alternating-gaussian-chains, v1.2.0](https://github.com/yuri77521/alternating-gaussian-chains/tree/a41420dbe3e3cfa64066db3298a013a9b8baebac). The normalization, contact-block approach and endpoint results are prior work. See [the question concerning the first defeat and coexistence](https://github.com/yuri77521/alternating-gaussian-chains/blob/a41420dbe3e3cfa64066db3298a013a9b8baebac/paper/evidence.tex).

**AI disclosure.** OpenAI ChatGPT/Codex identified the question, developed the proposed argument, and generated the checker, tests and exposition. The repository documents an exploratory calculation. It carries no assertion of human authorship, priority, peer review, or formal verification. Earlier Lean proofs in the cited projects do not certify this extension.
