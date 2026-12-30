# PC-849 · Unconditional Resolution of Chandler–Wilde–Hagger Conjecture 6, Periodic Heteroclinic Separation, Certified Multicone Resolvent Bounds, and Degree-18/19 Attracting Fixed Points for the Feinberg–Zee Random Hopping Model

**Status:** **partial result** on [PC-849 (`PC-000849`)](https://openrsi.foundation/openrsi-physics/#commons/p/PC-849) (proposed in [OpenRSI issue #198](https://github.com/OpenRSI-Foundation/physics-commons/issues/198)).  
Whether $\Sigma = P := \overline{\bigcup_{m\ge 1}\bigcup_{w\in\{\pm 1\}^m}\sigma(H_w)}$ (Conjecture 1 of Chandler–Wilde & Hagger, `arXiv:1509.00791`, Sec. 6) remains **strictly open**: a bounded connected component ("hole") of $\mathbb{C}\setminus P$ lying inside $\Sigma$ is neither constructed nor ruled out globally.

## Prior Art Explicitly Credited (Zero Overlap)

- **Junqing Wang** ([issue #198](https://github.com/OpenRSI-Foundation/physics-commons/issues/198)): original problem proposal.
- **Chandler–Wilde, Chonchaiya & Lindner** (`arXiv:1003.3946v3`), **Hagger** (`arXiv:1412.1724v2`, `arXiv:1412.1937v2`), **Chandler–Wilde & Hagger** (`arXiv:1509.00791v6`): $D_4$ symmetry, $\overline{\mathbb{D}} \subset \mathrm{int}(P) \subseteq \Sigma$, $\overline{\sigma_\infty} = P$, Hagger's class $\mathcal{S}$ with $p_k(A_c) \cong B \oplus A_b$, $\Sigma \subseteq p_k(\Sigma)$, $p_k^{-1}(\pi_\infty) \subseteq \pi_\infty$, and the six open problems in Sec. 6.
- **DTitovAI** ([issue #325](https://github.com/OpenRSI-Foundation/physics-commons/issues/325), accepted Dec 2026) and **Yiheng Fang** ([`hexagon:2612.08434v1`](https://hexagonmath.org/2612.08434v1), Dec 2026): $\partial\Sigma \subseteq P$, component dichotomy on $\mathbb{C}\setminus P$, finite-period exterior-resolvent bound (`#325`), and $\Sigma = \overline{\mathrm{int}(\Sigma)}$ (resolving Conjecture 2).
- **QingyunQian** ([issue #1544](https://github.com/OpenRSI-Foundation/physics-commons/issues/1544), accepted Dec 2026): certified global Bloch-net cover at tolerance $\varepsilon = 1/5$ with period $\le 10$ via Rouché root localization.
- **fykuang02** ([issue #5740](https://github.com/OpenRSI-Foundation/physics-commons/issues/5740), accepted Dec 2026): scalar diagonal finite-section inverse criterion $z \in \Sigma \iff B_*(z) = \infty$ off $P$ and analytic endpoint matching dichotomy on a filled hole.

None of the results below overlap with `#325`, `#1544`, `#5740`, or `hexagon:2612.08434v1`.

## Main New Contributions

See [proof.md](proof.md) for complete self-contained proofs:

1. **Theorem 1 — Unconditional resolution of Conjecture 6 ($p^{-1}(\Sigma) \subseteq \Sigma$ for all $p \in \mathcal{S}$) and hub-site Schur-complement transfer.** Exact fiberwise Schur complement of $H_{\mathcal{L}_k(b)} - \lambda I$ on $n\mathbb{Z}$ yields $q_u(\lambda)((H_c - \lambda I)\psi)_{nm} = ((H_b - p_k(\lambda)I)\psi_{\mathrm{hub}})_m$, proving: (i) $p_k^{-1}(\Sigma) \subseteq \Sigma$ unconditionally for all $p_k \in \mathcal{S}$; (ii) the quantitative lower-norm/pseudospectrum transfer $\nu(H_{b^*} - p_k(\lambda)I) \ge |q_u(\lambda)|\,\nu(H_{b^*} - \lambda I)$; (iii) the exact per-sequence identity $\sigma(H_{\mathcal{L}_k(b)}) = p_k^{-1}(\sigma(H_b)) \cup Z(q_u)$; and (iv) forward resolvent invariance $p_k(\mathbb{C}\setminus\Sigma) \subseteq \mathbb{C}\setminus\Sigma$, component transport, and $P_m$-iteration escape of every bounded component of $\mathbb{C}\setminus P$ into $U_\infty$.
2. **Theorem 2 — Complete periodic heteroclinic separation, Montel–Hurwitz dichotomy, universal projective gap inequality, and closure-separation converse on $\mathbb{C}\setminus P$.** Using the exact cross-ratio Cayley–Hamilton trace identity, Rouché's theorem on $\operatorname{tr}(M_{u^p v^p})$, and a continued-fraction centralizer lemma, we prove $a_u(z) \neq r_v(z)$ for all $u, v \in \{\pm 1\}^+$ and all $z \in \mathbb{C}\setminus P$, Montel normality of $\mathcal{A}, \mathcal{R}$ (omitting $\{r_+, r_-, r_{+-}\}$ / $\{a_+, a_-, a_{+-}\}$), a uniform Hurwitz dichotomy on components of $\mathbb{C}\setminus P$, the word-independent spliced-vector gap inequality $d_{\mathrm{proj}}(a_u(z), r_v(z)) \ge \nu(H_{b^*} - zI)/(1 + \nu(H_{b^*} - zI))$, and the converse $K_A(z) \cap K_R(z) = \emptyset \implies z \notin \Sigma$ (via $f_b$-invariance of $K_A, K_R$, Poincaré hyperbolic Schwarz–Pick contraction on $\widehat{\mathbb{C}} \setminus K_R$, Fubini–Study derivative growth $\|M_w\|_2 \ge c\lambda^{|w|}$, and SVD contradiction against a bounded solution).
3. **Theorem 3 — Certified projective multicone resolvent bounds strictly inside the numerical-range diamond.** Exact 80-dps `python-flint` (`arb`/`acb`) transition-disk multicone verifier with explicit Schur-test bound $\|(H_b - zI)^{-1}\|_2 \le M$ and lower spectral radius $\check{\rho} \ge \mu^{1/q} > 1$, certifying excluded open disks at interior diamond points ($|\mathrm{Re}\,z| + |\mathrm{Im}\,z| \in \{1.85, 1.90\} < 2$) plus finite-section controls and negative control inside $\mathbb{D}$.
4. **Theorem 4 — Exhaustive degree $\le 20$ scan and 80-dps certification of the degree-18 and degree-19 attracting fixed points.** Certifies both Lemma 5.1's degree-18 polynomial and the previously uncertified degree-19 polynomial noted on p. 23 of `arXiv:1509.00791` ($u_{19}$ explicitly identified, $\pm x_{19}^* \approx \pm 1.156085$, $|p'_{19}| \approx 0.958486 < 1$), rules out all 2,009 distinct $p \in \mathcal{S}$ ($\deg \le 20$) including near-misses, and verifies all three real fixed points lie in $(-2, 2) \subset \mathrm{int}(P)$.
5. **Section 5 — Exhaustive $D_4$/cyclic/reversal orbit enumeration for $P_{\le 12}$ and enclosed-gap scan.**

## Reproduce

```bash
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
bash verify.sh
```

Requires Python 3.10+ with `python-flint 0.9.0`, `mpmath 1.4.1`, `SymPy 1.14.0`, `NumPy 2.5.4`, `matplotlib 3.11.2`, and `g++` (ISO C++17). All Python scripts refuse `-O` / `PYTHONOPTIMIZE=1` with literal exit code `2`.

## Repository Layout

- `proof.md`: Complete proofs of Theorems 1–4 and literature scope.
- `scripts/verify.py`: Certified SymPy / 80-dps Arb / mpmath verifier (`data/results.json`, `data/multicone_certs.json`, `data/p12_grid_mask.json`).
- `scripts/crosscheck.cpp`: Independent zero-dependency ISO C++17 cross-check (`-std=c++17 -O2 -Wall -Wextra -Werror`, `data/crosscheck.json`).
- `scripts/audit_sources.py`: Dynamic primary-source claim audit (`data/source_audit.json`, zero hardcoded booleans).
- `scripts/tamper_tests.py`: 36 adversarial tamper tests (`data/tamper_report.json`).
- `scripts/make_figures.py`: Deterministic PNG figures (`figures/fz_periodic_and_multicone.png`, `figures/theorem1_theorem2_checks.png`).
- `verify.sh`, `manifest.json`, `log.md`, `trace/`, `LICENSE`.

## License

Code: Apache-2.0. Text, proofs, figures, and derived data: CC BY 4.0. Zero third-party PDFs or `.tex` sources are redistributed.
