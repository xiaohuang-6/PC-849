# PC-849 Proofs: Non-Hermitian Feinberg–Zee Random Hopping Model

## Setup and Notation

For $b = (b_j)_{j\in\mathbb{Z}} \in X := \{-1, +1\}^{\mathbb{Z}}$, let $H_b \in \mathcal{B}(\ell^2(\mathbb{Z}))$ be the bounded tridiagonal operator

$$
(H_b\psi)_j = \psi_{j+1} + b_j \psi_{j-1}, \qquad j \in \mathbb{Z}.
$$

Note that $\|H_b\| \le 2$, so $\sigma(H_b) \subseteq \{z \in \mathbb{C} : |z| \le 2\}$; moreover, the numerical range lies inside the diamond $\{z \in \mathbb{C} : |\mathrm{Re}\,z| + |\mathrm{Im}\,z| \le 2\}$ (Hagger, `arXiv:1412.1937` / Chandler–Wilde, Chonchaiya & Lindner, `arXiv:1003.3946`).

Let $\nu(B) := \inf_{\|x\|_2 = 1} \|Bx\|_2$ denote the lower norm of $B \in \mathcal{B}(\ell^2(\mathbb{Z}))$. Fix a pseudoergodic sequence $b^* \in X$ (containing every finite sign word as a consecutive block). By the antiunitary symmetry $D H_b D^{-1} = H_b^*$ (with $d_0 = 1$, $d_j = b_j d_{j-1}$, composed with complex conjugation), $H_b - zI$ is invertible on $\ell^2(\mathbb{Z})$ if and only if $\nu(H_b - zI) > 0$, with $\|(H_b - zI)^{-1}\|_2 = 1/\nu(H_b - zI)$. Moreover, $\nu(H_b - zI) \ge \nu(H_{b^*} - zI)$ for all $b \in X$, so the almost-sure spectrum is

$$
\Sigma = \sigma(H_{b^*}) = \bigcup_{b \in X} \sigma(H_b) = \{z \in \mathbb{C} : \nu(H_{b^*} - zI) = 0\}.
$$

Write

$$
P := \Sigma_\pi = \overline{\bigcup_{m \ge 1} \bigcup_{w \in \{-1,+1\}^m} \sigma(H_w)},
$$

where $H_w$ denotes the periodic operator repeating $w$. We recall the finite-section polynomials of Chandler–Wilde & Hagger (`arXiv:1509.00791`, Sec. 2): for $u = (u_1, \dots, u_\ell) \in \{-1, +1\}^\ell$, let $A_u^{(\ell+1)}$ be the $(\ell+1)\times(\ell+1)$ tridiagonal matrix with zero diagonal, superdiagonal $1$, and subdiagonal $u$, and put $q_u(\lambda) := \det(\lambda I_{\ell+1} - A_u^{(\ell+1)})$ (with conventions $q_\emptyset(\lambda) = \lambda$, degree-$0$ empty determinant $1$, and degree-$(-1)$ value $0$). For $k = (k_1, \dots, k_n) \in \{-1, +1\}^n$, $p_k(\lambda) = q_{k(1:n-1)}(\lambda) - k_n q_{k(2:n-2)}(\lambda)$ satisfies

$$
(-1)^n \det(a_k(\phi) - \lambda I_n) = p_k(\lambda) - e^{i\phi}\sigma_k - e^{-i\phi}, \qquad \sigma_k := \prod_{j=1}^n k_j.
$$

Thus $z \in \sigma(H_w)$ if and only if $p_w(z) \in [-2, 2]$ (if $\sigma_w = +1$) or $p_w(z) \in i[-2, 2]$ (if $\sigma_w = -1$).

By Proposition 3.3 of `arXiv:1509.00791`, Hagger's polynomial symmetry class is $\mathcal{S} = \{p_k : k \in \mathcal{K}\}$, where $\mathcal{K}$ consists of all $k = (u, -1, 1) \in \{-1, +1\}^n$ ($n \ge 2$) such that $u = (u_1, \dots, u_{n-2}) \in \{-1, +1\}^{n-2}$ is a palindrome ($u_r = u_{n-1-r}$, empty when $n = 2$), and

$$
p_k(\lambda) = \lambda q_u(\lambda).
$$

---

## Theorem 1 (Unconditional Resolution of Conjecture 6 and Hub-Site Schur-Complement Transfer)

This theorem resolves **Open Problem 6** of Chandler–Wilde & Hagger (`arXiv:1509.00791`, Sec. 6, p. 26: *"6. $p^{-1}(\Sigma) \subset \Sigma$ for all $p \in \mathcal{S}$"*), unconditionally and without assuming $\Sigma = P$. It builds on Hagger's block sequence construction (`arXiv:1412.1937`, Theorem 7), which proved the factored operator decomposition $p_k(H_c) \cong B \oplus H_b$ (implying $\Sigma \subseteq p_k(\Sigma)$ and, for periodic $b$, $p_k^{-1}(\pi_\infty) \subseteq \pi_\infty$). Here we replace the factored polynomial $p_k(H_c)$ by the exact **single-$\lambda$ hub-site Schur complement** of $H_c - \lambda I$.

**Definition (Lifted sequence $\mathcal{L}_k(b)$).** Fix $k = (u, -1, 1) \in \mathcal{K}$ of length $n \ge 2$, and set $\sigma_u := \prod_{r=1}^{n-2} u_r \in \{-1, +1\}$ ($\sigma_\emptyset := 1$). Given any $b \in X$, define $(\varepsilon_m)_{m\in\mathbb{Z}} \in \{-1, +1\}^{\mathbb{Z}}$ uniquely by $\varepsilon_0 = 1$ and $\varepsilon_m = -\sigma_u b_m \varepsilon_{m-1}$ for all $m \in \mathbb{Z}$. Define $c = \mathcal{L}_k(b) \in X$ on residue classes modulo $n$ by

$$
c_{nm} := -\varepsilon_m, \qquad c_{nm+1} := \varepsilon_m, \qquad c_{nm+r} := u_{r-1} \quad (2 \le r \le n-1).
$$

(When $n = 2$, the third clause is empty and $c_{2m} = -\varepsilon_m$, $c_{2m+1} = \varepsilon_m$.)

**Statement.** For every $k = (u, -1, 1) \in \mathcal{K}$ ($n \ge 2$) and every $b \in X$, let $c = \mathcal{L}_k(b)$ and $Z(q_u) := \{\lambda \in \mathbb{C} : q_u(\lambda) = 0\}$.

1. *(Exact hub-site Schur complement.)* For every $\lambda \in \mathbb{C} \setminus Z(q_u)$ and every sequence $\psi : \mathbb{Z} \to \mathbb{C}$ satisfying $((H_c - \lambda I)\psi)_{nm+r} = 0$ for all $m \in \mathbb{Z}$ and all $1 \le r \le n-1$, the hub sequence $\psi_{\mathrm{hub}}(m) := \psi_{nm}$ satisfies

$$
q_u(\lambda)\,\bigl((H_c - \lambda I)\psi\bigr)_{nm} = \bigl((H_b - p_k(\lambda)I)\psi_{\mathrm{hub}}\bigr)_m \qquad \forall m \in \mathbb{Z}.
$$

2. *(Quantitative lower-norm / pseudospectrum transfer.)* For every $\lambda \in \mathbb{C}$,

$$
\nu(H_b - p_k(\lambda)I) \ge |q_u(\lambda)|\,\nu(H_c - \lambda I).
$$

In particular, setting $b = b^*$ and using $\nu(H_c - \lambda I) \ge \nu(H_{b^*} - \lambda I)$,

$$
\nu(H_{b^*} - p_k(\lambda)I) \ge |q_u(\lambda)|\,\nu(H_{b^*} - \lambda I) \qquad \forall k \in \mathcal{K},\; \forall \lambda \in \mathbb{C}.
$$

3. *(Exact per-sequence spectrum.)* For every $b \in X$,

$$
\sigma(H_{\mathcal{L}_k(b)}) = p_k^{-1}\bigl(\sigma(H_b)\bigr) \cup Z(q_u).
$$

4. *(Unconditional resolution of Conjecture 6.)* For every $p \in \mathcal{S}$,

$$
p^{-1}(\Sigma) \subseteq \Sigma.
$$

5. *(Forward resolvent invariance and component transport.)* For every $p \in \mathcal{S}$, $p(\mathbb{C}\setminus\Sigma) \subseteq \mathbb{C}\setminus\Sigma$ and $p(\mathbb{C}\setminus P) \subseteq \mathbb{C}\setminus P$. Every connected component $U$ of $\mathbb{C}\setminus P$ maps under $p$ into a single connected component $V$ of $\mathbb{C}\setminus P$, preserving resolvent components. Moreover, for every $P_m(\lambda) = \lambda U_{m-1}(\lambda/2)$ ($m \ge 2$) and every bounded component $U$ of $\mathbb{C}\setminus P$, there exists $r_0$ such that $P_m^r(U) \subseteq U_\infty$ (the unique unbounded component of $\mathbb{C}\setminus P$) for all $r \ge r_0$.

### Proof of Theorem 1

**(1)** Let $\lambda \in \mathbb{C} \setminus Z(q_u)$. For each $m \in \mathbb{Z}$, write $\psi_{\mathrm{int}}^{(m)} := (\psi_{nm+1}, \dots, \psi_{nm+n-1})^\top \in \mathbb{C}^{n-1}$ and $M_u(\lambda) := \lambda I_{n-1} - A_u^{(n-1)}$. Note that $\det M_u(\lambda) = q_u(\lambda) \neq 0$, so $M_u(\lambda)$ is invertible (for $n = 2$, $M_\emptyset(\lambda) = (\lambda)$ with $q_\emptyset(\lambda) = \lambda$). The homogeneous equations $((H_c - \lambda I)\psi)_{nm+r} = 0$ for $1 \le r \le n-1$ read

$$
M_u(\lambda)\,\psi_{\mathrm{int}}^{(m)} = \varepsilon_m \psi_{nm}\,e_1 + \psi_{n(m+1)}\,e_{n-1}.
$$

Compute the four corner entries of $M_u(\lambda)^{-1} = \operatorname{adj}(M_u(\lambda))/q_u(\lambda)$:
- The $(1,1)$ cofactor is $q_{u(2:n-2)}(\lambda)$ and the $(n-1, n-1)$ cofactor is $q_{u(1:n-3)}(\lambda)$ (both equal to $1$ when $n = 2$, and to $\lambda$ when $n = 3$). Because $u$ is a palindrome, Lemma 2.4 of `arXiv:1509.00791` gives $q_{u(2:n-2)}(\lambda) = q_{u(1:n-3)}(\lambda) =: \tilde{q}(\lambda)$.
- The $(n-1, 1)$ cofactor is $(-1)^{n} \prod_{r=1}^{n-2}(-1) = +1$, so $[M_u(\lambda)^{-1}]_{1, n-1} = 1/q_u(\lambda)$.
- The $(1, n-1)$ cofactor is $(-1)^{n} \prod_{r=1}^{n-2}(-u_r) = +\sigma_u$, so $[M_u(\lambda)^{-1}]_{n-1, 1} = \sigma_u/q_u(\lambda)$.

(When $n = 2$, $\psi_{2m+1} = (\varepsilon_m \psi_{2m} + \psi_{2m+2})/\lambda$ and $\psi_{2m-1} = (\varepsilon_{m-1}\psi_{2m-2} + \psi_{2m})/\lambda$, matching the same formulas with $\tilde{q} = 1$ and $\sigma_\emptyset = 1$.)

Thus

$$
\psi_{nm+1} = \frac{\tilde{q}(\lambda)\,\varepsilon_m \psi_{nm} + \psi_{n(m+1)}}{q_u(\lambda)}, \qquad
\psi_{nm-1} = \frac{\sigma_u\,\varepsilon_{m-1}\psi_{n(m-1)} + \tilde{q}(\lambda)\,\psi_{nm}}{q_u(\lambda)}.
$$

Substituting into the hub equation at site $nm$ (where $c_{nm} = -\varepsilon_m$) gives

$$
\begin{aligned}
q_u(\lambda)\bigl((H_c - \lambda I)\psi\bigr)_{nm}
&= q_u(\lambda)\bigl(\psi_{nm+1} - \varepsilon_m \psi_{nm-1} - \lambda\psi_{nm}\bigr) \\
&= \bigl(\tilde{q}\varepsilon_m\psi_{nm} + \psi_{n(m+1)}\bigr) - \varepsilon_m\bigl(\sigma_u\varepsilon_{m-1}\psi_{n(m-1)} + \tilde{q}\psi_{nm}\bigr) - \lambda q_u(\lambda)\psi_{nm} \\
&= \psi_{n(m+1)} + \bigl(-\sigma_u \varepsilon_m \varepsilon_{m-1}\bigr)\psi_{n(m-1)} - p_k(\lambda)\psi_{nm}.
\end{aligned}
$$

Since $\varepsilon_m = -\sigma_u b_m \varepsilon_{m-1}$ and $\sigma_u^2 = \varepsilon_{m-1}^2 = 1$, we have $-\sigma_u \varepsilon_m \varepsilon_{m-1} = b_m$, establishing (1).

**(2)** If $q_u(\lambda) = 0$ or $\nu(H_c - \lambda I) = 0$, the inequality is trivial. Otherwise $H_c - \lambda I$ is invertible on $\ell^2(\mathbb{Z})$. For any $f \in \ell^2(\mathbb{Z})$, lift $f$ to $\tilde{f} \in \ell^2(\mathbb{Z})$ with $\tilde{f}_{nm} = f_m$ and $\tilde{f}_{nm+r} = 0$ ($1 \le r \le n-1$), so $\|\tilde{f}\|_2 = \|f\|_2$. Setting $\psi := (H_c - \lambda I)^{-1}\tilde{f} \in \ell^2(\mathbb{Z})$, part (1) yields $(H_b - p_k(\lambda)I)\psi_{\mathrm{hub}} = q_u(\lambda) f$, proving surjectivity. For injectivity, if $(H_b - p_k(\lambda)I)\phi = 0$ with $\phi \in \ell^2(\mathbb{Z})$, set $\psi_{nm} := \phi_m$ and $\psi_{\mathrm{int}}^{(m)} := M_u(\lambda)^{-1}(\varepsilon_m \phi_m e_1 + \phi_{m+1} e_{n-1})$; because $\|M_u(\lambda)^{-1}\|_2$ is independent of $m$, $\psi \in \ell^2(\mathbb{Z})$, and part (1) gives $(H_c - \lambda I)\psi = 0$, so $\psi = 0$ and $\phi = 0$. Hence $H_b - p_k(\lambda)I$ is invertible with

$$
\|(H_b - p_k(\lambda)I)^{-1} f\|_2 = |q_u(\lambda)|^{-1}\|\psi_{\mathrm{hub}}\|_2 \le |q_u(\lambda)|^{-1}\|\psi\|_2 \le |q_u(\lambda)|^{-1}\|(H_c - \lambda I)^{-1}\|_2 \|f\|_2.
$$

Taking reciprocals proves $\nu(H_b - p_k(\lambda)I) \ge |q_u(\lambda)|\,\nu(H_c - \lambda I)$. Choosing $b = b^*$ and applying $\nu(H_c - \lambda I) \ge \nu(H_{b^*} - \lambda I)$ gives the universal inequality.

**(3)** First, let $\lambda \in \mathbb{C} \setminus Z(q_u)$. By (2), if $\lambda \notin \sigma(H_c)$ then $p_k(\lambda) \notin \sigma(H_b)$. Conversely, if $p_k(\lambda) \notin \sigma(H_b)$ and $g \in \ell^2(\mathbb{Z})$ is arbitrary, solve the inhomogeneous internal block systems by $\psi_{\mathrm{int}}^{(m)} = M_u(\lambda)^{-1}(\varepsilon_m \psi_{nm} e_1 + \psi_{n(m+1)} e_{n-1} - g_{\mathrm{int}}^{(m)})$. Writing $\eta^{(m)} := M_u(\lambda)^{-1} g_{\mathrm{int}}^{(m)} \in \mathbb{C}^{n-1}$, the hub equation reduces to $(H_b - p_k(\lambda)I)\psi_{\mathrm{hub}} = q_u(\lambda) h$ with $h_m := g_{nm} + \eta^{(m)}_1 - \varepsilon_m \eta^{(m-1)}_{n-1}$. Because $\|M_u(\lambda)^{-1}\|_2$ is independent of $m$, $\|h\|_2 \le C(\lambda)\|g\|_2$, so $\psi_{\mathrm{hub}}$ and hence $\psi \in \ell^2(\mathbb{Z})$ exist uniquely with $\|\psi\|_2 \le C'(\lambda)\|g\|_2$. Thus $\sigma(H_c) \setminus Z(q_u) = p_k^{-1}(\sigma(H_b)) \setminus Z(q_u)$.

Second, we show $Z(q_u) \subseteq \sigma(H_c)$ for every $b \in X$.
- If $n = 2$, $Z(q_\emptyset) = \{0\}$. Define $\psi_{2m+1} = 0$ and $\psi_{2m}$ by $\psi_0 = 1$, $\psi_{2m+2} = -\varepsilon_m \psi_{2m}$. Then $|\psi_{2m}| = 1$ and $H_c\psi = 0$ pointwise.
- If $n \ge 3$ and $\lambda_0 \in Z(q_u)$, conjugate $A_u^{(n-1)}$ by the unit-modulus diagonal matrix $D = \mathrm{diag}(s_1, \dots, s_{n-1})$ with $s_1 = 1$, $s_{r+1} = s_r / \sqrt{u_r}$ (using fixed branches $\sqrt{+1} = 1$, $\sqrt{-1} = i$). Then $S = D A_u^{(n-1)} D^{-1}$ is complex symmetric with off-diagonals $\sqrt{u_r}$, and palindromicity of $u$ gives $J_{n-1} S J_{n-1} = S$. Because $S$ is tridiagonal with nonzero off-diagonals, $\ker(S - \lambda_0 I)$ is one-dimensional and invariant under $J_{n-1}$, so a nonzero eigenvector $w$ satisfies $J_{n-1} w = \pm w$. Forward recurrence implies $w_1 \neq 0$, hence $|w_{n-1}| = |w_1| > 0$. Setting $v = D^{-1}w$ gives $|v_{n-1}| = |v_1| > 0$ and $A_u^{(n-1)} v = \lambda_0 v$. Define $\psi_{nm} = 0$ and $\psi_{\mathrm{int}}^{(m)} = \alpha_m v$ with $\alpha_0 = 1$, $\alpha_m = \varepsilon_m (v_{n-1}/v_1) \alpha_{m-1}$. Then $|\alpha_m| = 1$, every internal equation holds, and at hub $nm$, $\psi_{nm+1} - \varepsilon_m \psi_{nm-1} = \alpha_m v_1 - \varepsilon_m \alpha_{m-1} v_{n-1} = 0$.

In both cases $\psi \in \ell^\infty(\mathbb{Z})$ satisfies $(H_c - \lambda_0 I)\psi = 0$ with uniform lower density $\sum_{j \in [M, M+n]} |\psi_j|^2 \ge c_0 > 0$. Multiplying by the tent cutoff $\chi_N(t) = \max(0, 1 - |t|/N)$ yields $\|(H_c - \lambda_0 I)(\chi_N\psi)\|_2 / \|\chi_N\psi\|_2 = O(N^{-1}) \to 0$, so $\nu(H_c - \lambda_0 I) = 0$ and $\lambda_0 \in \sigma(H_c)$. This proves (3).

**(4)** Suppose $p_k(\lambda) \in \Sigma$. If $q_u(\lambda) = 0$, then by (3) $\lambda \in Z(q_u) \subseteq \sigma(H_{\mathcal{L}_k(b^*)}) \subseteq \Sigma$. If $q_u(\lambda) \neq 0$, then by (2), $0 = \nu(H_{b^*} - p_k(\lambda)I) \ge |q_u(\lambda)|\,\nu(H_{b^*} - \lambda I)$, forcing $\nu(H_{b^*} - \lambda I) = 0$, i.e., $\lambda \in \Sigma$. Thus $p_k^{-1}(\Sigma) \subseteq \Sigma$ unconditionally.

**(5)** Taking complements in (4) and in $p^{-1}(P) \subseteq P$ (`arXiv:1509.00791`, (3.4)) gives $p(\mathbb{C}\setminus\Sigma) \subseteq \mathbb{C}\setminus\Sigma$ and $p(\mathbb{C}\setminus P) \subseteq \mathbb{C}\setminus P$. For any connected component $U$ of $\mathbb{C}\setminus P$, $p(U)$ is connected and contained in $\mathbb{C}\setminus P$, hence lies in a single component $V$; if $U \subseteq \mathbb{C}\setminus\Sigma$ then $p(U) \subseteq \mathbb{C}\setminus\Sigma$, and by the component dichotomy (`#325`, `hexagon:2612.08434v1`), $V \subseteq \mathbb{C}\setminus\Sigma$. For $P_m$ ($m \ge 2$), Corollary 5.6 of `arXiv:1509.00791` proves $K(P_m) \subseteq P$, so $U \subseteq \mathbb{C}\setminus K(P_m) = A_{P_m}(\infty)$. Pick any $z_0 \in U$; then $|P_m^r(z_0)| > 2$ for all sufficiently large $r \ge r_0$, placing $P_m^r(z_0) \in U_\infty$. Since $P_m^r(U)$ is connected in $\mathbb{C}\setminus P$, $P_m^r(U) \subseteq U_\infty$ for all $r \ge r_0$. $\square$

*(Remark on finite-period lifts.)* If $b$ is periodic of period $m$, then $\varepsilon_m = (-\sigma_u)^m (\prod_{j=1}^m b_j)\varepsilon_0$, so $\mathcal{L}_k(b)$ is periodic of period $nm$ (if $(-\sigma_u)^m \prod b_j = +1$) or $2nm$ (if $-1$). In `scripts/verify.py`, we verify (1) symbolically for all palindromes $n = 2,\dots,8$, verify (3) to $< 10^{-40}$ in 80-dps `flint.acb`, and verify (2) on Bloch matrices including the degree-18 and degree-19 polynomials of Theorem 4.

---

## Theorem 2 (Complete Periodic Heteroclinic Separation, Montel–Hurwitz Dichotomy, and Universal Projective Gap Inequality)

For $b \in \{\pm 1\}$ and $z \in \mathbb{C}$, define the transfer matrix $T_b(z) := \begin{pmatrix} z & -b \\ 1 & 0 \end{pmatrix}$ ($\det T_b = b$), and for a finite nonempty word $w = (b_1, \dots, b_m) \in \{\pm 1\}^+$, set $M_w(z) := T_{b_m}(z)\cdots T_{b_1}(z)$ ($\det M_w = \sigma_w = \prod b_j$). Note that $T_b(z)\binom{\psi_j}{\psi_{j-1}} = \binom{\psi_{j+1}}{\psi_j}$ encodes $(H_b - zI)\psi = 0$, and the induced Möbius action on $\widehat{\mathbb{C}} = \mathbb{CP}^1$ is $f_b(x) = z - b/x$.

For every $z \in \mathbb{C} \setminus P$ and every $w \in \{\pm 1\}^+$, $M_w(z)$ has no eigenvalue on the unit circle $\mathbb{T}$. Since $|\det M_w(z)| = 1$, $M_w(z)$ is strictly loxodromic with unique eigenvalues $\lambda_+(w, z), \lambda_-(w, z)$ satisfying $|\lambda_+| > 1 > |\lambda_-|$, corresponding to eigenvectors $u_+(w, z), u_-(w, z) \in \mathbb{C}^2\setminus\{0\}$ and projective fixed points $a_w(z), r_w(z) \in \widehat{\mathbb{C}}$ (attracting and repelling for $f_w$, respectively). Write $\mathcal{A}(z) := \{a_w(z) : w \in \{\pm 1\}^+\}$ and $\mathcal{R}(z) := \{r_w(z) : w \in \{\pm 1\}^+\}$.

**Statement.**

- **(2A) Cross-ratio trace identity and complete periodic heteroclinic separation.** For all $u, v \in \{\pm 1\}^+$, all $z \in \mathbb{C}\setminus P$, and all integers $p, q \ge 1$, letting $\lambda_\pm = \lambda_\pm(u, z)$, $\mu_\pm = \lambda_\pm(v, z)$, $u_\pm = u_\pm(u, z)$, $v_\pm = u_\pm(v, z)$,

$$
\operatorname{tr}\bigl(M_u(z)^p M_v(z)^q\bigr) = c_+(u, v; z)\bigl(\lambda_+^p\mu_+^q + \lambda_-^p\mu_-^q\bigr) + \bigl(1 - c_+(u, v; z)\bigr)\bigl(\lambda_+^p\mu_-^q + \lambda_-^p\mu_+^q\bigr),
$$

where

$$
c_+(u, v; z) := -\frac{\det(u_+, v_-)\det(u_-, v_+)}{\det(u_+, u_-)\det(v_+, v_-)}
$$

is holomorphic and takes values in $\mathbb{C} \setminus \{0\}$ on all of $\mathbb{C}\setminus P$. Consequently,

$$
a_u(z) \neq r_v(z) \qquad \forall u, v \in \{\pm 1\}^+,\; \forall z \in \mathbb{C}\setminus P.
$$

- **(2B) Montel normality and uniform Hurwitz dichotomy.** On every connected component $U$ of $\mathbb{C}\setminus P$, the three maps $\{r_+(z), r_-(z), r_{+-}(z)\}$ (and likewise $\{a_+(z), a_-(z), a_{+-}(z)\}$) are finite and strictly pairwise distinct everywhere on $U$. Hence $\mathcal{A}$ and $\mathcal{R}$ are normal families of holomorphic maps $U \to \mathbb{C}$ by Montel's theorem. Moreover, by Hurwitz's theorem, either $\overline{\mathcal{A}(z)} \cap \overline{\mathcal{R}(z)} = \emptyset$ for all $z \in U$, or there exist sequences $u_k, v_k \in \{\pm 1\}^+$ with $|u_k|, |v_k| \to \infty$ such that $d_{\mathrm{FS}}(a_{u_k}(z), r_{v_k}(z)) \to 0$ (equivalently $a_{u_k}(z) - r_{v_k}(z) \to 0$ away from any pole of the common limit) locally uniformly on $U$.

- **(2C) Universal spliced-vector projective gap inequality and closure-separation converse.** Define $d_{\mathrm{proj}}([x], [y]) := \min_{|\alpha|=1} \|\hat{x} - \alpha\hat{y}\|_2$ for unit representatives $\hat{x}, \hat{y} \in \mathbb{C}^2$, and write $K_A(z) := \overline{\mathcal{A}(z)}$, $K_R(z) := \overline{\mathcal{R}(z)}$ (closures in $\widehat{\mathbb{C}} = \mathbb{CP}^1$). For all $u, v \in \{\pm 1\}^+$ and all $z \in \mathbb{C}\setminus P$,

$$
d_{\mathrm{proj}}\bigl(a_u(z),\, r_v(z)\bigr) \ge \frac{\nu(H_{b^*} - zI)}{1 + \nu(H_{b^*} - zI)}, \qquad
\sin\angle\bigl(a_u(z),\, r_v(z)\bigr) \ge \frac{1}{\sqrt{2}}\,\frac{\nu(H_{b^*} - zI)}{1 + \nu(H_{b^*} - zI)}.
$$

Conversely, if $K_A(z) \cap K_R(z) = \emptyset$ at some $z \in \mathbb{C}\setminus P$, then the transfer semigroup satisfies uniform exponential growth $\|M_w(z)\|_2 \ge c\lambda^{|w|}$ for all $w \in \{\pm 1\}^+$ (some $c > 0$, $\lambda > 1$, so $\check{\rho}(T_+, T_-) \ge \lambda > 1$) and hence $z \notin \Sigma$. Consequently, on every connected component $U$ of $\mathbb{C}\setminus P$: if $U \subseteq \Sigma\setminus P$ is a filled component, then $K_A(z) \cap K_R(z) \neq \emptyset$ at every $z \in U$ (with $d_{\mathrm{FS}}(a_{u_k}, r_{v_k}) \to 0$ locally uniformly on $U$ by (2B)); whereas if $U \subseteq \mathbb{C}\setminus\Sigma$ is a resolvent component, then $K_A(z)$ and $K_R(z)$ are strictly separated at every $z \in U$ by the positive gap $\nu(H_{b^*} - zI)/(1 + \nu(H_{b^*} - zI))$.

### Proof of Theorem 2

**(2A)** Writing $M_u^p = P_u \operatorname{diag}(\lambda_+^p, \lambda_-^p) P_u^{-1}$ with $P_u = [u_+\; u_-]$ and $M_v^q = P_v \operatorname{diag}(\mu_+^q, \mu_-^q) P_v^{-1}$ with $P_v = [v_+\; v_-]$, cyclicity of the trace yields $\operatorname{tr}(M_u^p M_v^q) = \operatorname{tr}(\operatorname{diag}(\lambda_+^p, \lambda_-^p) S \operatorname{diag}(\mu_+^q, \mu_-^q) S^{-1})$ with $S = P_u^{-1} P_v$. Directly computing the diagonal entries of $S$ and $S^{-1}$ gives $S_{11} (S^{-1})_{11} = S_{22} (S^{-1})_{22} = \frac{\det(v_+, u_-)\det(u_+, v_-)}{\det(u_+, u_-)\det(v_+, v_-)} = c_+(u, v; z)$ and $S_{12}(S^{-1})_{21} = S_{21}(S^{-1})_{12} = \frac{\det(u_+, v_+)\det(u_-, v_-)}{\det(u_+, u_-)\det(v_+, v_-)} = 1 - c_+(u, v; z)$ (Plücker identity). Note that $c_+(u, v; z)$ is invariant under nonzero rescaling of $u_\pm, v_\pm$, and since $|\lambda_+| > 1 > |\lambda_-|$ and $|\mu_+| > 1 > |\mu_-|$ distinguish the eigenspaces globally on $\mathbb{C}\setminus P$, $c_+(u, v; z)$ is single-valued, holomorphic, and finite on $\mathbb{C}\setminus P$.

We next show $c_+(u, v; z)$ cannot vanish identically on any nonempty open set $U \subseteq \mathbb{C}\setminus P$. Suppose for contradiction that $c_+(u, v; z) \equiv 0$ on $U$. Then either $a_u(z) \equiv r_v(z)$ or $r_u(z) \equiv a_v(z)$ on $U$; by exchanging $u$ and $v$ if needed, assume $a_u(z) \equiv r_v(z)$ on $U$. Write $M_w(z) = \begin{pmatrix} p_w & q_w \\ r_w & s_w \end{pmatrix}$; note that $r_w(z)$ is monic of degree $|w| - 1 \ge 0$, so $r_w \not\equiv 0$, and the finite fixed-point polynomial is $\mathrm{fp}_w(x, z) = r_w(z) x^2 + (s_w(z) - p_w(z)) x - q_w(z)$, with discriminant $\Delta_w(z) = (\operatorname{tr} M_w(z))^2 - 4\sigma_w$. Since $\mathrm{fp}_u$ and $\mathrm{fp}_v$ share the algebraic branch $a_u(z) = r_v(z)$ on $U$, their monic gcd $g(x, z) \in \mathbb{C}(z)[x]$ has degree $1$ or $2$.
- If $\deg_x g = 1$, then $a_u(z) \in \mathbb{C}(z)$ is rational, so $\lambda_+(u, z) = r_u(z) a_u(z) + s_u(z) \in \mathbb{C}(z)$, which implies $\Delta_u(z) = Q(z)^2$ for some $Q \in \mathbb{C}[z]$. Then $(\operatorname{tr} M_u - Q)(\operatorname{tr} M_u + Q) = 4\sigma_u \in \{\pm 4\}$, forcing $\operatorname{tr} M_u(z)$ to be constant — impossible because $\operatorname{tr} M_u(z)$ is monic of degree $|u| \ge 1$.
- If $\deg_x g = 2$, then $\mathrm{fp}_u$ and $\mathrm{fp}_v$ are proportional in $\mathbb{C}(z)[x]$, so the unordered fixed-point pairs $\{a_u(z), r_u(z)\}$ and $\{a_v(z), r_v(z)\}$ coincide for all $z$ outside finitely many points. For $|z| \ge 3$, $f_b(\{|x| \ge 2\}) \subseteq \{|x| \ge |z| - \tfrac12 \ge 2.5\}$ and $f_b^{-1}(\{|x| \le \tfrac12\}) \subseteq \{|x| \le (|z| - \tfrac12)^{-1} \le 0.4\}$, so $|a_w(z)| \ge 2$ and $|r_w(z)| \le \tfrac12$ for every $w \in \{\pm 1\}^+$. Hence $a_u(z) = a_v(z)$ for all $|z| \ge 3$. Expanding $a_u(z) = f_{u_{|u|}}(f_{u_{|u|-1}}(\cdots)) = z - u_{|u|}/z + O(z^{-3})$ uniquely determines the last letter $u_{|u|} = v_{|v|}$; applying $f_{u_{|u|}}^{-1}$ and iterating yields identical infinite backward-periodic sequences, so $u^{|v|} = v^{|u|}$. Thus $M_u(z)^{|v|} = M_v(z)^{|u|}$ identically on $\mathbb{C}$. On $U$, the attracting eigenvector of $M_u(z)$ therefore equals the attracting eigenvector of $M_v(z)$, giving $a_u(z) = a_v(z) \neq r_v(z)$, contradiction.

Finally, suppose $c_+(u, v; z_0) = 0$ at some $z_0 \in \mathbb{C}\setminus P$. Since $c_+(u, v; z) \not\equiv 0$ near $z_0$, choose $\delta > 0$ such that $\overline{D(z_0, \delta)} \subset \mathbb{C}\setminus P$ and $m_\delta := \min_{|z-z_0|=\delta} |c_+(u, v; z)| > 0$. Set $M_\delta := \max_{|z-z_0|=\delta} |1 - c_+(u, v; z)|$ and $\alpha := \min_{|z-z_0|=\delta} \min(|\lambda_+(z)|, |\mu_+(z)|) > 1$. Applying the trace identity with $p = q$ gives, on $\partial D(z_0, \delta)$,

$$
\bigl|\operatorname{tr}(M_{u^p v^p}(z)) - c_+(z)\lambda_+^p\mu_+^p\bigr|
\le |c_+(z)\lambda_+^p\mu_+^p|\left(\alpha^{-4p} + \frac{2 M_\delta}{m_\delta}\alpha^{-2p}\right)
< |c_+(z)\lambda_+^p\mu_+^p|
$$

for all sufficiently large $p$. By Rouché's theorem, $\operatorname{tr}(M_{u^p v^p}(z))$ has a zero $z_* \in D(z_0, \delta)$ (since $c_+(z_0)\lambda_+(z_0)^p\mu_+(z_0)^p = 0$). Because $0 \in [-2, 2] \cap i[-2, 2]$, $M_{u^p v^p}(z_*)$ has eigenvalues $\pm i$ (if $\det = +1$) or $\pm 1$ (if $\det = -1$), so $z_* \in \sigma(H_{u^p v^p}) \subseteq P$, contradicting $D(z_0, \delta) \subset \mathbb{C}\setminus P$.

**(2B)** We compute explicitly $M_+[1,0] = 1$, $M_-[1,0] = 1$, $M_{+-}[1,0] = z$ (and $0 \in \overline{\mathbb{D}} \subseteq P$, so $z \neq 0$ on $\mathbb{C}\setminus P$). Thus $r_+, r_-, r_{+-}, a_+, a_-, a_{+-}$ are all finite on $\mathbb{C}\setminus P$. Their fixed-point polynomials are $\mathrm{fp}_+ = x^2 - zx + 1$, $\mathrm{fp}_- = x^2 - zx - 1$, and $\mathrm{fp}_{+-} = zx^2 - (z^2 + 2)x + z$, with constant nonzero resultants $\operatorname{Res}_x(\mathrm{fp}_+, \mathrm{fp}_-) = 4$, $\operatorname{Res}_x(\mathrm{fp}_+, \mathrm{fp}_{+-}) = 4$, and $\operatorname{Res}_x(\mathrm{fp}_-, \mathrm{fp}_{+-}) = -4$. Hence $\{r_+, r_-, r_{+-}\}$ (and likewise $\{a_+, a_-, a_{+-}\}$) are pairwise distinct everywhere on $\mathbb{C}\setminus P$. Applying a Möbius map sending $(r_+, r_-, r_{+-}) \mapsto (0, 1, \infty)$ (locally on any simply connected patch, or globally on $U$), part (2A) shows $\mathcal{A}$ omits $\{0, 1, \infty\}$ and is therefore normal by Montel's theorem; symmetrically $\mathcal{R}$ is normal.

If $\overline{\mathcal{A}(z_0)} \cap \overline{\mathcal{R}(z_0)} \neq \emptyset$ at some $z_0 \in U$, pick $u_k, v_k \in \{\pm 1\}^+$ with $d_{\mathrm{FS}}(a_{u_k}(z_0), r_{v_k}(z_0)) \to 0$. Passing to locally uniformly convergent subsequences $a_{u_k} \to a$, $r_{v_k} \to r$ on $U$ (in the spherical metric, allowing the constant limit $\infty$), we have $a(z_0) = r(z_0)$. Since $a_{u_k}(z) \neq r_{v_k}(z)$ for all $z \in U$ by (2A), Hurwitz's theorem (applied in a local affine chart $w$ or $1/w$ near $a(z_0)$) forces $a(z) \equiv r(z)$ identically on $U$. Thus $d_{\mathrm{FS}}(a_{u_k}, r_{v_k}) \to 0$ locally uniformly on $U$ (and $|u_k|, |v_k| \to \infty$, since no fixed finite pair can coincide at $z_0$).

**(2C)** Fix $u, v \in \{\pm 1\}^+$ and $z \in \mathbb{C}\setminus P$. Choose unit eigenvectors $\xi, \eta \in \mathbb{C}^2$ with $M_u(z)\xi = \lambda_+(u, z)\xi$ and $M_v(z)\eta = \lambda_-(v, z)\eta$, phased so that $\langle\xi, \eta\rangle \ge 0$, so $\|\xi - \eta\|_2 = d_{\mathrm{proj}}(a_u(z), r_v(z))$. Form the spliced sequence $b \in X$ repeating $u$ for all $j \le 0$ (ending with $b_0 = u_{|u|}$) and repeating $v$ for all $j \ge 1$ (starting with $b_1 = v_1$). Define $\psi^{(L)}_j$ for $j \le 1$ by backward propagation from $\binom{\psi^{(L)}_1}{\psi^{(L)}_0} = \xi$ (which decays exponentially as $j \to -\infty$ since $|\lambda_+(u, z)|^{-1} < 1$), and define $\psi^{(R)}_j$ for $j \ge 0$ by forward propagation from $\binom{\psi^{(R)}_1}{\psi^{(R)}_0} = \eta$ (which decays exponentially as $j \to +\infty$ since $|\lambda_-(v, z)| < 1$). Define $\psi \in \ell^2(\mathbb{Z})$ by $\psi_j := \psi^{(L)}_j$ ($j \le 0$) and $\psi_j := \psi^{(R)}_j$ ($j \ge 1$). Then $((H_b - zI)\psi)_j = 0$ for every $j \notin \{0, 1\}$, while at $j = 0$ the residual is $\psi^{(R)}_1 - \psi^{(L)}_1 = \eta_1 - \xi_1$ and at $j = 1$ it is $b_1(\psi^{(L)}_0 - \psi^{(R)}_0) = b_1(\xi_0 - \eta_0)$. Hence

$$
\|(H_b - zI)\psi\|_2 = \|\xi - \eta\|_2 = d_{\mathrm{proj}}\bigl(a_u(z), r_v(z)\bigr).
$$

When $d := d_{\mathrm{proj}}(a_u(z), r_v(z)) < 1$, the triangle inequality gives $\|\psi\|_2 \ge \sqrt{|\eta_1|^2 + |\xi_0|^2} \ge \|\xi\|_2 - \|\xi - \eta\|_2 = 1 - d$, so $\nu(H_{b^*} - zI) \le \nu(H_b - zI) \le d/(1 - d)$, rearranging to $d \ge \nu(H_{b^*} - zI)/(1 + \nu(H_{b^*} - zI))$. When $d \ge 1$, the inequality holds trivially since $\nu/(1+\nu) < 1$. Finally, $\sin\angle(\xi, \eta) = \sqrt{1 - |\langle\xi,\eta\rangle|^2} = \sqrt{1 - (1 - d^2/2)^2} \ge d/\sqrt{2}$ yields the angular bound.

We now prove the converse: if $K_A(z_0) \cap K_R(z_0) = \emptyset$ at some $z_0 \in \mathbb{C}\setminus P$, then $z_0 \notin \Sigma$.

*Step 1 (Invariance of $K_A$ and $K_R$).* We first prove that $f_b(a_u(z)) \neq r_u(z)$ for all $b \in \{\pm 1\}$, all $u \in \{\pm 1\}^+$, and all $z \in \mathbb{C}\setminus P$. Write $T_b(z)$ in the eigenbasis $\{u_+, u_-\}$ of $M_u(z)$ (eigenvalues $|\lambda_+| > 1 > |\lambda_-|$) as $\begin{pmatrix}\alpha & \beta \\ \gamma & \delta\end{pmatrix}$, where $\alpha(z) = \det(T_b u_+, u_-)/\det(u_+, u_-)$ is basis-independent, holomorphic, and finite on $\mathbb{C}\setminus P$, satisfies $\alpha\delta - \beta\gamma = \det T_b = b \in \{\pm 1\}$, and vanishes precisely when $f_b(a_u(z)) = r_u(z)$. Suppose $\alpha(z) \equiv 0$ on some nonempty open set $U \subseteq \mathbb{C}\setminus P$, so $f_b(a_u(z)) \equiv r_u(z)$ on $U$. Writing $M_u = \begin{pmatrix}p_u & q_u \\ r_u & s_u\end{pmatrix}$ (note $q_u(z) = -u_1 z^{|u|-1} + \dots \not\equiv 0$ by induction on $|u|$), substituting $x = f_b^{-1}(y) = b/(z - y)$ into $\mathrm{fp}_u(x, z) = 0$ yields the degree-$2$ polynomial $\widetilde{\mathrm{fp}}(y, z) := r_u b^2 + (s_u - p_u)b(z - y) - q_u(z - y)^2$ (with roots $f_b(a_u(z))$ and $f_b(r_u(z))$), which shares the root $r_u(z)$ with $\mathrm{fp}_u(y, z)$ on $U$. Their monic gcd $g \in \mathbb{C}(z)[y]$ cannot have degree $1$, as that would make $r_u(z) \in \mathbb{C}(z)$ and hence $\Delta_u(z)$ a square in $\mathbb{C}[z]$, ruled out in (2A). Thus $\deg_y g = 2$, so $\{f_b(a_u(z)), f_b(r_u(z))\} = \{a_u(z), r_u(z)\}$ outside finitely many $z$. For $|z| \ge 3$, $|a_u(z)| \ge 2$ and $|r_u(z)| \le \tfrac12$, while $|f_b(a_u(z))| = |z - b/a_u(z)| \ge 2.5 > \tfrac12$, forcing $f_b(a_u(z)) = a_u(z)$ for all $|z| \ge 3$. Thus $a_u(z)$ solves $\mathrm{fp}_b(x, z) = 0$, so the continued-fraction uniqueness in (2A) applied to $(u, b)$ yields $u = b^{|u|}$, whence $f_b(a_u) = f_b(a_b) = a_b \neq r_b = r_u$ on $U$, contradiction. Hence the zeros of $\alpha$ are isolated. If $\alpha(z_1) = 0$ at some $z_1 \in \mathbb{C}\setminus P$, choose $\delta > 0$ with $\overline{D(z_1, \delta)} \subset \mathbb{C}\setminus P$ and $m_\delta := \min_{\partial D} |\alpha(z)|^2 > 0$. Computing the trace of the valid periodic word $(u^p b)^2$ (matrix $(T_b M_u^p)^2$, $\det = +1$) gives

$$
\operatorname{tr}\bigl((T_b M_u^p)^2\bigr) = \alpha^2 \lambda_+^{2p} + 2\beta\gamma(\lambda_+\lambda_-)^p + \delta^2 \lambda_-^{2p}.
$$

At $z_1$, $\alpha(z_1) = 0$ implies $\beta(z_1)\gamma(z_1) = -b \in \{\pm 1\}$, while on $\partial D(z_1, \delta)$, $|2\beta\gamma(\lambda_+\lambda_-)^p + \delta^2\lambda_-^{2p}|$ is uniformly bounded as $p \to \infty$ whereas $|\alpha^2\lambda_+^{2p}| \ge m_\delta (\min_{\partial D}|\lambda_+|)^{2p} \to \infty$. By Rouché's theorem, $\operatorname{tr}(M_{(u^p b)^2})$ has a zero $z_* \in D(z_1, \delta)$, so $z_* \in \sigma(H_{(u^p b)^2}) \subseteq P$, contradiction. Thus $\alpha(z) \neq 0$ for all $z \in \mathbb{C}\setminus P$.

Fix $z_0 \in \mathbb{C}\setminus P$, $u \in \{\pm 1\}^+$, and $b \in \{\pm 1\}$. In the basis $\{u_+, u_-\}$, $\lambda_+^{-k} T_b M_u^k \to \begin{pmatrix}\alpha & 0 \\ \gamma & 0\end{pmatrix}$ as $k \to \infty$; since $\alpha \neq 0$, this rank-$1$ limit has simple nonzero eigenvalue $\alpha$ with eigenvector $T_b u_+$, so the attracting fixed point $a_{u^k b}(z_0)$ of $M_{u^k b} = T_b M_u^k$ converges to $[T_b u_+] = f_b(a_u(z_0)) \in K_A(z_0)$. Likewise, $T_b^{-1} = b\begin{pmatrix}\delta & -\beta \\ -\gamma & \alpha\end{pmatrix}$ yields $\lambda_-^k T_b^{-1} M_u^{-k} \to b\begin{pmatrix}0 & -\beta \\ 0 & \alpha\end{pmatrix}$; since $b\alpha \neq 0$, the attracting fixed point of $M_{b u^k}^{-1} = T_b^{-1} M_u^{-k}$ (namely $r_{b u^k}(z_0)$) converges to $[T_b^{-1} u_-] = f_b^{-1}(r_u(z_0)) \in K_R(z_0)$. By continuity of $f_b$ and $f_b^{-1}$ on $\widehat{\mathbb{C}}$, taking closures gives $f_b(K_A(z_0)) \subseteq K_A(z_0)$ and $f_b^{-1}(K_R(z_0)) \subseteq K_R(z_0)$ for both $b \in \{\pm 1\}$.

*Step 2 (Hyperbolic contraction and uniform exponential growth).* Now assume $K_A(z_0) \cap K_R(z_0) = \emptyset$, and write $K_A := K_A(z_0)$, $K_R := K_R(z_0)$, $f_b := f_b(z_0)$, $T_b := T_b(z_0)$. Set $\Omega := \widehat{\mathbb{C}} \setminus K_R$. Since $f_b^{-1}(K_R) \subseteq K_R$, we have $f_b(\Omega) \subseteq \Omega$ for both $b \in \{\pm 1\}$. By (2B), $K_R$ contains the three distinct points $\{r_+, r_-, r_{+-}\}$, so for every connected component $V$ of $\Omega$, $\widehat{\mathbb{C}} \setminus V \supseteq K_R$ omits at least three points; by the uniformization theorem, $V$ carries a unique complete Poincaré hyperbolic metric $\rho_V$. Since $K_A \subset \Omega$ is compact and the components of $\Omega$ are pairwise disjoint open sets, only finitely many components $V_1, \dots, V_M$ meet $K_A$.

We claim that for no component $V_i$ and no nonempty word $c \in \{\pm 1\}^+$ can $f_c(V_i) = V_i$. Indeed, if $f_c(V_i) = V_i$, pick any $y \in V_i \cap K_A$; then $y \neq r_c$ (since $r_c \in K_R$ and $K_A \cap K_R = \emptyset$), and by invariance $f_c^n(y) \in V_i \cap K_A$ for all $n \ge 0$. As $f_c$ is loxodromic, $f_c^n(y) \to a_c \in K_A$. Since $\partial V_i \subseteq K_R$ is disjoint from $K_A$, we have $a_c \in V_i$. Thus $f_c : V_i \to V_i$ is a biholomorphism fixing $a_c \in V_i$, so Schwarz–Pick applied to $f_c$ and $f_c^{-1}$ gives $|f_c'(a_c)| = 1$ (in a local coordinate at $a_c$), contradicting $|f_c'(a_c)| = |\lambda_-(c)/\lambda_+(c)| < 1$.

Now take any $x \in K_A$ and any word $w = (b_1, \dots, b_{M+1})$ of length $M + 1$. Set $x_0 := x$, $x_t := f_{b_t}(x_{t-1}) \in K_A$, and let $V^{(t)} \in \{V_1, \dots, V_M\}$ be the unique component containing $x_t$; since $f_{b_t}(V^{(t-1)})$ is connected in $\Omega$ and contains $x_t$, we have $f_{b_t}(V^{(t-1)}) \subseteq V^{(t)}$. By the pigeonhole principle, there exist $0 \le i < j \le M+1$ with $V^{(i)} = V^{(j)}$. Setting $c := (b_{i+1}, \dots, b_j)$, we have $f_c(V^{(i)}) \subsetneq V^{(i)}$ strictly. Lifting $f_c$ to the holomorphic universal cover $\pi : \mathbb{D} \to V^{(i)}$ yields a holomorphic map $\tilde{f} : \mathbb{D} \to \mathbb{D}$ that is not surjective (else $f_c(V^{(i)}) = \pi(\tilde{f}(\mathbb{D})) = V^{(i)}$), hence not an automorphism of $\mathbb{D}$; by the strict Schwarz–Pick lemma, $\|df_c(x_i)\|_{\rho_\Omega} = \|d\tilde{f}(\zeta_0)\|_{\rho_{\mathbb{D}}} < 1$. As every other step satisfies $\|df_{b_t}(x_{t-1})\|_{\rho_\Omega} \le 1$, the chain rule yields $\|df_w(x)\|_{\rho_\Omega} < 1$. By compactness of $K_A$ and finiteness of $\{\pm 1\}^{M+1}$,

$$
\kappa := \max_{|w|=M+1} \max_{x \in K_A} \|df_w(x)\|_{\rho_\Omega} < 1.
$$

Equip $\widehat{\mathbb{C}}$ with the Fubini–Study metric $ds_{\mathrm{FS}} = |dw|/(1+|w|^2) = |v_1 dv_2 - v_2 dv_1|/\|v\|_2^2$ ($x = [v]$). Since $|\det M_w| = 1$, for every unit $v \in \mathbb{C}^2$ we have the exact identity $\|df_w([v])\|_{\mathrm{FS}} = \|M_w v\|_2^{-2}$. Write $\rho_\Omega = \phi\,ds_{\mathrm{FS}}$; because $\phi$ is continuous and strictly positive on $\bigcup_{i=1}^M V_i \supset K_A$, there exist $0 < c_1 \le c_2 < \infty$ with $c_1 \le \phi(x) \le c_2$ on $K_A$. For any word $w$ of length $k(M+1)$ and any $x = [v] \in K_A$ ($\|v\|_2 = 1$), since $f_w(x) \in K_A$,

$$
\frac{c_1}{c_2}\,\frac{1}{\|M_w v\|_2^2} \le \frac{\phi(f_w(x))}{\phi(x)}\|df_w(x)\|_{\mathrm{FS}} = \|df_w(x)\|_{\rho_\Omega} \le \kappa^k,
$$

whence $\|M_w\|_2 \ge \|M_w v\|_2 \ge \sqrt{c_1/c_2}\,\kappa^{-k/2}$. Writing any $w \in \{\pm 1\}^m$ as $m = k(M+1) + r$ ($0 \le r \le M$) and letting $M_1 = \max_{b=\pm 1}\|T_b\|_2$ gives $\|M_w\|_2 \ge c\lambda^m$ for all $w \in \{\pm 1\}^+$, with $\lambda := \kappa^{-1/(2(M+1))} > 1$ and $c := \sqrt{c_1/c_2}\,M_1^{-M} > 0$.

*Step 3 (Conclusion $z_0 \notin \Sigma$).* Suppose for contradiction that $z_0 \in \Sigma$. By the bounded-solution lemma (`arXiv:1003.3946`, or Fang 2026 Lemma 2.2), there exist $b \in X$ and $\psi \in \ell^\infty(\mathbb{Z})$ with $\|\psi\|_\infty = |\psi_0| = 1$ solving $(H_b - z_0 I)\psi = 0$. Set $v_j := \binom{\psi_j}{\psi_{j-1}}$ ($1 \le \|v_j\|_2 \le \sqrt{2}$), $A_n := T_{b_n}\cdots T_{b_1}$, and $B_n := T_{b_0}\cdots T_{b_{1-n}}$, so $A_n v_0 = v_n$ and $B_n^{-1} v_0 = v_{-n}$ for all $n \ge 1$. Write SVDs $A_n = U_n \operatorname{diag}(\sigma_n, \sigma_n^{-1}) V_n^*$ and $B_n = \tilde{U}_n \operatorname{diag}(\tau_n, \tau_n^{-1}) \tilde{V}_n^*$. By Step 2, $\sigma_n = \|A_n\|_2 \ge c\lambda^n \to \infty$ and $\tau_n = \|B_n\|_2 \ge c\lambda^n \to \infty$. Passing to a subsequence, let $[U_n e_1] \to p$, $[V_n e_2] \to q$, $[\tilde{U}_n e_1] \to \tilde{p}$, $[\tilde{V}_n e_2] \to \tilde{q}$ in $\widehat{\mathbb{C}}$. For any $y = [s] \in K_A \setminus \{q\}$ (nonempty since $|K_A| \ge 3$), $|\langle V_n e_1, s\rangle|$ stays bounded away from $0$, so $A_n s = \sigma_n \langle V_n e_1, s\rangle (U_n e_1 + O(\sigma_n^{-2})) \to p$; since $f_{A_n}(K_A) \subseteq K_A$ and $K_A$ is closed, $p \in K_A$. Symmetrically, $B_n$ gives $\tilde{p} \in K_A$ and $A_n^{-1}, B_n^{-1}$ give $q, \tilde{q} \in K_R$. Finally, $\sqrt{2} \ge \|v_n\|_2 = \|A_n v_0\|_2 \ge \sigma_n |\langle V_n e_1, v_0\rangle|$ implies $\langle V_n e_1, v_0\rangle \to 0$ and thus $[v_0] = q \in K_R$, while $\sqrt{2} \ge \|v_{-n}\|_2 = \|B_n^{-1} v_0\|_2 \ge \tau_n |\langle \tilde{U}_n e_2, v_0\rangle|$ implies $\langle \tilde{U}_n e_2, v_0\rangle \to 0$ and thus $[v_0] = \tilde{p} \in K_A$. Hence $[v_0] \in K_A \cap K_R$, contradicting $K_A \cap K_R = \emptyset$. Therefore $z_0 \notin \Sigma$.

Combining this converse with (2B) and the gap inequality yields the full dichotomy on every connected component of $\mathbb{C}\setminus P$. $\square$

---

## Theorem 3 (Certified Projective Multicone Resolvent Bound)

Fix $z \in \mathbb{C}$, write $T_b := T_b(z)$ and $M_1 := \max_{b=\pm 1} \|T_b\|_2 = \sqrt{\tfrac12\bigl(|z|^2 + 2 + \sqrt{(|z|^2 + 2)^2 - 4}\bigr)}$ (note $\|T_b^{-1}\|_2 = \|T_b\|_2 = M_1$ since $|\det T_b| = 1$). Let $C = \bigcup_{i=1}^K \overline{D(c_i, r_i)} \subset \mathbb{C}\setminus\{0\}$ be a finite union of closed disks with $r_i > 0$, and let $C' := \{z - w : w \in C\}$.

**Statement.** Suppose there exist a transition map $\tau : \{1,\dots,K\} \times \{\pm 1\} \to \{1,\dots,K\}$, an integer $q \ge 1$, and a constant $\mu > 1$ such that:
1. *(Strict 1-step forward invariance.)* For all $i \in \{1,\dots,K\}$ and $b \in \{\pm 1\}$, $f_b(\overline{D(c_i, r_i)}) \subset D(c_{\tau(i,b)}, r_{\tau(i,b)})$.
2. *(Strict separation.)* $C \cap C' = \emptyset$, so $\delta_0 := \inf_{w \in C, w' \in C'} \sin\angle(\binom{w}{1}, \binom{w'}{1}) > 0$.
3. *(Uniform $q$-step expansion.)* For all $i \in \{1,\dots,K\}$ and all words $\omega \in \{\pm 1\}^q$,

$$
\min_{w \in \overline{D(c_i, r_i)}} \frac{\|T_\omega\binom{w}{1}\|_2}{\|\binom{w}{1}\|_2} \ge \mu, \qquad
\min_{w' \in \overline{D(z - c_i, r_i)}} \frac{\|T_\omega^{-1}\binom{w'}{1}\|_2}{\|\binom{w'}{1}\|_2} \ge \mu.
$$

Then the lower spectral radius satisfies $\check{\rho}(T_+, T_-) \ge \mu^{1/q} > 1$, the operator $H_b - zI$ is invertible on $\ell^2(\mathbb{Z})$ for **every** $b \in X$ with the uniform bound

$$
\|(H_b - zI)^{-1}\|_2 \le \frac{1}{\delta_0}\left(M_1 + \frac{1 + M_1}{1 - \mu^{-1}}\sum_{r=0}^{q-1} M_1^r\right) =: M(z; C, q, \mu),
$$

and consequently the open disk $D(z, 1/M)$ lies entirely in $\mathbb{C}\setminus\Sigma$.

### Proof of Theorem 3

Observe that $f_b^{-1}(z - w) = b/w = z - (z - b/w) = z - f_b(w)$, so condition (1) automatically implies strict 1-step backward invariance $f_b^{-1}(C') \subset \operatorname{int}(C')$ for both $b \in \{\pm 1\}$. Writing $\widehat{C} := \{\alpha\binom{w}{1} : w \in C, \alpha \in \mathbb{C}\}$ and $\widehat{C}' := \{\alpha\binom{w'}{1} : w' \in C', \alpha \in \mathbb{C}\}$, fix any $b \in X$ and $k \in \mathbb{Z}$. By nested compactness of nonempty forward/backward images, choose unit vectors $\xi_k \in \bigcap_{s\ge 1} T_{b_{k-1}\cdots b_{k-s}}\widehat{C}$ and $\eta_{k+1} \in \bigcap_{s\ge 1} T_{b_{k+s}\cdots b_{k+1}}^{-1}\widehat{C}'$, and propagate them to $\xi_j \in \widehat{C}$ and $\eta_j \in \widehat{C}'$ along $b$ (so $T_{b_k}\xi_k = c_k \xi_{k+1}$ with $|c_k| \ge M_1^{-1}$). By (2), $|\det(\eta_{k+1}, \xi_{k+1})| = \sin\angle(\eta_{k+1}, \xi_{k+1}) \ge \delta_0$.

Solve $\alpha \eta_{k+1} - (\beta c_k)\xi_{k+1} = \binom{1}{0}$ by Cramer's rule, obtaining $|\alpha| \le 1/\delta_0$, $|\beta c_k| \le 1/\delta_0$, and $|\beta| \le M_1/\delta_0$. Define the Green's column $G_b(\cdot, k)$ by $\binom{G_b(j+1,k)}{G_b(j,k)} := \alpha T_{b_j\cdots b_{k+1}}\eta_{k+1}$ for $j \ge k+1$ (with value $\alpha\eta_{k+1}$ at $j = k$) and $\binom{G_b(j+1,k)}{G_b(j,k)} := \beta T_{b_{j+1}}^{-1}\cdots T_{b_{k-1}}^{-1}\xi_k$ for $j \le k-1$ (with value $\beta\xi_k$ at $j = k-1$). Note that $G_b(k, k)$ matches consistently by the first and second coordinates of $\alpha\eta_{k+1} - \beta T_{b_k}\xi_k = \binom{1}{0}$, and $((H_b - zI)G_b(\cdot, k))_j = \delta_{j, k}$ for all $j \in \mathbb{Z}$. Condition (3) gives, for $s = mq + r$ ($m \ge 0$, $0 \le r < q$),

$$
|G_b(k + 1 + s, k)| \le \frac{M_1^r}{\delta_0}\mu^{-m}, \qquad
|G_b(k - s, k)| \le \frac{M_1^{r+1}}{\delta_0}\mu^{-m} \quad (s \ge 1), \qquad
|G_b(k, k)| \le \frac{M_1}{\delta_0}.
$$

Summing over $j$ gives $\sup_k \sum_j |G_b(j, k)| \le M$; the same bound depends only on $|j - k|$ and hence also bounds $\sup_j \sum_k |G_b(j, k)| \le M$. By Schur's test, $G_b$ is bounded on $\ell^2(\mathbb{Z})$ with norm $\le M$, defines a two-sided inverse $(H_b - zI)^{-1}$ (by the same decay bound on $H_b^*$), and Neumann series places $D(z, 1/M) \subset \mathbb{C}\setminus\Sigma$. For any word $w$ of length $mq + r$, evaluating on any unit vector in $\widehat{C}$ yields $\|T_w\|_2 \ge \mu^m M_1^{-r}$, hence $\check{\rho}(T_+, T_-) \ge \mu^{1/q} > 1$. $\square$

In `scripts/verify.py`, we verify conditions (1)–(3) rigorously in 80-dps `python-flint` (`arb`/`acb`) ball arithmetic (using exact closed-form Möbius disk images and direct Arb box coverings with zero Lipschitz approximation) at interior points of the numerical-range diamond including $z = 0.55 + 1.35i$, $z = 0.70 + 1.20i$, and $z = 0.70 + 1.15i$ ($|\mathrm{Re}\,z| + |\mathrm{Im}\,z| \in \{1.85, 1.90\} < 2$), and cross-check the exterior 1-disk cone at $z = 2.5$ in ISO C++17.

---

## Theorem 4 (Exhaustive Degree $\le 20$ Scan and Rigorous Certification of the Degree-18 and Degree-19 Attracting Fixed Points)

In Lemma 5.1 of `arXiv:1509.00791` (p. 23), Chandler–Wilde & Hagger rigorously certified the degree-18 polynomial $p_{k_{18}} \in \mathcal{S}$ with an attracting fixed point $x_{18}^* \in (1.215, 1.216)$ outside $\overline{\mathbb{D}}$ (disproving $K(p) \subseteq \overline{U(p)}$) and remarked without proof or explicit vector $k$: *"Numerical results suggest that amongst the polynomials $p \in \mathcal{S}$ of degree $\le 20$, there is only one other similar counterexample of a polynomial with an attracting fixed point outside the unit disk, the other example of degree 19."*

**Statement.**
1. The exact degree-18 palindrome $u_{18} = (1, -1, 1, 1, 1, -1, 1, -1, -1, 1, -1, 1, 1, 1, -1, 1)$ ($k_{18} = u_{18} \mathbin{\Vert} (-1, 1)$) reproduces Lemma 5.1's polynomial $\lambda^{18} - 4\lambda^{16} + 5\lambda^{14} - 4\lambda^{12} + 7\lambda^{10} - 8\lambda^8 + 6\lambda^6 - 4\lambda^4 + \lambda^2$, certified in 80-dps Arb (and independently in C++17 `std::nextafter` intervals) to possess a unique real attracting fixed point $x_{18}^* \in (1.21544, 1.215441)$ (bracketed to half-width $10^{-35}$ in Arb) with $|p'_{k_{18}}(x_{18}^*)| < 1$ (value $\approx -0.690138$).
2. The exact degree-19 palindrome $u_{19} = (1, -1, 1, 1, 1, -1, 1, 1, 1, 1, 1, -1, 1, 1, 1, -1, 1)$ ($k_{19} = u_{19} \mathbin{\Vert} (-1, 1)$) defines an odd polynomial $p_{k_{19}} \in \mathcal{S}$ certified in 80-dps Arb (and independently in C++17 outward-rounded intervals) to possess a symmetric pair of real attracting fixed points $\pm x_{19}^*$ with $x_{19}^* \in (1.1560848, 1.1560850)$ (bracketed to $10^{-35}$ in Arb) and $|p'_{k_{19}}(\pm x_{19}^*)| < 1$ (value $\approx -0.958486$). Furthermore, its negated partner $p_{-k_{19}}(\lambda) = i p_{k_{19}}(i\lambda)$ possesses the purely imaginary attracting 2-cycle $\{\pm i x_{19}^*\}$ with multiplier $< 1$.
3. Across all 2,009 distinct polynomials in $\mathcal{S}$ of degree $2 \le n \le 20$, our exhaustive root scan (with every near-miss $1 \le |p'(r)| < 1.05$ ruled out by 80-dps Arb) confirms that $p_{k_{18}}$ and $p_{k_{19}}$ are the only two polynomials admitting an attracting fixed point outside $\overline{\mathbb{D}}$.
4. Because $x_{18}^*, x_{19}^* \in (1, 2) \subset \mathrm{int}(P)$ and $-x_{19}^* \in (-2, -1) \subset \mathrm{int}(P)$ (`arXiv:1509.00791`, Sec. 4), all three attracting fixed points lie in $\mathrm{int}(P)$, so neither polynomial contradicts Conjecture 5 ($K(p) \subseteq P$ for all $p \in \mathcal{S}$).

*(Honest note on floating-point rootfinding completeness.)* While the certification of $p_{k_{18}}$, $p_{k_{19}}$, and every near-miss $1 \le |p'(r)| < 1.05$ is performed in certified 80-dps Arb ball arithmetic (and cross-checked in outward-rounded ISO C++17 intervals), the initial exhaustive root enumeration of the 2,009 polynomials of degree $\le 20$ uses double-precision `numpy.roots` companion-matrix eigenvalues.

---

## Section 5 · Scope, Orbit Enumeration, and Open Status

Using $D_4$, cyclic-shift, and reversal invariance (Lemma 2.6 of `arXiv:1509.00791`), `scripts/verify.py` (and independently `scripts/crosscheck.cpp`) enumerates all canonical periodic-word orbits for periods $1 \le m \le 12$, samples 19 Bloch phases per orbit, marks a $400\times 400$ first-quadrant grid on $[0, 2.05]^2$ (closed under $D_4$, unit disk, and $[-2, 2] \cup i[-2, 2]$), and runs an exterior flood-fill to detect enclosed pixel gaps. Any enclosed pixel gap at finite period $m \le 12$ and finite Bloch sampling is only a sampling/finite-period artifact and is **never** claimed to be a hole of $P$.

**Conclusion.** PC-849 ($\Sigma = P$) remains **open**. Theorems 1–4 resolve Conjecture 6 of `arXiv:1509.00791` unconditionally, establish complete periodic heteroclinic separation and a universal projective gap inequality on $\mathbb{C}\setminus P$, provide certified multicone resolvent bounds strictly inside the numerical-range diamond, and rigorously certify the degree-18 and degree-19 attracting fixed points in $\mathcal{S}$.
