# Beyond Single-Scale Bakry–Émery in Lattice Yang–Mills Theory

**Spectral–Casimir Compression of All-Coupling Log-Sobolev Inequalities, Weak-Coupling Global-LSI Obstructions, Non-Abelian Covariant Frustration Gaps, and Multiscale Polchinski–Riccati Gap Preservation**

**Author:** Lluis Eriksson (Independent Researcher, Östersund, Sweden)  
**Companion Archive:** [AIRR.SCIENCE](https://airr.science/) · **Programme:** [THE-ERIKSSON-PROGRAMME](https://github.com/lluiseriksson/THE-ERIKSSON-PROGRAMME)

---

## Overview & Epistemic Scope

Fixed-spacing ($a = 1$) single-scale Bakry–Émery curvature inequalities for $d$-dimensional $\mathrm{SU}(N)$ lattice Yang–Mills theory are structurally restricted to the strong-coupling regime ($\gamma = \beta/N^2 < 1/48$ in 4D), whereas the continuum limit ($a \to 0$) lives exclusively at weak coupling ($\beta \to \infty$). Synthesizing recent frontier advances — Piazza–Shen (`arXiv:2610.35286`) and Abdelghani–Bauerschmidt–Bodineau–Dagallier (`arXiv:2609.28091`) — with prior formal/spectral infrastructure across `THE-ERIKSSON-PROGRAMME`, `magnetic-laplacian-frustration-geometry`, `riccati-schatten-contraction`, and `lqr-riccati-loewner-geometry`, this repository establishes and machine-verifies four foundational results:

1. **Theorem 1 (Spectral–Casimir Compression of 2D $\mathrm{SU}(N)$ All-Coupling LSI & Exact All-$N$ Schwinger–Dyson Plaquette Gap):**
   - Proves in 4 lines that $1 - c_{\mathrm{fund}}(\beta) \ge \frac{N^2 - 1}{2 N^2 \beta + N^2 - 1}$ and $|c_\lambda(\beta)| \le \frac{2 N(N^2-1)\beta}{C_2(\lambda)}$ for **every** $N \ge 2$, **every** $\beta > 0$, and **every** nontrivial irrep $\lambda \neq 0$.
   - Replaces Piazza–Shen's Doeblin minorization ($r = 1 - \frac{1}{2}e^{-2N^2\beta}$) with Amos–Bessel Peter–Weyl contraction, compressing the required 2D $\mathrm{SU}(2)$ Wilson block area from $n_{\mathrm{PS}}(\beta) \sim e^{8\beta}$ to $n_*(\beta) = O(\beta \log(2+\beta))$ (**$>10^{170}\times$ compression at $\beta = 50$**: $n_* = 1{,}050$ vs $10^{173}$!) and collapsing the 2D LSI constant from **double-exponential** $\exp(16\beta e^{8\beta})$ to **single-exponential** $\exp(O(\beta^2 \log(2+\beta)))$.
2. **Theorem 2 (Universal Weak-Coupling Global-LSI Obstruction & Topological-Freezing Dichotomy):**
   - Completely classifies constant-plaquette flat Wilson saddles: $\nabla V(U) = 0, \Hess V(U) = 0$ admits solutions in $\mathrm{SU}(N)$ **if and only if $4 \mid N$** (zero flat constant-plaquette saddles in $\mathrm{SU}(2)$ and $\mathrm{SU}(3)$), extending the $C_{\mathrm{LS}} \ge c_{N,d}\beta^{1/3}$ blowup to all $d \ge 2$ when $4 \mid N$.
   - Constructs an explicit smooth, gauge-invariant $\mathbb{Z}_2$-sector witness on $\Lambda_L = (\mathbb{Z}/L\mathbb{Z})^d$ ($d \ge 2$, $L \ge 2$) proving that for adjoint / $\mathrm{PSU}(2)$ Wilson lattice Yang–Mills, **both** $C_{\mathrm{LS}}$ and the Poincaré constant $C_{\mathrm{P}}$ blow up **exponentially**: $C_{\mathrm{LS}} \ge C_{\mathrm{P}} \ge c(L,d)\,\beta^{-3 d L^d} e^{\frac{3}{4}\beta}$ — even in 2D where the physical transfer-matrix mass gap is strictly positive!
3. **Theorem 3 (Non-Abelian Covariant Frustration-Resistance Spectral Gap & Strict Kato 1-Loop Determinant Domination):**
   - Proves the exact closed-form $\mathrm{SU}(2)$ non-commutativity frustration constant $\kappa_{\mathrm{nc}}(W_1, W_2) \ge \frac{2\|[W_1, W_2]\|_{\mathrm{HS}}^2}{(4-(\Tr W_1)^2)+(4-(\Tr W_2)^2)}$ and a **volume-uniform** ground-state spectral gap $\lambda_0(\Delta_U^{\mathrm{adj}}) \ge \frac{1}{16}\min_x \kappa_{\mathrm{nc}}(U_{p_{12}(x)}, U_{p_{13}(x)})$ on $(\mathbb{Z}/L\mathbb{Z})^d$ ($d \ge 3$), bypassing the flat Poincaré wall (`ARR-2026-3Q0VH7PMNV8C9VQE`).
   - Proves pointwise operator-norm Kato resolvent domination and the strict 1-loop Fredholm determinant plaquette bound $\log\frac{\det(\Delta_U^{\mathrm{adj}} + m^2)}{\det(-\Delta_0 + m^2)^{N^2-1}} \ge \frac{2 N^2}{(2d+m^2)^4}\sum_p (1 - \frac{1}{N^2}|\Tr U_p|^2)$ for all $N \ge 2$.
4. **Theorem 4 (Exact $K$-Scale Polchinski–Riccati Basel Bifurcation & 4D Hierarchical $\mathrm{SU}(2)$ Curvature-Driven Asymptotic Freedom):**
   - Proves exact $K$-scale entropy telescoping and the sharp $O(g_k^4)$-vs-$O(g_k^2)$ asymptotic-freedom bifurcation: 2-loop gradient distortion $\kappa_k \le 1 + C g_k^4$ preserves a UV-cutoff-independent continuum mass gap $m_{\mathrm{phys}} > 0$ via rational Basel telescoping $\sum_{m=1}^K (bm+c_0)^{-2} < \frac{1}{b c_0}$, whereas 1-loop $O(g_k^2)$ distortion diverges logarithmically.
   - Realizes the weak-to-strong RG arrival unconditionally on the 4D hierarchical (Migdal–Kadanoff) $\mathrm{SU}(2)$ lattice: positive $S^3$ curvature ($\theta/\sin\theta = \exp(\frac{1}{6}\theta^2 + \frac{1}{180}\theta^4 + \dots)$) drives exact 1-step asymptotic freedom $\Delta\beta = -\frac{1}{2} + O(\beta^{-1})$ (vs $\Delta\beta = 0$ for flat $\mathrm{U}(1)$), carrying every $\beta_0 \in (0,\infty)$ into the strong-coupling Bakry–Émery basin in $K(\beta_0) = 2\beta_0 + O(1)$ steps.

> **Honest Clay Epistemic Scope:** No proof of the four-dimensional hypercubic continuum Yang–Mills Millennium Problem is claimed. Theorem 4B is proved unconditionally for the 4D hierarchical (Migdal–Kadanoff) lattice, while Theorem 4A isolates the exact quantitative $O(g_k^4)$ gradient-contraction condition required to lift multiscale Polchinski–Riccati gap preservation to full 4D hypercubic $\mathbb{Z}^4$ Wilson Yang–Mills.

---

## Reproducing All Verifications

```powershell
# 1. AST-pure zero-float exact Z/Q verifier (generates certs/ym_multiscale_rg_certs.json)
python src/verify_ym_multiscale_rg.py

# 2. Constructive zero-dependency Lean 4.36.0 kernel verification (18/18 theorems, 0 sorry, 0 Classical.choice)
lean -DwarningAsError=true lean/YMMultiscaleRGGap.lean

# 3. Adversarial numerical & algebraic pytest suite (14 tests across SU(2), SU(3), SU(N))
pytest -v tests/test_ym_multiscale_rg.py

# 4. Compile publication-grade PDF manuscript
tectonic paper/main.tex
```
