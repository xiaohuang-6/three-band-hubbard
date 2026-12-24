# PC-002495: Three-Band Emery Model Superexchange Scaling, Supercell UHFB/BdG Dataset Audit, and Pairing-Sign Diagnosis

## 1. Scope and Problem Statement

Physics Commons problem **`PC-002495`** (*Coexistence of stripe order and $d$-wave superconductivity in the three-band Emery model*) asks:

> Using controlled, systematically improvable 2D many-body methods across hole doping $\delta$, charge-transfer energy $\Delta_{pd} = \varepsilon_p - \varepsilon_d$, and realistic hopping ratios in the three-band $\mathrm{CuO}_2$ (Emery) Hubbard model, determine whether and in which parameter windows spin/charge stripe ground states coexist microscopically with long-range in-phase $d$-wave superconducting or antiphase pair-density-wave (PDW) order versus non-superconducting stripes or uniform $d$-wave superconductivity.

This submission is an **honest partial result and rigorous computational audit** of a 1,080-run supercell unrestricted Hartree–Fock–Bogoliubov (UHFB/BdG) parameter sweep in hole representation across:
- $t_{pd} = 1.3\text{ eV}$, $U_d = 8.0\text{ eV}$, $U_p = 4.0\text{ eV}$, $\alpha_{\mathrm{sc}} = 1.0$, $T = 0.015\text{ eV}$,
- $t_{pp} \in \{0.50, 0.65\}\text{ eV}$,
- $\Delta_{pd} \in \{2.0, 2.5, 3.0, 3.5, 4.0, 4.4\}\text{ eV}$,
- $\delta \in \{0.0625, 0.10, 0.125, 0.15625, 0.1875, 0.22\}$,
- supercell sizes $\lambda \times 2$ with stripe periods $\lambda \in \{4, 6, 8\}$ and $N_{kx} \times N_{ky} = 12 \times 12$ Bloch twists,
- 5 competing ansätze: `uniform_afm_pm`, `uniform_dwave`, `stripe_non_sc`, `stripe_inphase_dwave`, and `stripe_antiphase_pdw`.

This submission does **not** settle microscopic stripe–superconductivity coexistence in the correlated 2D Emery model. Crucially, our independent source-code audit uncovers a **sign error in the singlet pairing self-consistency update** of `solve.cpp` (lines 658 and 668), which makes the effective pairing channel repulsive and collapses all pairing amplitudes to zero (`d_wave_amp <= 1.0e-7`, `pdw_amp = 0.0` across all 1,080 runs). Consequently, we explicitly **retract any claim of superconducting-stripe or PDW coexistence** from the nominal `winner` labels in `results.json.gz`, while certifying the Hamiltonian, exact superexchange scale, hole conservation, charge-transfer systematics, stripe-vs-uniform Hartree–Fock energetics, and full audit diagnostics.

---

## 2. Three-Band Emery Hamiltonian and Exact 4th-Order Superexchange

In hole representation on a $\lambda \times 2$ supercell with three orbitals per $\mathrm{CuO}_2$ unit cell ($3d_{x^2-y^2}$ at $(x,y)$, $2p_x$ at $(x+\tfrac{1}{2},y)$, $2p_y$ at $(x,y+\tfrac{1}{2})$), the Emery Hamiltonian (Emery 1987) implemented in `solve.cpp` is:

$$H = \Delta_{pd} \sum_{i \in \{p_x, p_y\},\sigma} n_{i\sigma} + \sum_{\langle i,j\rangle,\sigma} t_{ij}\left(h_{i\sigma}^\dagger h_{j\sigma} + \text{h.c.}\right) + U_d \sum_{i \in d} n_{i\uparrow} n_{i\downarrow} + U_p \sum_{i \in p} n_{i\uparrow} n_{i\downarrow},$$

with gauge-consistent hoppings:
- Cu–O: $d(x,y) \leftrightarrow p_x(x,y)$: $-t_{pd}$; $d(x,y) \leftrightarrow p_x(x-1,y)$: $+t_{pd}$; $d(x,y) \leftrightarrow p_y(x,y)$: $+t_{pd}$; $d(x,y) \leftrightarrow p_y(x,y-1)$: $-t_{pd}$.
- O–O diagonal: $p_x(x,y) \leftrightarrow p_y(x,y)$: $-t_{pp}$; $p_x(x-1,y) \leftrightarrow p_y(x,y)$: $+t_{pp}$; $p_x(x,y) \leftrightarrow p_y(x,y-1)$: $+t_{pp}$; $p_x(x-1,y) \leftrightarrow p_y(x,y-1)$: $-t_{pp}$.

### Theorem 1 (Exact 4th-Order Superexchange Scale)

Neglecting direct O–O hopping ($t_{pp} = 0$) in the undoped parent state ($n_d = 1$, $n_p = 0$), fourth-order perturbation theory in $t_{pd}$ yields two virtual-hopping pathways between nearest-neighbor Cu spins (through the doubly occupied $d^{8}$ intermediate state of energy $U_d$ and through the doubly occupied $p^4$ intermediate state of energy $2\Delta_{pd} + U_p$):

$$J_{\mathrm{eff}}(\Delta_{pd}) = \frac{4 t_{pd}^4}{\Delta_{pd}^2}\left(\frac{1}{U_d} + \frac{2}{2\Delta_{pd} + U_p}\right).$$

*(Note: as shown by Eskes & Jefferson 1993, including $t_{pp} \neq 0$ produces substantial corrections to the quantitative superexchange constant $J$ in cuprates; here $J_{\mathrm{eff}}$ defines the parametric pairing scale $V_{\mathrm{pair}} = \alpha_{\mathrm{sc}} J_{\mathrm{eff}}$ used by the solver.)*

Evaluating this formula in **exact rational arithmetic** (`fractions.Fraction`) for $t_{pd} = 13/10$, $U_d = 8$, $U_p = 4$ matches every row of `results.json.gz` (72 points) and `results_smoke.json.gz` (1 point) to within rounding (`max |err| = 4.752e-09 eV`):

| $\Delta_{pd}$ (eV) | $J_{\mathrm{eff}}$ (eV) | $\langle n_d \rangle$ | $\langle n_p \rangle$ | $\langle n_d / n_h \rangle$ | $\langle m_{\mathrm{spin}} \rangle$ | $\langle A_{\mathrm{charge}} \rangle$ |
|---:|---:|---:|---:|---:|---:|---:|
| 2.0 | 1.07103750 | 0.7309 | 0.2055 | 0.6412 | 0.7364 | 0.0231 |
| 2.5 | 0.63468889 | 0.7659 | 0.1880 | 0.6719 | 0.7681 | 0.0196 |
| 3.0 | 0.41254778 | 0.7970 | 0.1724 | 0.6992 | 0.7956 | 0.0179 |
| 3.5 | 0.28613989 | 0.8247 | 0.1586 | 0.7234 | 0.8214 | 0.0171 |
| 4.0 | 0.20825729 | 0.8498 | 0.1461 | 0.7455 | 0.8439 | 0.0193 |
| 4.4 | 0.16596655 | 0.8678 | 0.1370 | 0.7613 | 0.8571 | 0.0215 |

*(Averages in each row are taken over the 12 `(tpp, doping)` phase-diagram points at that $\Delta_{pd}$.)*

The Cu hole fraction $\langle n_d / n_h \rangle$ increases strictly monotonically from `0.6412` ($\Delta_{pd} = 2.0\text{ eV}$) to `0.7613` ($\Delta_{pd} = 4.4\text{ eV}$), while $\langle n_p \rangle$ decreases strictly monotonically from `0.2055` to `0.1370`, consistent with the crossover from stronger $p$–$d$ hybridization (small $\Delta_{pd}$) toward the effective single-band Mott–Hubbard regime (large $\Delta_{pd}$).

---

## 3. Exact Audit of the BdG Pairing Self-Consistency Sign (`solve.cpp`)

### Proposition 2 (Repulsive Sign in `evaluate_bdg`)

In `solve.cpp` (lines 610–617), the BdG matrix at each supercell Bloch vector $(k_x, k_y)$ is assembled as:

$$H_{\mathrm{BdG}}(k) = \begin{pmatrix} h_\uparrow(k) - \mu & \Delta(k) \\ \Delta^\dagger(k) & -h_\downarrow^*(-k) + \mu \end{pmatrix}.$$

Consider a representative 2×2 particle–hole block with real $\xi = 0.2\text{ eV}$, $\Delta = 0.1\text{ eV}$, $V = 0.5\text{ eV}$, and $T = 0.015\text{ eV}$. Its eigenvalues are $\pm E$ with $E = \sqrt{\xi^2 + \Delta^2}$. For the eigenstate $(u_n, v_n)$ with eigenvalue $E_n$:

$$\sum_{n \in \{+,-\}} u_n v_n^* \bigl(1 - f(E_n)\bigr) = +\frac{\Delta}{2E}\tanh\!\left(\frac{E}{2T}\right).$$

Direct numerical diagonalization in `verify.py` gives:
- `s_num = +0.2236066476`
- `s_ana = +0.2236066476` (agreement to `< 1e-12`).

In `solve.cpp` lines 655–658 (and analogously lines 665–668 for $y$-bonds), the pairing field is updated as:

```cpp
double px_val = std::real(
    (u0 * std::conj(vx) * std::conj(phx) +
     ux * std::conj(v0) * phx) * one_m_f);
out.dx[ic] += -0.5 * vpair * 0.5 * px_val;
```

Because `px_val` carries the positive factor $+2\,u v (1 - f(E_n))$ on diagonal terms, multiplying by `-0.5 * vpair * 0.5` yields:

$$\frac{\Delta_{\mathrm{out}}}{\Delta} = -0.559017 < 0.$$

This corresponds to a **repulsive** effective interaction in the singlet pairing channel: under linear mixing $\Delta^{(t+1)} = (1 - \alpha)\Delta^{(t)} + \alpha \Delta_{\mathrm{out}}^{(t)}$ with $\alpha = 0.35$, every pairing component contracts strictly toward zero.

### Observed Empirical Signature in `results.json.gz`

Across all **1,080 production runs**:
- `uniform_afm_pm` (216 runs): `max d_wave_amp = 0.0`, `max pdw_amp = 0.0`
- `uniform_dwave` (216 runs): `max d_wave_amp = 1.0e-7`, `max d_wave_inphase = 1.0e-7`, `max pdw_amp = 0.0`
- `stripe_non_sc` (216 runs): `max d_wave_amp = 0.0`, `max pdw_amp = 0.0`
- `stripe_inphase_dwave` (216 runs): `max d_wave_amp = 0.0`, `max pdw_amp = 0.0`
- `stripe_antiphase_pdw` (216 runs): `max d_wave_amp = 0.0`, `max pdw_amp = 0.0`

**Consequence:** The nominal `phase_diagram` winner counts (`stripe_non_sc`: 23, `stripe_antiphase_pdw`: 20, `stripe_inphase_dwave`: 19, `uniform_afm_pm`: 7, `uniform_dwave`: 3) do **not** establish superconducting coexistence. The maximum apparent energy advantage of `stripe_inphase_dwave` or `stripe_antiphase_pdw` over `stripe_non_sc` (`0.004540 eV/Cu` at $t_{pp}=0.50$, $\Delta_{pd}=4.4$, $\delta=0.10$) arises solely from distinct charge/spin Hartree–Fock local minima (different initializations or periods) with identically zero pairing amplitude.

---

## 4. Complete Dataset Integrity Audit (1,080 Production Runs + 5 Smoke Runs)

All 4 compressed source artifacts in `data/` are verified by SHA-256 and exact byte length in `data/manifest.json`:

| Artifact | Bytes | SHA-256 |
|---|---:|---|
| `problem.json.gz` | 1,479 | `84991bd14fefdbabd96d2764acfc62c6d86d2dd0325e69646a96d6f483b53118` |
| `solve.cpp.gz` | 10,442 | `0b8ed30c84cb1c779207e35b71b2c07dcad4be42c878668a0862a055709ed33f` |
| `results_smoke.json.gz` | 994 | `f79862962017a4cb2c9c4faa75b57f0a7b783fd7f76bc83932abc9e157524747` |
| `results.json.gz` | 67,302 | `c8b5f04175c956c543b8f3763dc7b80756ba8a71e9fdffc11c38e6b44af88aa9` |

Verified invariants across all 1,080 production runs:
- **Canonical hole-number conservation:** `max |n_hole - (1 + δ)| = 1.000e-05`
- **Orbital density sum:** `max |(n_d + 2 n_p) - n_hole| = 1.952e-05`
- **1D charge profile consistency:** `max |mean(cu_charge_x) - n_d| = 5.000e-07`
- **1D pairing profile consistency:** `max |mean(|cu_dwave_x|) - d_wave_amp| = 1.000e-07`
- **Convergence:** `1,050 / 1,080` runs converged (`97.22%`). All `30` non-converged runs occur at $t_{pp} = 0.50\text{ eV}$ (`max_residual = 0.00014376`), affecting `1 / 72` phase-diagram winners (`tpp=0.50, Δ_pd=3.0, δ=0.0625, period=8`).
- **Winner re-derivation:** Re-checking each of the 72 `(tpp, Δ_pd, δ)` points against all 15 `(period, ansatz)` runs gives `69/72` exact matches and `3/72` exact 8-decimal rounding ties (`0.00000000 eV` difference in serialized JSON).
- **Stripe vs. uniform energetics (valid HF sector):** Striped states achieve strictly lower energy per Cu than both uniform ansätze at `62 / 72` parameter points (maximum condensation gain `0.018933 eV/Cu`).
- **Transverse ($y$) charge modulation note:** For some uniform-initialized runs, `charge_amp` (computed over all $(x,y)$ sites) exceeds `0.5 * (max(cu_charge_x) - min(cu_charge_x))` (averaged over $y=0,1$) by up to `0.036268` (at `tpp=0.65, Δ_pd=2.0, δ=0.0625`), indicating inequivalent $y=0$ and $y=1$ Cu charge densities.

---

## 5. Known Limitations and Open Questions

1. **Pairing sign correction required:** Re-running the UHFB/BdG sweep with the attractive singlet pairing sign (`+0.5 * vpair * 0.5 * px_val` / `py_val`) is required before extracting any mean-field pairing phase diagram.
2. **Method limitation:** Even with the sign corrected, UHFB/BdG is a variational mean-field baseline lacking dynamical quantum fluctuations; it cannot substitute for controlled, systematically improvable 2D many-body methods (CP-AFQMC, DMRG, iPEPS).
3. **What remains open in `PC-002495`:** Determining with controlled 2D many-body methods across $(\delta, \Delta_{pd}, t_{pp}/t_{pd})$ whether spin/charge stripes microscopically coexist with in-phase $d$-wave superconductivity or antiphase PDW order versus non-superconducting stripes or uniform $d$-wave order.

---

## 6. Verification and Reproducibility

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

- Byte-identical across two consecutive runs.
- Rejects **12/12 fail-closed tamper tests** (manifest SHA-256, byte size, missing artifact, $J_{\mathrm{eff}}$, hole conservation, orbital sum, charge profile, nonzero `d_wave_amp`, convergence count, winner energy, pairing-sign source line, and row count).
- `check_output.txt` SHA-256: `77dc026713b9f1fb948442147698605d4595d322017817fa606213a69513fe1f`.

---

## 7. References

1. V. J. Emery, *"Theory of high-$T_c$ superconductivity in oxides"*, Phys. Rev. Lett. **58**, 2794–2797 (1987). https://doi.org/10.1103/PhysRevLett.58.2794
2. H. Eskes and J. H. Jefferson, *"Superexchange in the cuprates"*, Phys. Rev. B **48**, 9788–9800 (1993). https://doi.org/10.1103/PhysRevB.48.9788
3. M. Qin, T. Schäfer, S. Andergassen, P. Corboz, and E. Gull, *"The Hubbard model: A computational perspective"*, Annu. Rev. Condens. Matter Phys. **13**, 275–302 (2022). https://arxiv.org/abs/2104.00064
4. B. Ponsioen, S. S. Chung, and P. Corboz, *"Superconducting stripes in the hole-doped three-band Hubbard model"*, Phys. Rev. B **108**, 205154 (2023). https://arxiv.org/abs/2306.12910
