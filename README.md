# PC-002495: Three-Band Emery Model Superexchange Scaling, Supercell UHFB/BdG Audit, and Pairing-Sign Diagnosis

Partial, machine-verified computational-audit contribution to Physics Commons problem **`PC-002495`** (*Coexistence of stripe order and d-wave superconductivity in the three-band Emery model*).

## Summary of Verified Results

1. **Exact 4th-order Emery superexchange verification (`fractions.Fraction`):**
   - Verified $J_{\mathrm{eff}}(\Delta_{pd}) = \frac{4 t_{pd}^4}{\Delta_{pd}^2}\left(\frac{1}{U_d} + \frac{2}{2\Delta_{pd} + U_p}\right)$ against every row of `results.json.gz` (72 points) and `results_smoke.json.gz` (1 point): `max |err| = 4.752e-09 eV` ($1.07103750\text{ eV}$ at $\Delta_{pd}=2.0\text{ eV}$ to $0.16596655\text{ eV}$ at $\Delta_{pd}=4.4\text{ eV}$).
2. **Critical BdG pairing-sign audit (`solve.cpp` lines 658 & 668):**
   - Proved analytically and numerically in Python that `out.dx[ic] += -0.5 * vpair * 0.5 * px_val` (and analogously `out.dy`) has the **repulsive** sign relative to $\sum_n u_n v_n^*(1 - f(E_n)) = +\frac{\Delta}{2E}\tanh\frac{E}{2T}$ (`out_dx / Delta = -0.559017 < 0`).
   - This explains why pairing collapses across all 1,080 runs (`max d_wave_amp = 1.0e-7`, `max pdw_amp = 0.0`). **No claim of superconducting-stripe or PDW coexistence is made from the nominal `winner` labels.**
3. **Full audit of 1,080 production runs and 72 phase-diagram points (`data/results.json.gz`):**
   - Verified SHA-256 digests and exact byte sizes of all 4 compressed artifacts in `data/manifest.json`.
   - Hole conservation: `max |n_hole - (1 + δ)| = 1.000e-05`; orbital sum `max |(n_d + 2 n_p) - n_hole| = 1.952e-05`; 1D profile means match `n_d` (`5.000e-07`) and `d_wave_amp` (`1.000e-07`).
   - Convergence: `1,050/1,080` runs converged (all 30 non-converged at $t_{pp} = 0.50\text{ eV}$, `max_residual = 0.00014376`), `71/72` phase-diagram winners converged.
   - Winner re-derivation: `69/72` exact matches and `3/72` 8-decimal rounding ties (`0.00000000 eV` difference).
   - Monotonic charge-transfer trend: $\langle n_d / n_h \rangle$ rises from `0.6412` ($\Delta_{pd}=2.0\text{ eV}$) to `0.7613` ($\Delta_{pd}=4.4\text{ eV}$), while $\langle n_p \rangle$ falls from `0.2055` to `0.1370`.
   - Valid HF sector: striped states beat both uniform ansätze at `62/72` points (max energy gain `0.018933 eV/Cu`).

## Reproduction

Pure Python 3 standard library only (zero external packages required):

```sh
PYTHONDONTWRITEBYTECODE=1 bash verify.sh
```

Verified byte-identical across two consecutive runs with **12/12 fail-closed tamper tests** rejected.
- `check_output.txt` SHA-256: `77dc026713b9f1fb948442147698605d4595d322017817fa606213a69513fe1f`

## Repository Contents

- `proof.md` — Hamiltonian specification, exact superexchange verification, BdG pairing-sign proof, full 1,080-run audit, scope limits, and verified references
- `verify.py` / `verify.sh` — self-contained pure-stdlib verifier + 12/12 fail-closed tamper tests
- `check_output.txt` — exact stdout of `PYTHONDONTWRITEBYTECODE=1 bash verify.sh`
- `candidate.json` — machine-readable summary of verified results and diagnostics
- `log.md` — concise verification log
- `data/` — losslessly compressed (`gzip -9 -n`) source artifacts and `data/manifest.json`
