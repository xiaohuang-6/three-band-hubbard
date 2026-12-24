# Verification Log — PC-002495

- Compressed 4 clean source artifacts (`problem.json`, `solve.cpp`, `results_smoke.json`, `results.json`) into `data/` with deterministic `gzip -9 -n` (`mtime=0`) and recorded SHA-256 digests and byte lengths in `data/manifest.json`.
- Omitted internal batch-scheduler scripts, compiled binaries, and unreferenced logs from the repository.
- Verified exact 4th-order Emery superexchange $J_{\mathrm{eff}}(\Delta_{pd})$ with `fractions.Fraction` across all 72 production and 1 smoke phase-diagram rows (`max |err| = 4.752e-09 eV`).
- Audited `solve.cpp` lines 658 and 668 and proved analytically and numerically that the singlet pairing update carries a repulsive minus sign (`out_dx / Delta = -0.559017 < 0`), explaining why pairing collapses (`max d_wave_amp = 1.0e-7`, `max pdw_amp = 0.0`) across all 1,080 runs.
- Audited all 1,080 production runs and 72 phase-diagram rows: hole conservation (`<= 1.000e-05`), orbital sum (`<= 1.952e-05`), 1D profile consistency, convergence (`1,050/1,080` runs, `71/72` winners), winner re-derivation (`69/72` exact + `3/72` rounding ties), monotonic charge-transfer trend across $\Delta_{pd}$, stripe-vs-uniform HF energetics (`62/72` points, max gain `0.018933 eV/Cu`), and transverse $y$-modulation note.
- Confirmed verified literature citations (Emery 1987, Eskes & Jefferson 1993, Qin et al. 2022, Ponsioen et al. 2023).
- Ran `PYTHONDONTWRITEBYTECODE=1 bash verify.sh` twice: byte-identical output (`check_output.txt` SHA-256 `77dc026713b9f1fb948442147698605d4595d322017817fa606213a69513fe1f`) and `12/12` fail-closed tamper tests rejected.
