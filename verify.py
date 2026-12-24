#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier and fail-closed tamper suite for PC-002495."""

import copy
import fractions
import gzip
import hashlib
import json
import math
import os
import sys
import tempfile
from collections import Counter
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def load_manifest_and_verify_hashes(data_dir):
    manifest_path = data_dir / "manifest.json"
    if not manifest_path.is_file():
        raise ValueError("Missing data/manifest.json")
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("schema") != "pc-data-manifest-v1":
        raise ValueError(f"Unexpected manifest schema: {manifest.get('schema')}")
    if manifest.get("problem_id") != "PC-002495":
        raise ValueError(f"Unexpected problem_id: {manifest.get('problem_id')}")

    expected = {"problem.json.gz", "solve.cpp.gz", "results_smoke.json.gz", "results.json.gz"}
    artifacts = manifest.get("artifacts", {})
    if set(artifacts.keys()) != expected:
        raise ValueError(f"Artifact set mismatch: {sorted(artifacts.keys())}")

    raw_map = {}
    for name in sorted(expected):
        meta = artifacts[name]
        path = data_dir / name
        if not path.is_file():
            raise ValueError(f"Missing artifact: {name}")
        raw = path.read_bytes()
        if len(raw) != meta["bytes"]:
            raise ValueError(f"Byte-size mismatch for {name}: {len(raw)} != {meta['bytes']}")
        digest = hashlib.sha256(raw).hexdigest()
        if digest != meta["sha256"]:
            raise ValueError(f"SHA-256 mismatch for {name}: {digest} != {meta['sha256']}")
        raw_map[name] = raw
    return raw_map


def exact_jeff_fraction(tpd, ud, up, dpd):
    return (4 * (tpd ** 4) / (dpd ** 2)) * (fractions.Fraction(1, 1) / ud + fractions.Fraction(2, 1) / (2 * dpd + up))


def verify_bdg_pairing_sign(solve_src):
    needle_x = "out.dx[ic] += -0.5 * vpair * 0.5 * px_val;"
    needle_y = "out.dy[ic] += -0.5 * vpair * 0.5 * py_val;"
    if needle_x not in solve_src or needle_y not in solve_src:
        raise ValueError("Expected repulsive singlet pairing update lines not found in solve.cpp")

    xi = 0.2
    delta = 0.1
    vpair = 0.5
    temp = 0.015
    e_qp = math.hypot(xi, delta)

    norm_p = math.hypot(delta, e_qp - xi)
    u_p, v_p = delta / norm_p, (e_qp - xi) / norm_p
    norm_m = math.hypot(delta, e_qp + xi)
    u_m, v_m = delta / norm_m, -(e_qp + xi) / norm_m

    f_p = 1.0 / (1.0 + math.exp(e_qp / temp))
    f_m = 1.0 / (1.0 + math.exp(-e_qp / temp))

    s_num = u_p * v_p * (1.0 - f_p) + u_m * v_m * (1.0 - f_m)
    s_ana = (delta / (2.0 * e_qp)) * math.tanh(e_qp / (2.0 * temp))
    if abs(s_num - s_ana) > 1e-12:
        raise ValueError(f"2x2 BdG analytic check failed: |{s_num} - {s_ana}| > 1e-12")

    out_dx = -0.5 * vpair * s_num
    ratio = out_dx / delta
    if not (ratio < 0.0):
        raise ValueError(f"Expected repulsive sign ratio < 0, got {ratio}")

    return {"s_num": s_num, "s_ana": s_ana, "out_dx": out_dx, "ratio": ratio}


def verify_dataset(prod, smoke, solve_src):
    params = prod["parameters"]
    tpd_f = fractions.Fraction(str(params["tpd_eV"]))
    ud_f = fractions.Fraction(str(params["Ud_eV"]))
    up_f = fractions.Fraction(str(params["Up_eV"]))

    pd = prod["phase_diagram"]
    runs = prod["runs"]
    if len(pd) != 72:
        raise ValueError(f"Expected 72 phase_diagram rows, got {len(pd)}")
    if len(runs) != 1080:
        raise ValueError(f"Expected 1080 production runs, got {len(runs)}")
    if len(smoke["phase_diagram"]) != 1 or len(smoke["runs"]) != 5:
        raise ValueError("Unexpected smoke dataset dimensions")

    # 1. Exact J_eff verification (rational Fraction vs JSON float)
    max_jeff_err = 0.0
    jeff_table = {}
    for dpd in params["delta_pds_eV"]:
        jf = exact_jeff_fraction(tpd_f, ud_f, up_f, fractions.Fraction(str(dpd)))
        jeff_table[dpd] = float(jf)
    for row in pd + smoke["phase_diagram"]:
        dpd = row["delta_pd"]
        expected_j = float(exact_jeff_fraction(tpd_f, ud_f, up_f, fractions.Fraction(str(dpd))))
        err = abs(expected_j - row["jeff"])
        if err > 5e-9:
            raise ValueError(f"J_eff mismatch at delta_pd={dpd}: {row['jeff']} vs {expected_j}")
        max_jeff_err = max(max_jeff_err, err)

    # 2. Runs audit: hole conservation, profile consistency, pairing collapse
    max_nh_err = 0.0
    max_nd_np_err = 0.0
    max_cx_err = 0.0
    max_dw_err = 0.0
    max_dw_amp = 0.0
    max_pdw_amp = 0.0
    max_dw_inphase = 0.0
    max_nc_residual = 0.0
    max_ch_diff_y = 0.0
    n_conv = 0
    nc_tpp = Counter()
    nc_ansatz = Counter()

    for r in runs:
        nh_err = abs(r["n_hole"] - (1.0 + r["doping"]))
        nd_np_err = abs((r["nd"] + 2.0 * r["np"]) - r["n_hole"])
        cx = r["cu_charge_x"]
        dwx = r["cu_dwave_x"]
        if len(cx) != r["period"] or len(r["cu_spin_x"]) != r["period"] or len(dwx) != r["period"]:
            raise ValueError("Profile length does not match stripe period")
        cx_err = abs(sum(cx) / len(cx) - r["nd"])
        dw_err = abs(sum(abs(v) for v in dwx) / len(dwx) - r["d_wave_amp"])

        if nh_err > 1.01e-5:
            raise ValueError(f"Hole conservation violation: {nh_err}")
        if nd_np_err > 2.01e-5:
            raise ValueError(f"Orbital sum violation: {nd_np_err}")
        if cx_err > 1e-6:
            raise ValueError(f"cu_charge_x mean mismatch: {cx_err}")
        if dw_err > 1e-6:
            raise ValueError(f"cu_dwave_x mean mismatch: {dw_err}")
        if r["d_wave_amp"] > 1e-6:
            raise ValueError(f"Unexpected nonzero d_wave_amp under repulsive sign: {r['d_wave_amp']}")
        if r["pdw_amp"] > 1e-6:
            raise ValueError(f"Unexpected nonzero pdw_amp under repulsive sign: {r['pdw_amp']}")

        max_nh_err = max(max_nh_err, nh_err)
        max_nd_np_err = max(max_nd_np_err, nd_np_err)
        max_cx_err = max(max_cx_err, cx_err)
        max_dw_err = max(max_dw_err, dw_err)
        max_dw_amp = max(max_dw_amp, r["d_wave_amp"])
        max_pdw_amp = max(max_pdw_amp, r["pdw_amp"])
        max_dw_inphase = max(max_dw_inphase, r["d_wave_inphase"])
        ch_x = 0.5 * (max(cx) - min(cx))
        max_ch_diff_y = max(max_ch_diff_y, abs(ch_x - r["charge_amp"]))

        if r["converged"]:
            n_conv += 1
        else:
            nc_tpp[r["tpp"]] += 1
            nc_ansatz[r["ansatz"]] += 1
            max_nc_residual = max(max_nc_residual, r["residual"])

    if n_conv != 1050:
        raise ValueError(f"Expected 1050 converged runs, got {n_conv}")

    # 3. Phase-diagram winner consistency (allowing 8-decimal rounding ties)
    by_key = {}
    for r in runs:
        by_key.setdefault((r["tpp"], r["delta_pd"], r["doping"]), []).append(r)

    exact_matches = 0
    rounding_ties = 0
    pd_conv = 0
    stripe_beats_uniform = 0
    max_stripe_gain = 0.0
    max_apparent_sc_gain = -1.0
    winner_counts = Counter()

    for row in pd:
        key = (row["tpp"], row["delta_pd"], row["doping"])
        sub = by_key[key]
        if len(sub) != 15:
            raise ValueError(f"Expected 15 runs for {key}, got {len(sub)}")
        best = min(sub, key=lambda x: x["energy_per_cu"])
        if abs(best["energy_per_cu"] - row["energy_per_cu"]) > 1e-12:
            raise ValueError(f"Energy mismatch at {key}: {row['energy_per_cu']} vs {best['energy_per_cu']}")
        if best["ansatz"] == row["winner"] and best["period"] == row["winner_period"]:
            exact_matches += 1
        else:
            # Verify the declared winner achieves the identical rounded energy
            win_candidates = [x for x in sub if x["ansatz"] == row["winner"] and x["period"] == row["winner_period"]]
            if not win_candidates or abs(win_candidates[0]["energy_per_cu"] - best["energy_per_cu"]) > 1e-12:
                raise ValueError(f"Non-tie winner mismatch at {key}")
            rounding_ties += 1
        if row["converged"]:
            pd_conv += 1
        winner_counts[row["winner"]] += 1
        s_gain = min(row["e_uniform_afm_pm"], row["e_uniform_dwave"]) - row["energy_per_cu"]
        if s_gain > 0.0:
            stripe_beats_uniform += 1
        max_stripe_gain = max(max_stripe_gain, s_gain)
        sc_gain = row["e_stripe_non_sc"] - min(row["e_stripe_inphase_dwave"], row["e_stripe_antiphase_pdw"])
        max_apparent_sc_gain = max(max_apparent_sc_gain, sc_gain)

    if pd_conv != 71:
        raise ValueError(f"Expected 71 converged phase_diagram winners, got {pd_conv}")

    # 4. Monotonic charge-transfer trend across delta_pd
    ct_rows = []
    for dpd in params["delta_pds_eV"]:
        sub = [r for r in pd if r["delta_pd"] == dpd]
        nd_mean = sum(r["nd"] for r in sub) / len(sub)
        np_mean = sum(r["np"] for r in sub) / len(sub)
        frac_mean = sum(r["nd"] / (1.0 + r["doping"]) for r in sub) / len(sub)
        sp_mean = sum(r["spin_amp"] for r in sub) / len(sub)
        ch_mean = sum(r["charge_amp"] for r in sub) / len(sub)
        ct_rows.append((dpd, jeff_table[dpd], nd_mean, np_mean, frac_mean, sp_mean, ch_mean))
    for i in range(len(ct_rows) - 1):
        if not (ct_rows[i][2] < ct_rows[i + 1][2] and ct_rows[i][3] > ct_rows[i + 1][3] and ct_rows[i][4] < ct_rows[i + 1][4]):
            raise ValueError("Non-monotonic charge-transfer trend across delta_pd")

    sign_audit = verify_bdg_pairing_sign(solve_src)

    return {
        "max_jeff_err": max_jeff_err,
        "max_nh_err": max_nh_err,
        "max_nd_np_err": max_nd_np_err,
        "max_cx_err": max_cx_err,
        "max_dw_err": max_dw_err,
        "max_dw_amp": max_dw_amp,
        "max_pdw_amp": max_pdw_amp,
        "max_dw_inphase": max_dw_inphase,
        "max_nc_residual": max_nc_residual,
        "max_ch_diff_y": max_ch_diff_y,
        "n_conv": n_conv,
        "nc_tpp": dict(sorted(nc_tpp.items())),
        "nc_ansatz": dict(sorted(nc_ansatz.items())),
        "pd_conv": pd_conv,
        "exact_matches": exact_matches,
        "rounding_ties": rounding_ties,
        "stripe_beats_uniform": stripe_beats_uniform,
        "max_stripe_gain": max_stripe_gain,
        "max_apparent_sc_gain": max_apparent_sc_gain,
        "winner_counts": dict(sorted(winner_counts.items())),
        "ct_rows": ct_rows,
        "sign_audit": sign_audit,
    }


def _gz_bytes(obj_bytes: bytes) -> bytes:
    return gzip.compress(obj_bytes, compresslevel=9, mtime=0)


def run_tamper_tests(raw_map, prod, smoke, solve_src):
    tests = []

    def expect_fail(name: str, fn) -> None:
        try:
            fn()
        except Exception:
            tests.append((name, True))
        else:
            tests.append((name, False))

    # Manifest-level tamper tests (3)
    def t_manifest_sha():
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            for k, v in raw_map.items():
                (d / k).write_bytes(v)
            m = json.loads((ROOT / "data" / "manifest.json").read_text(encoding="utf-8"))
            m["artifacts"]["results.json.gz"]["sha256"] = "0" * 64
            (d / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
            load_manifest_and_verify_hashes(d)

    def t_manifest_bytes():
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            for k, v in raw_map.items():
                (d / k).write_bytes(v)
            m = json.loads((ROOT / "data" / "manifest.json").read_text(encoding="utf-8"))
            m["artifacts"]["solve.cpp.gz"]["bytes"] += 1
            (d / "manifest.json").write_text(json.dumps(m), encoding="utf-8")
            load_manifest_and_verify_hashes(d)

    def t_manifest_missing():
        with tempfile.TemporaryDirectory() as td:
            d = Path(td)
            for k, v in raw_map.items():
                if k != "results_smoke.json.gz":
                    (d / k).write_bytes(v)
            (d / "manifest.json").write_bytes((ROOT / "data" / "manifest.json").read_bytes())
            load_manifest_and_verify_hashes(d)

    # Dataset / physics-level tamper tests (9)
    def t_jeff():
        p2 = copy.deepcopy(prod)
        p2["phase_diagram"][0]["jeff"] += 1e-4
        verify_dataset(p2, smoke, solve_src)

    def t_hole_cons():
        p2 = copy.deepcopy(prod)
        p2["runs"][0]["n_hole"] += 1e-3
        verify_dataset(p2, smoke, solve_src)

    def t_orbital_sum():
        p2 = copy.deepcopy(prod)
        p2["runs"][0]["np"] += 1e-3
        verify_dataset(p2, smoke, solve_src)

    def t_charge_profile():
        p2 = copy.deepcopy(prod)
        p2["runs"][0]["cu_charge_x"][0] += 1e-2
        verify_dataset(p2, smoke, solve_src)

    def t_dwave_nonzero():
        p2 = copy.deepcopy(prod)
        p2["runs"][0]["d_wave_amp"] = 0.05
        verify_dataset(p2, smoke, solve_src)

    def t_conv_count():
        p2 = copy.deepcopy(prod)
        p2["runs"][0]["converged"] = False
        verify_dataset(p2, smoke, solve_src)

    def t_winner_energy():
        p2 = copy.deepcopy(prod)
        p2["phase_diagram"][0]["energy_per_cu"] -= 0.01
        verify_dataset(p2, smoke, solve_src)

    def t_pairing_sign_line():
        s2 = solve_src.replace(
            "out.dx[ic] += -0.5 * vpair * 0.5 * px_val;",
            "out.dx[ic] += +0.5 * vpair * 0.5 * px_val;",
        )
        verify_dataset(prod, smoke, s2)

    def t_row_count():
        p2 = copy.deepcopy(prod)
        p2["runs"].pop()
        verify_dataset(p2, smoke, solve_src)

    expect_fail("manifest_sha256_mismatch", t_manifest_sha)
    expect_fail("manifest_byte_size_mismatch", t_manifest_bytes)
    expect_fail("manifest_missing_artifact", t_manifest_missing)
    expect_fail("tampered_jeff", t_jeff)
    expect_fail("tampered_hole_conservation", t_hole_cons)
    expect_fail("tampered_orbital_sum", t_orbital_sum)
    expect_fail("tampered_charge_profile", t_charge_profile)
    expect_fail("tampered_dwave_amp", t_dwave_nonzero)
    expect_fail("tampered_convergence_count", t_conv_count)
    expect_fail("tampered_winner_energy", t_winner_energy)
    expect_fail("tampered_pairing_sign_line", t_pairing_sign_line)
    expect_fail("tampered_row_count", t_row_count)

    passed = sum(1 for _, ok in tests if ok)
    if passed != len(tests):
        failed = [n for n, ok in tests if not ok]
        raise RuntimeError(f"Tamper test(s) did not fail closed: {failed}")
    return passed, len(tests)


def main():
    data_dir = ROOT / "data"
    raw_map = load_manifest_and_verify_hashes(data_dir)
    prod = json.loads(gzip.decompress(raw_map["results.json.gz"]).decode("utf-8"))
    smoke = json.loads(gzip.decompress(raw_map["results_smoke.json.gz"]).decode("utf-8"))
    solve_src = gzip.decompress(raw_map["solve.cpp.gz"]).decode("utf-8")

    stats = verify_dataset(prod, smoke, solve_src)
    tamper_ok, tamper_total = run_tamper_tests(raw_map, prod, smoke, solve_src)

    sa = stats["sign_audit"]
    print("PC-002495 VERIFICATION PASSED")
    print(f"manifest_artifacts_verified: 4/4")
    print(f"production_rows: phase_diagram=72, runs=1080 (smoke: 1, 5)")
    print(f"max_jeff_formula_err_eV: {stats['max_jeff_err']:.3e}")
    print(f"max_hole_conservation_err: {stats['max_nh_err']:.3e}")
    print(f"max_nd_plus_2np_err: {stats['max_nd_np_err']:.3e}")
    print(f"max_cu_charge_x_err: {stats['max_cx_err']:.3e}")
    print(f"max_cu_dwave_x_err: {stats['max_dw_err']:.3e}")
    print(f"runs_converged: {stats['n_conv']}/1080 (non_conv_tpp={stats['nc_tpp']}, max_residual={stats['max_nc_residual']:.8f})")
    print(f"phase_diagram_converged: {stats['pd_conv']}/72")
    print(f"winner_recheck: exact={stats['exact_matches']}/72, rounding_ties={stats['rounding_ties']}/72")
    print(f"stripe_beats_uniform: {stats['stripe_beats_uniform']}/72 (max_gain_eV={stats['max_stripe_gain']:.6f})")
    print(f"nominal_winners: {stats['winner_counts']}")
    print(f"pairing_collapse: max_d_wave_amp={stats['max_dw_amp']:.1e}, max_d_wave_inphase={stats['max_dw_inphase']:.1e}, max_pdw_amp={stats['max_pdw_amp']:.1e}")
    print(f"max_apparent_sc_gain_eV: {stats['max_apparent_sc_gain']:.6f} (metastable HF basins, NOT pairing)")
    print(f"max_charge_amp_minus_x_avg: {stats['max_ch_diff_y']:.6f}")
    print(f"bdg_sign_audit: s_num={sa['s_num']:.10f}, s_ana={sa['s_ana']:.10f}, out_dx_over_delta={sa['ratio']:.6f} (<0 repulsive)")
    print("charge_transfer_table:")
    for dpd, jeff, nd, np_, frac, sp, ch in stats["ct_rows"]:
        print(f"  delta_pd={dpd:.1f} jeff={jeff:.8f} nd={nd:.4f} np={np_:.4f} nd_frac={frac:.4f} spin_amp={sp:.4f} charge_amp={ch:.4f}")
    print(f"tamper_tests_rejected: {tamper_ok}/{tamper_total}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
