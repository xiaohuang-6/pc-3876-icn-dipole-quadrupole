#!/usr/bin/env python3
"""Self-contained pure-stdlib verifier for PC-3876 (3D MHD MagIC suite + toy-SDE audit)."""

import gzip
import hashlib
import json
import math
import os
import shutil
import sys
import tempfile


ROOT = os.path.dirname(os.path.abspath(__file__))
U_CRIT_D = 20.0 / 11.0
Q_H = 5.0 / 7.0
Q_C = 5.0 / 3.0
Q_DB = 1.4
Q_FLOOR = 0.4


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def sha256_file(path):
    h = hashlib.sha256()
    with open(path, "rb") as f:
        while True:
            chunk = f.read(1 << 20)
            if not chunk:
                break
            h.update(chunk)
    return h.hexdigest()


def assert_true(cond, msg):
    if not cond:
        raise AssertionError(msg)


def u_exact(t, amp, w, tp=6.0, t0=0.0):
    z0 = (t0 - tp - w * w) / (math.sqrt(2.0) * w)
    z1 = (t - tp - w * w) / (math.sqrt(2.0) * w)
    return (
        amp
        * w
        * math.sqrt(math.pi / 2.0)
        * math.exp(0.5 * w * w - (t - tp))
        * (math.erf(z1) - math.erf(z0))
    )


def sim_2mode_mhd(t_end, amp, t0, w, d0, m0, p, dt=0.005):
    tau_u = p["tau_u"]
    r_d = p["r_d"]
    c_du = p["c_du"]
    q = p["q"]
    r_m = p["r_m"]
    c_mu = p["c_mu"]
    c_md = p["c_md"]
    n = int(round(t_end / dt)) + 1
    d, m, u = d0, m0, 0.0
    d_min = d
    t_min = 0.0
    m_max = m
    ds = [d]
    ms = [m]
    for k in range(n - 1):
        t = k * dt
        pk = amp * math.exp(-0.5 * ((t - t0) / w) ** 2) if amp > 0.0 else 0.0
        u += dt * (pk - u) / tau_u
        dd = r_d * (1.0 + c_du * u - d * d - q * (m * m - 1.0)) * d
        dm = r_m * (1.0 + c_mu * u - m * m - c_md * (d * d - 1.0)) * m
        d = max(1e-5, min(15.0, d + dt * dd))
        m = max(1e-5, min(15.0, m + dt * dm))
        ds.append(d)
        ms.append(m)
        if d < d_min:
            d_min = d
            t_min = (k + 1) * dt
        if m > m_max:
            m_max = m
    return d_min, t_min, m_max, ds, ms


def drift(d, m, q, u):
    dd = (1.0 + 0.4 * u - d * d - q * m * m) * d
    dm = (0.6 + u - m * m - 1.4 * d * d) * m
    return dd, dm


def weighted_potential(d, m, q, u):
    return (
        -0.7 * (1.0 + 0.4 * u) * d * d
        + 0.35 * (d ** 4)
        - 0.5 * q * (0.6 + u) * m * m
        + 0.25 * q * (m ** 4)
        + 0.7 * q * d * d * m * m
    )


def check_theorems():
    # Theorem 1: exact fixed points, Jacobian eigenvalues, codimension-2 point, trapping threshold
    assert_true(abs(U_CRIT_D - 20.0 / 11.0) < 1e-15, "u_d mismatch")
    # Dipole branch eigenvalue in m is 0.6 + u - 1.4*(1 + 0.4*u) = 0.44*u - 0.8
    assert_true(abs(0.44 * U_CRIT_D - 0.8) < 1e-14, "dipole instability threshold failed")
    # Codimension-2 organizing center q_h = 5/7, u_d = 20/11
    u_q_at_qh = (1.0 - 0.6 * Q_H) / (Q_H - 0.4)
    assert_true(abs(u_q_at_qh - U_CRIT_D) < 1e-14, "codim-2 identity failed")
    assert_true(abs(1.0 - 1.4 * Q_H) < 1e-14, "mixed-mode determinant at q_h failed")
    # Quadrupole trapping threshold q_c = 5/3 at u = 0
    assert_true(abs(1.0 - 0.6 * Q_C) < 1e-14, "q_c identity failed")

    # Verify mixed-mode equilibrium satisfies drift == 0 across both branches
    samples = [
        (0.35, 3.0),
        (0.55, 2.5),
        (0.90, 1.5),
        (1.40, 1.0),
        (2.00, 0.0),
    ]
    for q, u in samples:
        det = 1.0 - 1.4 * q
        d2 = (1.0 - 0.6 * q + (0.4 - q) * u) / det
        m2 = (0.44 * u - 0.8) / det
        assert_true(d2 > 0.0 and m2 > 0.0, "expected valid mixed mode")
        dd, dm = drift(math.sqrt(d2), math.sqrt(m2), q, u)
        assert_true(abs(dd) < 1e-13 and abs(dm) < 1e-13, "mixed mode drift nonzero")

    # Verify q <= 0.4 guarantees strictly growing d* for all u > u_d
    for u in [2.0, 10.0, 100.0]:
        d2 = (1.0 - 0.6 * Q_FLOOR + (0.4 - Q_FLOOR) * u) / (1.0 - 1.4 * Q_FLOOR)
        assert_true(d2 > 1.0, "q=0.4 dipole floor violated")
        assert_true(abs(d2 - (1.0 - 0.24) / (1.0 - 0.56)) < 1e-14, "q=0.4 constant d2 violated")

    # Theorem 2: weighted potential gradient identity & unique detailed-balance slice q = 1.4
    eps = 1e-6
    for q, u, d, m in [(0.5, 0.4, 0.8, 0.3), (1.4, 0.0, 0.6, 0.5), (2.0, 1.2, 0.4, 0.7)]:
        dd, dm = drift(d, m, q, u)
        dv_dd = (weighted_potential(d + eps, m, q, u) - weighted_potential(d - eps, m, q, u)) / (2.0 * eps)
        dv_dm = (weighted_potential(d, m + eps, q, u) - weighted_potential(d, m - eps, q, u)) / (2.0 * eps)
        assert_true(abs(1.4 * dd + dv_dd) < 1e-8, "weighted gradient d mismatch")
        assert_true(abs(q * dm + dv_dm) < 1e-8, "weighted gradient m mismatch")
        # Drift curl = d(dd)/dm - d(dm)/dd = 2*(1.4 - q)*d*m
        fdd_m = (drift(d, m + eps, q, u)[0] - drift(d, m - eps, q, u)[0]) / (2.0 * eps)
        fdm_d = (drift(d + eps, m, q, u)[1] - drift(d - eps, m, q, u)[1]) / (2.0 * eps)
        curl_exact = 2.0 * (1.4 - q) * d * m
        assert_true(abs((fdd_m - fdm_d) - curl_exact) < 1e-8, "drift curl identity failed")

    # Unforced barrier at q = 1.4: U = V / 1.4
    u_dip = weighted_potential(1.0, 0.0, Q_DB, 0.0) / 1.4
    u_quad = weighted_potential(0.0, math.sqrt(0.6), Q_DB, 0.0) / 1.4
    delta_u = u_quad - u_dip
    assert_true(abs(u_dip + 0.25) < 1e-14, "U_dip mismatch")
    assert_true(abs(u_quad + 0.09) < 1e-14, "U_quad mismatch")
    assert_true(abs(delta_u - 0.16) < 1e-14, "Delta U mismatch")
    kramers_exp_max_sig = -2.0 * delta_u / (0.065 ** 2)

    # Theorem 3: exact lag filter vs Euler step across all 4 widths
    filter_summary = []
    for sh in range(4):
        w = 0.1 * (3.0 ** sh)
        u_num = 0.0
        dt = 0.002
        max_euler_err = 0.0
        u_unit_max = 0.0
        t_unit_max = 0.0
        gam_7p1 = 0.0
        dur_7p1 = 0.0
        for k in range(15000):
            t = dt * k
            pump = math.exp(-0.5 * ((t - 6.0) / w) ** 2)
            u_num += dt * (pump - u_num)
            ue = u_exact((k + 1) * dt, 1.0, w)
            err = abs(u_num - ue)
            if err > max_euler_err:
                max_euler_err = err
            if ue > u_unit_max:
                u_unit_max = ue
                t_unit_max = (k + 1) * dt
            g = 0.44 * 7.1 * ue - 0.8
            if g > 0.0:
                gam_7p1 += g * dt
                dur_7p1 += dt
        assert_true(max_euler_err < 1e-3, "lag filter Euler mismatch at w=%.1f" % w)
        filter_summary.append({
            "shard": sh,
            "width": w,
            "u_unit_max": u_unit_max,
            "t_pk": t_unit_max,
            "u_max_at_7p1": 7.1 * u_unit_max,
            "dur_7p1": dur_7p1,
            "gamma_7p1": gam_7p1,
            "max_euler_err": max_euler_err,
            "trunc_phi": 0.5 * math.erfc((6.0 / w) / math.sqrt(2.0)),
        })

    assert_true(filter_summary[0]["u_max_at_7p1"] < U_CRIT_D, "sh=0 should stay below u_d")
    assert_true(filter_summary[1]["u_max_at_7p1"] > U_CRIT_D, "sh=1 should exceed u_d")

    # Theorem 3 corollary: small-w impulsive limit J = A*w*sqrt(2*pi) at w=0.002
    imp_rows = []
    w_imp = 0.002
    dt_imp = 0.0001
    n_imp = int(round(12.0 / dt_imp))
    for amp in [500.0, 1000.0, 2000.0, 5000.0, 10000.0]:
        j_area = amp * w_imp * math.sqrt(2.0 * math.pi)
        gam_imp = 0.0 if j_area <= U_CRIT_D else 0.44 * (j_area - U_CRIT_D) - 0.8 * math.log(j_area / U_CRIT_D)
        gam_ex = 0.0
        u_pk_ex = 0.0
        for k in range(int(round(5.98 / dt_imp)), n_imp):
            t = (k + 0.5) * dt_imp
            ue = u_exact(t, amp, w_imp)
            if ue > u_pk_ex:
                u_pk_ex = ue
            g = 0.44 * ue - 0.8
            if g > 0.0:
                gam_ex += g * dt_imp
        assert_true(abs(gam_ex - gam_imp) < 0.01, "impulsive Gamma mismatch at A=%.1f" % amp)
        assert_true(abs(u_pk_ex - j_area) / j_area < 0.01, "impulsive u_max mismatch at A=%.1f" % amp)
        imp_rows.append({
            "w": w_imp,
            "A": amp,
            "J": j_area,
            "u_max_exact": u_pk_ex,
            "gamma_exact": gam_ex,
            "gamma_imp": gam_imp,
        })
    assert_true(imp_rows[-1]["gamma_imp"] > 18.0, "impulsive Gamma(A=10000,w=0.002) check failed")

    return {
        "delta_u_q1p4": delta_u,
        "kramers_exp_sig0p065": kramers_exp_max_sig,
        "filter_summary": filter_summary,
        "impulsive_limit": imp_rows,
    }


def check_earth_scaling():
    r_cmb = 3480.0e3
    r_icb = 1221.0e3
    rho_ic = 13000.0
    l_h = 7.5e5
    k_ic = 70.0
    cp_ic = 750.0
    kappa_ic = k_ic / (rho_ic * cp_ic)
    sec_yr = 365.25 * 86400.0
    tau_f = 100.0 * sec_yr
    mu0 = 4.0 * math.pi * 1.0e-7

    radii_km = [250, 400, 500, 700]
    rows = []
    for r_km in radii_km:
        r0 = r_km * 1.0e3
        m0 = (4.0 / 3.0) * math.pi * (r0 ** 3) * rho_ic
        e_l = m0 * l_h
        q_l_tw = e_l / tau_f * 1.0e-12
        tau_diff_yr = (r0 ** 2) / (math.pi * math.pi * kappa_ic) / sec_yr
        q_diff_tw = e_l / (tau_diff_yr * sec_yr) * 1.0e-12
        rows.append({
            "r0_km": r_km,
            "frac_vol": (r0 / r_icb) ** 3,
            "E_L_J": e_l,
            "Q_L_100yr_TW": q_l_tw,
            "ratio_15TW": q_l_tw / 15.0,
            "tau_diff_Myr": tau_diff_yr * 1.0e-6,
            "Q_diff_TW": q_diff_tw,
        })

    ohm_rows = []
    for sig_msm in [0.5, 1.0, 1.5]:
        eta = 1.0 / (mu0 * sig_msm * 1.0e6)
        tau_eta_kyr = (r_cmb ** 2) / (math.pi * math.pi * eta) / (sec_yr * 1.0e3)
        ohm_rows.append({
            "sigma_MSm": sig_msm,
            "eta_m2s": eta,
            "tau_eta_kyr": tau_eta_kyr,
        })

    return {"latent_rows": rows, "ohm_rows": ohm_rows}


def verify_directory(root_dir):
    manifest_path = os.path.join(root_dir, "data", "manifest.json")
    with open(manifest_path, "r") as f:
        manifest = json.load(f)

    # 1. Verify exact SHA-256 digests of submission/ and data/ artifacts
    for rel, info in sorted(manifest["files"].items()):
        full = os.path.join(root_dir, rel)
        assert_true(os.path.isfile(full), "missing file: %s" % rel)
        got = sha256_file(full)
        assert_true(got == info["sha256"], "sha256 mismatch for %s" % rel)
        assert_true(os.path.getsize(full) == info["bytes"], "size mismatch for %s" % rel)

    # 2. Verify solve_original.cpp dispatches pc==3876 to dynamo()
    orig_src_path = os.path.join(root_dir, "submission", "solve_original.cpp")
    with open(orig_src_path, "r") as f:
        orig_src = f.read()
    assert_true("if(pc==3876)return dynamo(idx);" in orig_src, "pc==3876 dispatch check failed")
    assert_true("setprecision(10)" not in orig_src.split("string dynamo(")[1].split("string mantle(")[0],
                "dynamo setprecision expectation changed")

    # 3. Verify theorems & Earth scaling
    th = check_theorems()
    earth = check_earth_scaling()

    # 4. Full scan of all 4,096 archived replicas in data/results_0..3.json.gz
    shard_stats = []
    expected_t = [0.25 * k for k in range(120)]
    for sh in range(4):
        gz_path = os.path.join(root_dir, "data", "results_%d.json.gz" % sh)
        with gzip.open(gz_path, "rb") as f:
            raw = f.read()
        exp_raw = manifest["raw_shards"]["results_%d.json" % sh]
        assert_true(len(raw) == exp_raw["bytes"], "raw byte length mismatch shard %d" % sh)
        assert_true(sha256_bytes(raw) == exp_raw["sha256"], "raw sha256 mismatch shard %d" % sh)
        doc = json.loads(raw.decode("utf-8"))
        assert_true(doc["pc"] == 3876 and doc["shard"] == sh and doc["target"] == 1024,
                    "header mismatch shard %d" % sh)
        reps = doc["replicas"]
        assert_true(len(reps) == 1024, "replica count mismatch shard %d" % sh)

        w = 0.1 * (3.0 ** sh)
        uu = [u_exact(0.01 * k, 1.0, w) for k in range(3001)]
        u_unit_pk = max(uu)
        rev_ctrl = dom_ctrl = rev_pulse = dom_pulse = 0
        end_p = end_n = end_q = end_t = 0
        end_q_lt = end_q_ge = end_n_lt = end_n_ge = 0
        cross_ud = 0
        m_pos_dom = m_neg_dom = 0
        q_le04_n = q_le04_rev = q_le04_dom = 0
        q_lt_qh_n = q_lt_qh_dom = q_lt_qh_rev = 0
        sc_rev_checked = 0
        max_u0_err = 0.0
        max_gam = 0.0
        seen_seeds = set()

        for idx, r in enumerate(reps):
            exp_seed = 3876 * 1000000000 + sh * 1000000 + idx
            assert_true(r["seed"] == exp_seed, "seed mismatch shard %d idx %d" % (sh, idx))
            assert_true(exp_seed not in seen_seeds, "duplicate seed")
            seen_seeds.add(exp_seed)
            assert_true(abs(r["width"] - w) < 1e-5, "width mismatch shard %d" % sh)
            amp = r["buoyancy"]
            q = r["mode_coupling"]
            sig = r["noise"]
            assert_true(0.1 <= amp <= 7.1 + 1e-5, "amp out of range")
            assert_true(0.35 <= q <= 2.15 + 1e-5, "q out of range")
            assert_true(0.005 <= sig <= 0.065 + 1e-5, "noise out of range")

            tr0, tr1 = r["traces"]
            assert_true(len(tr0) == 120 and len(tr1) == 120, "trace length mismatch")
            for k in range(120):
                row0 = tr0[k]
                row1 = tr1[k]
                assert_true(abs(row0[0] - expected_t[k]) < 1e-9 and abs(row1[0] - expected_t[k]) < 1e-9,
                            "time grid mismatch")
                assert_true(row0[3] == 0.0, "control u nonzero")
                for val in row0 + row1:
                    assert_true(math.isfinite(val), "non-finite value in shard %d" % sh)

            # Check step-0 timestamp offset bug: row labeled t=0 actually holds u(dt=0.002)
            u0_exp = 0.002 * amp * math.exp(-0.5 * (6.0 / w) ** 2)
            u0_err = abs(tr1[0][3] - u0_exp)
            if u0_err > max_u0_err:
                max_u0_err = u0_err

            if any(row[1] < 0.0 for row in tr0):
                rev_ctrl += 1
            if any(abs(row[2]) > abs(row[1]) for row in tr0):
                dom_ctrl += 1

            had_rev = any(row[1] < 0.0 for row in tr1)
            had_dom = any(abs(row[2]) > abs(row[1]) for row in tr1)
            if had_rev:
                rev_pulse += 1
            if had_dom:
                dom_pulse += 1
                pk_row = max(tr1, key=lambda x: abs(x[2]))
                if pk_row[2] >= 0.0:
                    m_pos_dom += 1
                else:
                    m_neg_dom += 1

            u_pk = amp * u_unit_pk
            if u_pk > U_CRIT_D:
                cross_ud += 1
            gam = 0.0
            if u_pk > U_CRIT_D:
                for u0v in uu:
                    gv = 0.44 * amp * u0v - 0.8
                    if gv > 0.0:
                        gam += gv * 0.01
            if gam > max_gam:
                max_gam = gam

            if q <= Q_FLOOR:
                q_le04_n += 1
                if had_rev:
                    q_le04_rev += 1
                if had_dom:
                    q_le04_dom += 1
            if q < Q_H:
                q_lt_qh_n += 1
                if had_dom:
                    q_lt_qh_dom += 1
                if had_rev:
                    q_lt_qh_rev += 1
                    uq = (1.0 - 0.6 * q) / (q - 0.4)
                    assert_true(q > Q_FLOOR and max(row[3] for row in tr1) > uq,
                                "supercritical reversal violated u_max > u_q(q)")
                    sc_rev_checked += 1

            de, me = tr1[-1][1], tr1[-1][2]
            if de > 0.5 and abs(me) < 0.3:
                end_p += 1
            elif de < -0.5 and abs(me) < 0.3:
                end_n += 1
                if q < Q_C:
                    end_n_lt += 1
                else:
                    end_n_ge += 1
            elif abs(de) < 0.3 and abs(me) > 0.5:
                end_q += 1
                if q < Q_C:
                    end_q_lt += 1
                else:
                    end_q_ge += 1
            else:
                end_t += 1

        assert_true(rev_ctrl == 0 and dom_ctrl == 0, "unexpected control reversal/takeover")
        assert_true(q_le04_rev == 0, "q<=0.4 reversal violated Theorem 1")
        assert_true(max_u0_err < 1e-6, "step-0 offset check failed")

        shard_stats.append({
            "shard": sh,
            "width": w,
            "cross_ud": cross_ud,
            "max_gam": max_gam,
            "rev_pulse": rev_pulse,
            "dom_pulse": dom_pulse,
            "m_pos_dom": m_pos_dom,
            "m_neg_dom": m_neg_dom,
            "end_p": end_p,
            "end_n": end_n,
            "end_q": end_q,
            "end_t": end_t,
            "end_n_lt": end_n_lt,
            "end_n_ge": end_n_ge,
            "end_q_lt": end_q_lt,
            "end_q_ge": end_q_ge,
            "q_le04_n": q_le04_n,
            "q_le04_dom": q_le04_dom,
            "q_le04_rev": q_le04_rev,
            "q_lt_qh_n": q_lt_qh_n,
            "q_lt_qh_dom": q_lt_qh_dom,
            "q_lt_qh_rev": q_lt_qh_rev,
            "sc_rev_checked": sc_rev_checked,
            "max_u0_err": max_u0_err,
        })

    # Verify exact expected theorem signatures in archived data
    assert_true(shard_stats[0]["cross_ud"] == 0 and shard_stats[0]["dom_pulse"] == 0, "sh=0 theorem failed")
    assert_true(shard_stats[1]["cross_ud"] == 434 and shard_stats[1]["dom_pulse"] == 0, "sh=1 delay failed")
    assert_true(shard_stats[2]["q_lt_qh_dom"] == 0 and shard_stats[2]["dom_pulse"] == 60, "sh=2 q_h split failed")
    assert_true(shard_stats[3]["rev_pulse"] == 402 and shard_stats[3]["dom_pulse"] == 522, "sh=3 counts mismatch")

    # 5. Cross-check repaired_stats.json consistency
    with open(os.path.join(root_dir, "data", "repaired_stats.json"), "r") as f:
        rep = json.load(f)
    assert_true(rep["pc"] == 3876 and rep["replicas_per_shard"] == 1024, "repaired header mismatch")
    conv = rep["strong_convergence_vs_heun_dt0p0005"]
    assert_true(len(conv) == 4, "convergence table length mismatch")
    assert_true(conv[0]["rms_l2"] > conv[1]["rms_l2"] > conv[2]["rms_l2"] > conv[3]["rms_l2"],
                "strong convergence not monotone")
    for sh in range(4):
        assert_true(rep["orig_full_t30_em"][sh]["ctrl_rev"] == 0, "ctrl rev nonzero in orig_full")
        assert_true(rep["repaired_untrunc_t150_em"][sh]["ctrl_rev"] == 0, "ctrl rev nonzero in repaired")
        assert_true(rep["repaired_untrunc_t150_em"][sh]["q_le_04_rev"] == 0, "q<=0.4 rev nonzero in repaired")
        assert_true(rep["repaired_untrunc_t150_em"][sh]["end_quad_q_lt_qc"] <= 1, "q<qc trapping unresolved")
    # orig_full_t30_em reuses one std::normal_distribution (different polar stream from per-call nd)
    assert_true(rep["orig_full_t30_em"][3]["rev"] == 391 and shard_stats[3]["rev_pulse"] == 402,
                "expected sh=3 rev counts mismatch")
    step0 = rep["step0_precision_demo"]
    assert_true(abs(step0["d_diff_exact"] - step0["d_diff_expected"]) < 1e-14, "step-0 CRN identity failed")
    assert_true(abs(step0["m_diff_exact"] - step0["m_diff_expected"]) < 1e-14, "step-0 CRN m identity failed")

    # 6. Verify per-call normal_distribution replay matches solve_original.cpp stream
    pcr = rep["per_call_nd_replay"]
    assert_true(len(pcr) == 4, "per_call_nd_replay length mismatch")
    for row in pcr:
        a = row["agg"]
        assert_true(a["ctrl_rev"] == 0 and a["q_le_04_rev"] == 0, "per_call_nd invariant failed")
    pcr_map = {(r["untrunc"], r["agg"]["shard"]): r["agg"] for r in pcr}
    assert_true(pcr_map[(0, 2)]["rev"] == 36 and pcr_map[(0, 2)]["dom"] == 60, "per_call sh=2 trunc mismatch")
    assert_true(
        pcr_map[(0, 3)]["rev"] == 405
        and pcr_map[(0, 3)]["dom"] == 524
        and pcr_map[(0, 3)]["m_pos_dom"] == 425
        and pcr_map[(0, 3)]["m_neg_dom"] == 99,
        "per_call sh=3 trunc mismatch",
    )
    assert_true(
        pcr_map[(1, 3)]["rev"] == 370
        and pcr_map[(1, 3)]["dom"] == 492
        and pcr_map[(1, 3)]["m_pos_dom"] == 242
        and pcr_map[(1, 3)]["m_neg_dom"] == 250,
        "per_call sh=3 untrunc mismatch",
    )

    # 7. Verify slow q < 5/3 relaxation check at t=150 vs t=500 (sh=3, i=806)
    sl = rep["sh3_slow_relaxation_check"]
    assert_true(sl["idx"] == 806 and sl["q"] < Q_C, "slow relaxation parameter mismatch")
    assert_true(sl["class_t150"] == 2 and sl["class_t500"] == 0 and sl["d_t500"] > 0.9,
                "slow relaxation recovery check failed")

    # 8. Verify (A, w) takeover sweep beyond archived A<=7.1 box
    aw = rep["aw_dependence_sweep"]
    assert_true(len(aw) == 17, "aw_dependence_sweep length mismatch")
    by_w = {}
    for e in aw:
        w = e["w"]
        amp = e["A"]
        t_end = e["t_end"]
        assert_true(e["n"] == 400 and e["q_le_04_rev"] == 0, "aw sweep invariant failed")
        dt_g = min(0.0005, w / 20.0)
        ng = int(round(t_end / dt_g))
        u_pk = 0.0
        dur = 0.0
        gam = 0.0
        for k in range(ng):
            t = (k + 0.5) * dt_g
            ue = u_exact(t, amp, w)
            if ue > u_pk:
                u_pk = ue
            g = 0.44 * ue - 0.8
            if g > 0.0:
                gam += g * dt_g
                dur += dt_g
        assert_true(abs(e["u_max"] - u_pk) < 1e-4 * max(1.0, u_pk), "aw u_max mismatch")
        assert_true(abs(e["dur"] - dur) < 2e-3, "aw dur mismatch")
        assert_true(abs(e["gamma"] - gam) < 1e-3 * max(1.0, gam), "aw gamma mismatch")
        if abs(w - 0.002) < 1e-9 and amp >= 500.0:
            j_area = amp * w * math.sqrt(2.0 * math.pi)
            assert_true(abs(e["u_max"] - j_area) / j_area < 0.01, "aw w=0.002 J mismatch")
        by_w.setdefault(round(w, 6), []).append(e)

    assert_true(sorted(by_w.keys()) == [0.002, 0.1, 0.3], "aw sweep widths mismatch")
    for wk, rows in by_w.items():
        rows_s = sorted(rows, key=lambda x: x["A"])
        assert_true(rows_s[0]["A"] == 7.1 and rows_s[0]["dom"] == 0, "aw A=7.1 dom nonzero at w=%s" % wk)
        for j in range(len(rows_s) - 1):
            assert_true(rows_s[j]["dom"] <= rows_s[j + 1]["dom"], "aw dom non-monotone at w=%s" % wk)
        assert_true(rows_s[-1]["dom"] >= 350, "aw high-A takeover failed at w=%s" % wk)
    w03 = {e["A"]: e for e in by_w[0.3]}
    assert_true(w03[30.0]["dom"] >= 350, "w=0.3 A=30 takeover expected high")
    w002 = {e["A"]: e for e in by_w[0.002]}
    assert_true(w002[2000.0]["dom"] > 0 and w002[10000.0]["dom"] == 400, "w=0.002 high-A takeover failed")

    # 9. Verify noisy subthreshold Regime-II test (q=0.5, u=0.95*u_q=6.65, sigma=0.065)
    r2 = rep["regime2_noisy_subthreshold_test"]
    u_q_r2 = (1.0 - 0.6 * r2["q"]) / (r2["q"] - 0.4)
    assert_true(abs(r2["u_q"] - u_q_r2) < 1e-12, "regime2 u_q mismatch")
    assert_true(abs(r2["u_const"] - 0.95 * u_q_r2) < 1e-12, "regime2 u_const mismatch")
    assert_true(r2["n"] == 400 and r2["rev"] > 0 and r2["dom"] >= r2["rev"], "regime2 noisy reversal check failed")

    # 10. Independently verify lagged-d transient m-mode gain (Gamma_qs vs Gamma_dyn)
    lg = rep["lagged_d_gain_audit"]
    assert_true(len(lg) == 5, "lagged_d_gain_audit length mismatch")
    for row in lg:
        w = row["w"]
        amp = row["A"]
        t0 = row["t0"]
        dt_l = 0.001
        nl = int(round((30.0 - t0) / dt_l))
        d = 1.0
        g_qs_sum = 0.0
        g_dyn_sum = 0.0
        for k in range(nl):
            t = t0 + k * dt_l
            ue = u_exact(t, amp, w, tp=6.0, t0=t0)
            ue_mid = u_exact(t + 0.5 * dt_l, amp, w, tp=6.0, t0=t0)
            k1 = (1.0 + 0.4 * ue - d * d) * d
            d_mid = d + 0.5 * dt_l * k1
            k2 = (1.0 + 0.4 * ue_mid - d_mid * d_mid) * d_mid
            d += dt_l * k2
            gqs = 0.44 * ue_mid - 0.8
            if gqs > 0.0:
                g_qs_sum += gqs * dt_l
            gdyn = 0.6 + ue_mid - 1.4 * d_mid * d_mid
            if gdyn > 0.0:
                g_dyn_sum += gdyn * dt_l
        assert_true(abs(row["gamma_qs"] - g_qs_sum) < 1e-3, "lagged_d gamma_qs mismatch")
        assert_true(abs(row["gamma_dyn"] - g_dyn_sum) < 1e-3, "lagged_d gamma_dyn mismatch")
        assert_true(abs(row["gain_dyn"] - math.exp(g_dyn_sum)) < 1e-2 * max(1.0, math.exp(g_dyn_sum)),
                    "lagged_d gain_dyn mismatch")
    assert_true(lg[1]["shard"] == 1 and lg[1]["gamma_dyn"] > lg[1]["gamma_qs"] > 0.4,
                "sh=1 lagged_d > gamma_qs check failed")

    # 11. Verify MagIC 6.3 3D rotating-MHD summary, conservation, and held-out ODE re-integration
    with open(os.path.join(root_dir, "data", "magic_dynamo_summary.json"), "r") as f:
        mag = json.load(f)
    val = mag["validation"]
    assert_true(val["dynamo_benchmark_1000step_max_abs"] == 0.0, "MagIC benchmark mismatch")
    c_pub = val["christensen2001_case1_published"]
    c_got = val["ra100k_steady_final"]
    assert_true(abs(c_got["Ekin_per_V"] - c_pub["Ekin_per_V"]) / c_pub["Ekin_per_V"] < 0.002,
                "Christensen 2001 Case 1 Ekin mismatch")
    assert_true(abs(c_got["Emag_per_V"] - c_pub["Emag_per_V"]) / c_pub["Emag_per_V"] < 0.002,
                "Christensen 2001 Case 1 Emag mismatch")
    pe = val["pulse_equiv_200step"]
    assert_true(pe["rel_ekin"] < 5e-3 and pe["rel_modes"] < 1e-3, "MagIC pulse_equiv check failed")

    bl = mag["baseline_ra200k"]
    r_o = 1.0 / 0.65
    assert_true(abs(bl["u_rms_eq"] - math.sqrt(2.0 * bl["Ekin_per_V_eq"])) < 1e-9, "u_rms mismatch")
    assert_true(abs(bl["tau_conv_visc"] - 1.0 / bl["u_rms_eq"]) < 1e-9, "tau_conv mismatch")
    assert_true(abs(bl["tau_dip_visc"] - (r_o ** 2) * 5.0 / (math.pi ** 2)) < 1e-9, "tau_dip mismatch")

    st_map = {r["name"]: r for r in mag["steady_sweep"]}
    for r in mag["steady_sweep"]:
        assert_true(r["cons_err_vol"] < 1e-6 and r["cons_err_cmb"] < 1e-6, "steady spectral conservation failed")
    assert_true(st_map["ra100k"]["DipCMB"] > 0.7 and st_map["ra600k"]["DipCMB"] < 0.15,
                "steady dipole-multipole transition check failed")
    assert_true(st_map["ra600k"]["Rol"] > 0.12 and st_map["ra600k"]["M"] < 1.0,
                "steady ra600k multipolar regime check failed")

    pmap = {p["name"]: p for p in mag["pulses"]}
    assert_true(len(mag["pulses"]) == 13, "MagIC pulse count mismatch")
    for p in mag["pulses"]:
        assert_true(p["cons_err_vol"] < 1e-6 and p["cons_err_cmb"] < 1e-6, "pulse spectral conservation failed")
        if p["A"] > 0.0:
            j_exp = p["A"] * p["w"] * math.sqrt(2.0 * math.pi)
            assert_true(abs(p["J"] - j_exp) < 1e-9, "pulse J identity failed")

    # Verify matched-impulse collapse at J=0.451 and J=1.13-1.20
    assert_true(abs(pmap["p_w06_A3"]["DipCMB_min"] - pmap["p_w18_A1"]["DipCMB_min"]) < 0.02,
                "J=0.451 matched-impulse DipCMB mismatch")
    j113 = [pmap[k]["b10_abs_min"] for k in ("p_w06_A8", "p_w18_A2p5", "p_w30_A1p5", "p_w45_A1")]
    assert_true(max(j113) - min(j113) < 0.25, "J=1.13-1.20 matched-impulse spread too large")
    assert_true(pmap["p_w45_A2p5"]["Edax_cmb_min"] < 25.0 and pmap["p_w45_A2p5"]["b10_abs_min"] < 0.3,
                "p_w45_A2p5 deep collapse check failed")

    # Independently re-integrate calibrated 2-mode ODE and impulse law on all 5 held-out runs
    fm = mag["fitted_models"]
    th2 = fm["two_mode_ode"]
    assert_true(th2["c_mu_minus_cmd_cdu"] > 0.0, "2-mode instability criterion check failed")
    imp_p = fm["impulse_power_law"]
    sq_imp = []
    sq_2m = []
    sq_dip = []
    assert_true(len(fm["held_out_eval"]) == 5, "held_out_eval count mismatch")
    for he in fm["held_out_eval"]:
        pr = pmap[he["name"]]
        assert_true(pr["split"] == "held_out", "held_out split label mismatch")
        pred_imp = bl["b10_0_init"] * math.exp(-imp_p["alpha"] * (pr["J"] ** imp_p["beta"]))
        assert_true(abs(pred_imp - he["pred_imp_b10_min"]) < 1e-6, "held_out imp pred mismatch")
        d_min, t_min, _, ds, ms = sim_2mode_mhd(
            pr["t_end"], pr["A"], pr["t0"], pr["w"], bl["d0_init"], bl["m0_init"], th2
        )
        pred_b10 = d_min * bl["b10_abs_eq"]
        dip_min = min(
            (ds[i] ** 2 * bl["Edax_cmb_eq"]) / (ds[i] ** 2 * bl["Edax_cmb_eq"] + ms[i] ** 2 * bl["Enad_cmb_eq"])
            for i in range(len(ds))
        )
        assert_true(abs(pred_b10 - he["pred_2m_b10_min"]) < 1e-2, "held_out 2m b10 re-integration mismatch")
        assert_true(abs(dip_min - he["pred_2m_DipCMB_min"]) < 1e-2, "held_out 2m DipCMB re-integration mismatch")
        sq_imp.append((pred_imp - pr["b10_abs_min"]) ** 2)
        sq_2m.append((he["pred_2m_b10_min"] - pr["b10_abs_min"]) ** 2)
        sq_dip.append((he["pred_2m_DipCMB_min"] - pr["DipCMB_min"]) ** 2)
    assert_true(abs(math.sqrt(sum(sq_imp) / 5.0) - fm["held_out_rmse_imp_b10"]) < 1e-5, "RMSE_imp mismatch")
    assert_true(abs(math.sqrt(sum(sq_2m) / 5.0) - fm["held_out_rmse_2m_b10"]) < 1e-5, "RMSE_2m mismatch")
    assert_true(abs(math.sqrt(sum(sq_dip) / 5.0) - fm["held_out_rmse_2m_DipCMB"]) < 1e-5, "RMSE_DipCMB mismatch")

    # Verify Clarke et al. (2026) Table 3 fixed-(E, Pm) pairs show dipole collapse at higher RaF
    cl = {r["no"]: r for r in mag["clarke2026_table3"]}
    assert_true(len(cl) == 19, "Clarke 2026 row count mismatch")
    for lo_no, hi_no in [(6, 17), (7, 18), (5, 19)]:
        assert_true(cl[hi_no]["RaF"] > cl[lo_no]["RaF"] and cl[hi_no]["fdip"] < 0.4 * cl[lo_no]["fdip"],
                    "Clarke 2026 dipole-drop check failed for (%d, %d)" % (lo_no, hi_no))

    return th, earth, shard_stats, rep, mag


def print_report(th, earth, shard_stats, rep, mag):
    print("PC-3876 VERIFICATION REPORT (REV. 2: 3D MHD + TOY-SDE AUDIT)")
    print("=============================================================")
    print("scope: 3D MHD suite at E=1e-3, Pr=1, Pm=5; toy constants (0.4, 0.6, 1.4) are illustrative only")
    print("dispatch: pc==3876 -> dynamo() [VERIFIED]")
    print("theorems: u_d=20/11=%.10f q_h=5/7=%.10f q_c=5/3=%.10f q_DB=1.4000000000" % (U_CRIT_D, Q_H, Q_C))
    print("potential: DeltaU(q=1.4)=%.10f kramers_exp(sig=0.065)=%.4f" % (th["delta_u_q1p4"], th["kramers_exp_sig0p065"]))
    print("")
    print("EXACT LAG FILTER (A=7.1 box upper bound, tp=6.0, dt=0.002):")
    for row in th["filter_summary"]:
        print(
            "  sh=%d w=%.1f u_unit_max=%.6f t_pk=%.3f u_max=%.6f dur=%.3f Gamma=%.6f euler_err=%.3e trunc_Phi=%.3e"
            % (
                row["shard"],
                row["width"],
                row["u_unit_max"],
                row["t_pk"],
                row["u_max_at_7p1"],
                row["dur_7p1"],
                row["gamma_7p1"],
                row["max_euler_err"],
                row["trunc_phi"],
            )
        )
    print("")
    print("ARCHIVED 4,096 REPLICAS (k%125, t0=0, t_end=29.75, 6-digit format):")
    for s in shard_stats:
        print(
            "  sh=%d w=%.1f cross_ud=%d maxG=%.4f rev=%d dom=%d (+m=%d,-m=%d) end(+d=%d,-d=%d,q=%d,tr=%d) q_lt_qc_trap=%d q_ge_qc_trap=%d q<=0.4(%d/%d/%d) q<qh(%d/%d/%d) sc_rev_ok=%d u0_err=%.3e"
            % (
                s["shard"],
                s["width"],
                s["cross_ud"],
                s["max_gam"],
                s["rev_pulse"],
                s["dom_pulse"],
                s["m_pos_dom"],
                s["m_neg_dom"],
                s["end_p"],
                s["end_n"],
                s["end_q"],
                s["end_t"],
                s["end_q_lt"],
                s["end_q_ge"],
                s["q_le04_n"],
                s["q_le04_dom"],
                s["q_le04_rev"],
                s["q_lt_qh_n"],
                s["q_lt_qh_dom"],
                s["q_lt_qh_rev"],
                s["sc_rev_checked"],
                s["max_u0_err"],
            )
        )
    print("")
    print("FULL-STEP AUDIT VS REPAIRED SOLVER (solve_repaired.cpp):")
    for label, key in [
        ("orig_t30_em", "orig_full_t30_em"),
        ("orig_t150_em", "orig_full_t150_em"),
        ("orig_t30_heun", "orig_full_t30_heun"),
        ("repaired_t150_em", "repaired_untrunc_t150_em"),
    ]:
        for a in rep[key]:
            if a["shard"] >= 2:
                print(
                    "  %-16s sh=%d +d=%d -d=%d(lt=%d,ge=%d) q=%d(lt=%d,ge=%d) tr=%d rev=%d dom=%d (+m=%d,-m=%d)"
                    % (
                        label,
                        a["shard"],
                        a["end_pos_d"],
                        a["end_neg_d"],
                        a["end_neg_q_lt_qc"],
                        a["end_neg_q_ge_qc"],
                        a["end_quad"],
                        a["end_quad_q_lt_qc"],
                        a["end_quad_q_ge_qc"],
                        a["end_trans"],
                        a["rev"],
                        a["dom"],
                        a["m_pos_dom"],
                        a["m_neg_dom"],
                    )
                )
    print("STRONG CONVERGENCE vs HEUN(dt=0.0005), 32 A>4 sh=3 paths:")
    for c in rep["strong_convergence_vs_heun_dt0p0005"]:
        print("  dt=%.4f rms_l2=%.6e max_l2=%.6e cls_diff=%d/%d" % (c["dt"], c["rms_l2"], c["max_l2"], c["cls_diff"], c["n_paths"]))
    br0 = rep["sh3_branching_orig_t150"]
    br1 = rep["sh3_branching_repaired_t150"]
    print(
        "BRANCHING sh=3 q in (5/7,5/3) min|d|<0.2: orig(+d=%d,-d=%d,P-=%.4f,q>=qc_neg=%d) repaired(+d=%d,-d=%d,P-=%.4f,q>=qc_neg=%d)"
        % (
            br0["pos_d"],
            br0["neg_d"],
            br0["neg_d"] / float(max(1, br0["pos_d"] + br0["neg_d"])),
            br0["q_ge_qc_end_neg"],
            br1["pos_d"],
            br1["neg_d"],
            br1["neg_d"] / float(max(1, br1["pos_d"] + br1["neg_d"])),
            br1["q_ge_qc_end_neg"],
        )
    )
    st0 = rep["step0_precision_demo"]
    print(
        "STEP0 PRECISION seed=%d: u1=%.9e d_diff_exact=%.9e d_diff_exp=%.9e"
        % (st0["seed"], st0["u1"], st0["d_diff_exact"], st0["d_diff_expected"])
    )
    print("PER-CALL NORMAL_DISTRIBUTION REPLAY:")
    for row in rep["per_call_nd_replay"]:
        a = row["agg"]
        print(
            "  untrunc=%d t_end=%3.0f sh=%d rev=%d dom=%d (+m=%d,-m=%d)"
            % (row["untrunc"], row["t_end"], a["shard"], a["rev"], a["dom"], a["m_pos_dom"], a["m_neg_dom"])
        )
    sl = rep["sh3_slow_relaxation_check"]
    print(
        "SLOW q<5/3 RELAXATION (sh=3, i=%d): q=%.6f t150=(%.4f,%.4f)[cls=%d] t500=(%.4f,%.4f)[cls=%d]"
        % (sl["idx"], sl["q"], sl["d_t150"], sl["m_t150"], sl["class_t150"], sl["d_t500"], sl["m_t500"], sl["class_t500"])
    )
    print("")
    print("SMALL-w IMPULSIVE LIMIT (w=0.002, J=A*w*sqrt(2*pi)):")
    for r in th["impulsive_limit"]:
        print(
            "  A=%7.1f J=%6.3f u_max=%6.3f Gamma_exact=%.4f Gamma_imp=%.4f"
            % (r["A"], r["J"], r["u_max_exact"], r["gamma_exact"], r["gamma_imp"])
        )
    print("")
    print("(A, w) TAKEOVER SWEEP (N=400, t_end=30, illustrative toy model; refutes w-only boundary):")
    for e in rep["aw_dependence_sweep"]:
        print(
            "  w=%-5g A=%-7.1f u_max=%6.3f dur=%5.3f Gamma=%6.3f dom=%3d/%d rev=%3d/%d end_neg=%2d end_q=%3d q<=0.4=%d/%d"
            % (e["w"], e["A"], e["u_max"], e["dur"], e["gamma"], e["dom"], e["n"], e["rev"], e["n"],
               e["end_neg_d"], e["end_quad"], e["q_le_04_rev"], e["q_le_04_n"])
        )
    print("")
    r2 = rep["regime2_noisy_subthreshold_test"]
    print(
        "REGIME-II NOISY SUBTHRESHOLD (q=%.1f, u_q=%.1f, u=%.2f, sigma=%.3f, t_end=%.0f): dom=%d/%d rev=%d/%d"
        % (r2["q"], r2["u_q"], r2["u_const"], r2["sigma"], r2["t_end"], r2["dom"], r2["n"], r2["rev"], r2["n"])
    )
    print("LAGGED-d TRANSIENT GAIN AUDIT (A=7.1, Gamma_qs vs coupled Gamma_dyn):")
    for row in rep["lagged_d_gain_audit"]:
        print(
            "  sh=%d w=%.1f t0=%5.1f Gamma_qs=%7.4f (%.3fx) Gamma_dyn=%7.4f (%.3fx)"
            % (row["shard"], row["w"], row["t0"], row["gamma_qs"], row["gain_qs"], row["gamma_dyn"], row["gain_dyn"])
        )
    print("W SPAN: log10(0.3 / 0.002) = %.3f decades (%.1fx)" % (math.log10(0.3 / 0.002), 0.3 / 0.002))
    print("")
    val = mag["validation"]
    bl = mag["baseline_ra200k"]
    print("MAGIC 6.3 3D ROTATING-MHD DYNAMO SUITE (E=1e-3, Pr=1, Pm=5, r_i/r_o=0.35):")
    print(
        "  bench_1000step max_abs=%.3e | Christensen2001 Case1: Ekin/V=%.4f(pub %.3f) Emag/V=%.4f(pub %.2f)"
        % (val["dynamo_benchmark_1000step_max_abs"], val["ra100k_steady_final"]["Ekin_per_V"],
           val["christensen2001_case1_published"]["Ekin_per_V"],
           val["ra100k_steady_final"]["Emag_per_V"],
           val["christensen2001_case1_published"]["Emag_per_V"])
    )
    pe = val["pulse_equiv_200step"]
    print("  pulse_equiv_200step: rel_ekin=%.3e rel_modes=%.3e" % (pe["rel_ekin"], pe["rel_modes"]))
    print(
        "  ra200k timescales: tau_conv=%.4f tau_dip=%.4f tau_eta=%.1f (viscous units)"
        % (bl["tau_conv_visc"], bl["tau_dip_visc"], bl["tau_eta_visc"])
    )
    for r in mag["steady_sweep"][:7]:
        print(
            "  steady %-6s Ra=%.1e DipCMB=%.4f fQfam=%.4f fHi=%.4f |b10|=%.3f Rm=%5.1f Rol=%.4f M=%.2f"
            % (r["name"], r["Ra"], r["DipCMB"], r["f_Qfam_cmb"], r["f_hi_cmb"], r["abs_b10_mean"], r["Rm"], r["Rol"], r["M"])
        )
    for p in mag["pulses"]:
        print(
            "  pulse %-11s [%-8s] A=%3.1f w=%4.2f J=%5.3f min|b10|=%.3f minDip=%.3f Qfam_pk=%.3f fHi_pk=%.3f"
            % (p["name"], p["split"], p["A"], p["w"], p["J"], p["b10_abs_min"], p["DipCMB_min"], p["Qfam_pk"], p["f_hi_cmb_pk"])
        )
    fm = mag["fitted_models"]
    th2 = fm["two_mode_ode"]
    print(
        "  fit_imp: alpha=%.4f beta=%.4f rmse_ln=%.4f | fit_2m: tau_u=%.3f r_d=%.4f c_du=%.4f q=%.4f r_m=%.1f c_mu=%.4f c_md=%.4f crit=%+.4f"
        % (fm["impulse_power_law"]["alpha"], fm["impulse_power_law"]["beta"], fm["impulse_power_law"]["rmse_ln"],
           th2["tau_u"], th2["r_d"], th2["c_du"], th2["q"], th2["r_m"], th2["c_mu"], th2["c_md"], th2["c_mu_minus_cmd_cdu"])
    )
    print(
        "  held_out(n=5): RMSE_imp(b10)=%.4f RMSE_2m(b10)=%.4f RMSE_2m(DipCMB)=%.4f"
        % (fm["held_out_rmse_imp_b10"], fm["held_out_rmse_2m_b10"], fm["held_out_rmse_2m_DipCMB"])
    )
    print("")
    print("BACKGROUND EARTH-CORE ENERGY BUDGET & REFERENCE TIMESCALES (DECOUPLED):")
    for row in earth["latent_rows"]:
        print(
            "  r0=%3dkm fV=%.4f E_L=%.3e J Q_L(100yr)=%.3e TW ratio_15TW=%.3e tau_diff=%.1f Myr Q_diff=%.3f TW"
            % (row["r0_km"], row["frac_vol"], row["E_L_J"], row["Q_L_100yr_TW"], row["ratio_15TW"], row["tau_diff_Myr"], row["Q_diff_TW"])
        )
    for row in earth["ohm_rows"]:
        print(
            "  sigma=%.1f MS/m eta=%.3f m^2/s tau_eta=%.1f kyr"
            % (row["sigma_MSm"], row["eta_m2s"], row["tau_eta_kyr"])
        )
    print("")
    print("STATUS: ALL CHECKS PASSED")


def run_tamper_tests():
    tests = []

    def copy_repo(dst):
        shutil.copytree(os.path.join(ROOT, "data"), os.path.join(dst, "data"))
        shutil.copytree(os.path.join(ROOT, "submission"), os.path.join(dst, "submission"))

    def mutate_manifest_and_run(name, mutator):
        td = tempfile.mkdtemp(prefix="pc3876_tamper_")
        try:
            copy_repo(td)
            mutator(td)
            failed = False
            try:
                verify_directory(td)
            except Exception:
                failed = True
            assert_true(failed, "tamper test did not fail: %s" % name)
            tests.append(name)
        finally:
            shutil.rmtree(td)

    def m_manifest_sha(td):
        p = os.path.join(td, "data", "manifest.json")
        d = json.load(open(p))
        d["files"]["submission/solve_original.cpp"]["sha256"] = "0" * 64
        json.dump(d, open(p, "w"))

    def m_gz_corrupt(td):
        p = os.path.join(td, "data", "results_0.json.gz")
        b = bytearray(open(p, "rb").read())
        b[-10] ^= 0xFF
        open(p, "wb").write(b)

    def m_dispatch_wrong(td):
        p = os.path.join(td, "submission", "solve_original.cpp")
        s = open(p).read().replace("return dynamo(idx);", "return innercore(idx);")
        open(p, "w").write(s)
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["submission/solve_original.cpp"]["sha256"] = sha256_file(p)
        m["files"]["submission/solve_original.cpp"]["bytes"] = os.path.getsize(p)
        json.dump(m, open(mp, "w"))

    def rewrite_shard(td, sh, mut):
        p = os.path.join(td, "data", "results_%d.json.gz" % sh)
        raw = gzip.open(p, "rb").read()
        doc = json.loads(raw.decode("utf-8"))
        mut(doc)
        new_raw = json.dumps(doc).encode("utf-8")
        with gzip.open(p, "wb") as f:
            f.write(new_raw)
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["data/results_%d.json.gz" % sh] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        m["raw_shards"]["results_%d.json" % sh] = {"sha256": sha256_bytes(new_raw), "bytes": len(new_raw)}
        json.dump(m, open(mp, "w"))

    def m_bad_seed(td):
        rewrite_shard(td, 0, lambda d: d["replicas"][0].__setitem__("seed", 999))

    def m_bad_ctrl_u(td):
        rewrite_shard(td, 0, lambda d: d["replicas"][0]["traces"][0][5].__setitem__(3, 0.1))

    def m_ctrl_rev(td):
        rewrite_shard(td, 1, lambda d: d["replicas"][0]["traces"][0][5].__setitem__(1, -0.5))

    def m_q_le04_rev(td):
        def f(d):
            for r in d["replicas"]:
                if r["mode_coupling"] <= 0.4:
                    r["traces"][1][50][1] = -0.2
                    return
        rewrite_shard(td, 3, f)

    def m_step0_offset(td):
        rewrite_shard(td, 3, lambda d: d["replicas"][0]["traces"][1][0].__setitem__(3, 0.5))

    def m_repaired_conv(td):
        p = os.path.join(td, "data", "repaired_stats.json")
        d = json.load(open(p))
        d["strong_convergence_vs_heun_dt0p0005"][3]["rms_l2"] = 1.0
        json.dump(d, open(p, "w"))
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["data/repaired_stats.json"] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        json.dump(m, open(mp, "w"))

    def m_repaired_ctrl_rev(td):
        p = os.path.join(td, "data", "repaired_stats.json")
        d = json.load(open(p))
        d["repaired_untrunc_t150_em"][2]["ctrl_rev"] = 1
        json.dump(d, open(p, "w"))
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["data/repaired_stats.json"] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        json.dump(m, open(mp, "w"))

    def mutate_repaired(td, mut):
        p = os.path.join(td, "data", "repaired_stats.json")
        d = json.load(open(p))
        mut(d)
        json.dump(d, open(p, "w"))
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["data/repaired_stats.json"] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        json.dump(m, open(mp, "w"))

    def m_per_call_nd_ctrl(td):
        mutate_repaired(td, lambda d: d["per_call_nd_replay"][0]["agg"].__setitem__("ctrl_rev", 1))

    def m_slow_relax_cls(td):
        mutate_repaired(td, lambda d: d["sh3_slow_relaxation_check"].__setitem__("class_t500", 2))

    def m_aw_gamma(td):
        mutate_repaired(td, lambda d: d["aw_dependence_sweep"][4].__setitem__("gamma", 0.5))

    def m_aw_nonmono(td):
        mutate_repaired(td, lambda d: d["aw_dependence_sweep"][5].__setitem__("dom", 10))

    def m_aw_qle04(td):
        mutate_repaired(td, lambda d: d["aw_dependence_sweep"][16].__setitem__("q_le_04_rev", 1))

    def mutate_magic(td, mut):
        p = os.path.join(td, "data", "magic_dynamo_summary.json")
        d = json.load(open(p))
        mut(d)
        json.dump(d, open(p, "w"))
        mp = os.path.join(td, "data", "manifest.json")
        m = json.load(open(mp))
        m["files"]["data/magic_dynamo_summary.json"] = {"sha256": sha256_file(p), "bytes": os.path.getsize(p)}
        json.dump(m, open(mp, "w"))

    def m_r2_rev_zero(td):
        mutate_repaired(td, lambda d: d["regime2_noisy_subthreshold_test"].__setitem__("rev", 0))

    def m_lag_gamma(td):
        mutate_repaired(td, lambda d: d["lagged_d_gain_audit"][1].__setitem__("gamma_dyn", 0.42))

    def m_magic_bench(td):
        mutate_magic(td, lambda d: d["validation"].__setitem__("dynamo_benchmark_1000step_max_abs", 1e-2))

    def m_magic_pred(td):
        mutate_magic(td, lambda d: d["fitted_models"]["held_out_eval"][0].__setitem__("pred_2m_b10_min", 0.5))

    def m_magic_cons(td):
        mutate_magic(td, lambda d: d["pulses"][0].__setitem__("cons_err_cmb", 1e-2))

    cases = [
        ("manifest_sha256_tamper", m_manifest_sha),
        ("gz_bitflip_tamper", m_gz_corrupt),
        ("dispatch_branch_tamper", m_dispatch_wrong),
        ("seed_sequence_tamper", m_bad_seed),
        ("control_u_nonzero_tamper", m_bad_ctrl_u),
        ("control_reversal_tamper", m_ctrl_rev),
        ("q_le04_reversal_tamper", m_q_le04_rev),
        ("step0_offset_tamper", m_step0_offset),
        ("repaired_nonmonotone_conv_tamper", m_repaired_conv),
        ("repaired_ctrl_rev_tamper", m_repaired_ctrl_rev),
        ("per_call_nd_ctrl_rev_tamper", m_per_call_nd_ctrl),
        ("slow_relaxation_class_tamper", m_slow_relax_cls),
        ("aw_sweep_gamma_tamper", m_aw_gamma),
        ("aw_sweep_nonmonotone_tamper", m_aw_nonmono),
        ("aw_sweep_q_le04_rev_tamper", m_aw_qle04),
        ("regime2_rev_zero_tamper", m_r2_rev_zero),
        ("lagged_d_gamma_tamper", m_lag_gamma),
        ("magic_bench_tamper", m_magic_bench),
        ("magic_held_out_pred_tamper", m_magic_pred),
        ("magic_conservation_tamper", m_magic_cons),
    ]
    for name, fn in cases:
        mutate_manifest_and_run(name, fn)
    print("TAMPER TESTS: %d/%d REJECTED" % (len(tests), len(tests)))
    for t in tests:
        print("  REJECTED: %s" % t)


def main():
    if "--tamper-check" in sys.argv[1:]:
        run_tamper_tests()
        return
    th, earth, shard_stats, rep, mag = verify_directory(ROOT)
    print_report(th, earth, shard_stats, rep, mag)


if __name__ == "__main__":
    main()
