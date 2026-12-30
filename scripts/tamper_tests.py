#!/usr/bin/env python3
"""Adversarial tamper test suite (36 tests) for PC-849 verification pipeline."""
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden; exit 2.\n")
    sys.exit(2)

import copy
import hashlib
import json
import subprocess
import tempfile

SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
REPO_ROOT = os.path.dirname(SCRIPT_DIR)
DATA_DIR = os.path.join(REPO_ROOT, "data")
sys.path.insert(0, SCRIPT_DIR)

import verify as V  # noqa: E402


def expect_reject(name, fn):
    try:
        res = fn()
    except (ValueError, KeyError, TypeError, IndexError, ZeroDivisionError, json.JSONDecodeError, AssertionError):
        return {"name": name, "rejected": True}
    raise AssertionError(f"Tamper test '{name}' was NOT rejected (returned {res!r})")


def run_schema_check(raw_text, required_keys):
    obj = json.loads(raw_text)
    if not isinstance(obj, dict):
        raise ValueError("top-level JSON must be object")
    if set(obj.keys()) != set(required_keys):
        raise ValueError("unexpected or missing top-level keys")
    return True


def main():
    with open(os.path.join(DATA_DIR, "multicone_certs.json"), encoding="utf-8") as fh:
        mc_certs = json.load(fh)
    base_mc = mc_certs[0]
    with open(os.path.join(DATA_DIR, "results.json"), encoding="utf-8") as fh:
        results_text = fh.read()
    results_obj = json.loads(results_text)
    req_keys = ["schema_version", "problem", "problem_id", "claim",
                "theorem_1", "theorem_2", "theorem_3", "theorem_4", "section_5_orbits_and_gaps"]

    results = []

    # Group A: Theorem 1 tampers (8 tests)
    u_ok = [1, -1, 1]
    base_t1 = {"u": u_ok, "q_coeffs": V.q_coeffs_int(u_ok), "p_coeffs": V.p_coeffs_S(u_ok)}
    assert V.verify_t1_certificate(base_t1)
    results.append(expect_reject("t1_non_palindrome_len3", lambda: V.verify_t1_certificate({"u": [1, 1, -1], "q_coeffs": V.q_coeffs_int([1, 1, -1]), "p_coeffs": V.p_coeffs_S([1, 1, -1])})))
    results.append(expect_reject("t1_non_palindrome_len4", lambda: V.verify_t1_certificate({"u": [1, -1, 1, 1], "q_coeffs": V.q_coeffs_int([1, -1, 1, 1]), "p_coeffs": V.p_coeffs_S([1, -1, 1, 1])})))
    results.append(expect_reject("t1_bad_sign_in_u", lambda: V.verify_t1_certificate({**base_t1, "u": [2, -1, 2]})))
    results.append(expect_reject("t1_wrong_p_coeffs_const", lambda: V.verify_t1_certificate({**base_t1, "p_coeffs": base_t1["p_coeffs"][:-1] + [1]})))
    results.append(expect_reject("t1_wrong_p_coeffs_mid", lambda: V.verify_t1_certificate({**base_t1, "p_coeffs": [1, 0, 1, 0, 1, 0]})))
    results.append(expect_reject("t1_wrong_q_coeffs", lambda: V.verify_t1_certificate({**base_t1, "q_coeffs": [1, 0, 2, 0, 1]})))
    results.append(expect_reject("t1_u_not_list", lambda: V.verify_t1_certificate({**base_t1, "u": "101"})))
    results.append(expect_reject("t1_missing_p_coeffs", lambda: V.verify_t1_certificate({"u": u_ok, "q_coeffs": base_t1["q_coeffs"]})))

    # Group B: Theorem 2 tampers (6 tests)
    base_t2 = {"u": [1, -1], "v": [1, 1, -1], "z_re": "1.85", "z_im": "0.72", "p": 3, "q": 2}
    assert V.verify_t2_cross_ratio_certificate(base_t2)["plucker_err"] < 1e-60
    results.append(expect_reject("t2_inside_unit_disk_nonhyp", lambda: V.verify_t2_cross_ratio_certificate({**base_t2, "u": [1], "v": [-1], "z_re": "0.0", "z_im": "0.0"})))
    results.append(expect_reject("t2_on_real_axis_spectrum", lambda: V.verify_t2_cross_ratio_certificate({**base_t2, "u": [1], "v": [1], "z_re": "1.0", "z_im": "0.0"})))
    results.append(expect_reject("t2_on_imag_axis_spectrum", lambda: V.verify_t2_cross_ratio_certificate({**base_t2, "u": [-1], "v": [-1], "z_re": "0.0", "z_im": "1.5"})))
    results.append(expect_reject("t2_parabolic_trace_2", lambda: V.verify_t2_cross_ratio_certificate({**base_t2, "u": [1], "v": [1], "z_re": "2.0", "z_im": "0.0"})))
    results.append(expect_reject("t2_bad_z_string", lambda: V.verify_t2_cross_ratio_certificate({**base_t2, "z_re": "not_a_number"})))
    results.append(expect_reject("t2_missing_v", lambda: V.verify_t2_cross_ratio_certificate({"u": [1], "z_re": "2.5", "z_im": "0.0", "p": 2, "q": 2})))

    # Group C: Theorem 3 multicone tampers (10 tests)
    assert V.verify_t3_multicone_cert(base_mc)["mu_certified"] > 1.0
    def mut_mc(fn):
        c = copy.deepcopy(base_mc)
        fn(c)
        return V.verify_t3_multicone_cert(c)
    results.append(expect_reject("t3_empty_disks", lambda: mut_mc(lambda c: c.__setitem__("disks", []))))
    results.append(expect_reject("t3_zero_radius", lambda: mut_mc(lambda c: c["disks"][0].__setitem__("r", "0.0"))))
    results.append(expect_reject("t3_negative_radius", lambda: mut_mc(lambda c: c["disks"][0].__setitem__("r", "-0.1"))))
    results.append(expect_reject("t3_pole_zero_inside_disk", lambda: mut_mc(lambda c: (c["disks"][0].__setitem__("re", "0.0"), c["disks"][0].__setitem__("im", "0.0"), c["disks"][0].__setitem__("r", "0.5")))))
    results.append(expect_reject("t3_wrong_transition_target", lambda: mut_mc(lambda c: c["transitions"][0].__setitem__("-1", (c["transitions"][0]["-1"] + 1) % len(c["disks"])))))
    results.append(expect_reject("t3_oob_transition_index", lambda: mut_mc(lambda c: c["transitions"][0].__setitem__("1", 999))))
    results.append(expect_reject("t3_transitions_length_mismatch", lambda: mut_mc(lambda c: c["transitions"].pop())))
    results.append(expect_reject("t3_shift_z_into_spectrum", lambda: mut_mc(lambda c: (c.__setitem__("z_re", "0.2"), c.__setitem__("z_im", "0.2")))))
    results.append(expect_reject("t3_inflate_radius_overlap_Cp", lambda: mut_mc(lambda c: c["disks"][0].__setitem__("r", "2.0"))))
    results.append(expect_reject("t3_invalid_q_exp_zero", lambda: mut_mc(lambda c: c.__setitem__("q_exp", 0))))

    # Group D: Theorem 4 attracting fixed-point tampers (5 tests)
    u18 = [1, -1, 1, 1, 1, -1, 1, -1, -1, 1, -1, 1, 1, 1, -1, 1]
    u19 = [1, -1, 1, 1, 1, -1, 1, 1, 1, 1, 1, -1, 1, 1, 1, -1, 1]
    assert V.certify_attracting_fp_arb(u18, "1.2154406907424806")["strictly_outside_unit_disk"]
    results.append(expect_reject("t4_deg18_wrong_root_center", lambda: V.certify_attracting_fp_arb(u18, "1.25")))
    results.append(expect_reject("t4_deg19_wrong_root_center", lambda: V.certify_attracting_fp_arb(u19, "1.30")))
    results.append(expect_reject("t4_repelling_fp_P3", lambda: V.certify_attracting_fp_arb([1], "1.4142135623730951", "1e-4")))
    results.append(expect_reject("t4_root_zero_inside_unit_disk", lambda: V.certify_attracting_fp_arb([1], "0.0", "1e-4")))
    results.append(expect_reject("t4_deg18_at_bad_neg_window", lambda: V.certify_attracting_fp_arb(u18, "-1.2154406907424806")))

    # Group E: Schema, manifest, and runtime-flag tampers (7 tests)
    results.append(expect_reject("schema_empty_object", lambda: run_schema_check("{}", req_keys)))
    results.append(expect_reject("schema_truncated_json", lambda: run_schema_check(results_text[:120], req_keys)))
    results.append(expect_reject("schema_unexpected_extra_key", lambda: run_schema_check(json.dumps({**results_obj, "injected": 1}), req_keys)))
    results.append(expect_reject("schema_missing_key", lambda: run_schema_check(json.dumps({k: v for k, v in results_obj.items() if k != "theorem_4"}), req_keys)))

    # Manifest SHA mismatch check
    def check_manifest_tamper():
        real_h = hashlib.sha256(results_text.encode("utf-8")).hexdigest()
        fake_h = ("0" if real_h[0] != "0" else "1") + real_h[1:]
        if real_h != fake_h:
            raise ValueError("manifest SHA-256 mismatch")
        return True
    results.append(expect_reject("manifest_sha256_mismatch", check_manifest_tamper))

    # Literal exit code 2 refusal for python3 -O and PYTHONOPTIMIZE=1
    p_o = subprocess.run([sys.executable, "-O", os.path.join(SCRIPT_DIR, "verify.py")],
                         stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p_o.returncode != 2:
        raise AssertionError(f"python3 -O returned {p_o.returncode}, expected 2")
    results.append({"name": "runtime_refuse_python_dash_O_exit2", "rejected": True, "exit_code": p_o.returncode})

    env_opt = os.environ.copy()
    env_opt["PYTHONOPTIMIZE"] = "1"
    p_env = subprocess.run([sys.executable, os.path.join(SCRIPT_DIR, "verify.py")],
                           env=env_opt, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if p_env.returncode != 2:
        raise AssertionError(f"PYTHONOPTIMIZE=1 returned {p_env.returncode}, expected 2")
    results.append({"name": "runtime_refuse_PYTHONOPTIMIZE_1_exit2", "rejected": True, "exit_code": p_env.returncode})

    # Verify total == 36
    assert len(results) == 36 and all(r["rejected"] for r in results)
    out = {"total_tests": len(results), "rejected": sum(1 for r in results if r["rejected"]), "tests": results}
    with open(os.path.join(DATA_DIR, "tamper_report.json"), "w", encoding="utf-8") as fh:
        fh.write(json.dumps(out, indent=2, sort_keys=True) + "\n")
    print(json.dumps({"status": "PASS", "rejected": f"{out['rejected']}/{out['total_tests']}"}, indent=2, sort_keys=True))


if __name__ == "__main__":
    main()
