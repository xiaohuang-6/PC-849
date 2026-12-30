#!/usr/bin/env python3
"""Deterministic PNG figure generator for PC-849."""
import os
import sys

if (not __debug__) or os.environ.get("PYTHONOPTIMIZE", "") not in ("", "0"):
    sys.stderr.write("ERROR: Optimized Python (-O / PYTHONOPTIMIZE) is forbidden; exit 2.\n")
    sys.exit(2)

import json
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
import numpy as np

REPO_ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA_DIR = os.path.join(REPO_ROOT, "data")
FIG_DIR = os.path.join(REPO_ROOT, "figures")


def save_det(fig, path):
    fig.savefig(path, dpi=180, bbox_inches="tight", metadata={"Software": "matplotlib"})
    plt.close(fig)


def main():
    os.makedirs(FIG_DIR, exist_ok=True)
    plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans"})

    with open(os.path.join(DATA_DIR, "results.json"), encoding="utf-8") as fh:
        res = json.load(fh)
    with open(os.path.join(DATA_DIR, "p12_grid_mask.json"), encoding="utf-8") as fh:
        gm = json.load(fh)

    # Figure 1: Full D4-symmetric P_{<=12} + unit disk + numerical-range diamond + Theorem 3 multicones + Theorem 4 attracting fps
    gn = gm["grid_n"]
    gmax = gm["gmax"]
    bits = np.unpackbits(np.frombuffer(bytes.fromhex(gm["mask_hex"]), dtype=np.uint8))[: gn * gn]
    q1 = bits.reshape((gn, gn)).astype(bool)
    # Mirror to all 4 quadrants
    top = np.concatenate([q1[:, ::-1], q1], axis=1)
    full = np.concatenate([top[::-1, :], top], axis=0)

    fig, axes = plt.subplots(1, 2, figsize=(11.5, 5.1))
    ax = axes[0]
    ax.imshow(full, extent=[-gmax, gmax, -gmax, gmax], origin="lower", cmap="Greys", alpha=0.82, interpolation="nearest")
    # Numerical range diamond |x| + |y| = 2
    ax.plot([2, 0, -2, 0, 2], [0, 2, 0, -2, 0], color="#d95f02", lw=1.4, ls="--", label=r"Diamond $|\mathrm{Re}\,z|+|\mathrm{Im}\,z|=2$")
    # Unit circle
    th = np.linspace(0, 2 * np.pi, 360)
    ax.plot(np.cos(th), np.sin(th), color="#1b9e77", lw=1.1, ls=":", label=r"Unit circle $|z|=1$")
    # Theorem 3 certified multicone exterior points (all 4 quadrants by D4)
    mc_pts = res["theorem_3"]["diamond_interior_certificates"]
    mx, my = [], []
    for p in mc_pts:
        x, y = p["z_re"], p["z_im"]
        for sx in (-1, 1):
            for sy in (-1, 1):
                mx.extend([sx * x, sx * y])
                my.extend([sy * y, sy * x])
    ax.scatter(mx, my, s=26, color="#e41a1c", zorder=5, edgecolor="white", lw=0.4, label=r"Thm 3 certified $z\notin\Sigma$ (inside diamond)")
    # Theorem 4 attracting fixed points on (1, 2)
    fps = res["theorem_4"]["certified_attracting_fps"]
    fx = [float(f["x_star_str"]) for f in fps]
    ax.scatter(fx, [0.0] * len(fx), s=44, marker="D", color="#377eb8", zorder=6, edgecolor="white", lw=0.5, label=r"Thm 4 attracting $x^*$ (deg 18, 19)")
    ax.set_xlim(-2.08, 2.08)
    ax.set_ylim(-2.08, 2.08)
    ax.set_aspect("equal")
    ax.set_xlabel(r"$\mathrm{Re}\,z$")
    ax.set_ylabel(r"$\mathrm{Im}\,z$")
    ax.set_title(r"$P_{\leq 12}$ (D$_4$-closed, 19 Bloch samples/word)")
    ax.legend(loc="lower left", fontsize=7.5, framealpha=0.92)

    # Right panel: Zoom on first quadrant [0, 1.7] x [0.7, 2.05] showing Theorem 3 certified excluded disks!
    ax2 = axes[1]
    ax2.imshow(q1, extent=[0, gmax, 0, gmax], origin="lower", cmap="Greys", alpha=0.80, interpolation="nearest")
    ax2.plot([0, 2], [2, 0], color="#d95f02", lw=1.6, ls="--", label=r"$|\mathrm{Re}\,z|+|\mathrm{Im}\,z|=2$")
    for p in mc_pts:
        x, y, rad = p["z_re"], p["z_im"], p["excluded_disk_radius"]
        ax2.scatter([x], [y], s=42, color="#e41a1c", zorder=5, edgecolor="white", lw=0.5)
        circ = mpatches.Circle((x, y), rad, fill=False, edgecolor="#e41a1c", lw=1.1, ls="-")
        ax2.add_patch(circ)
        ax2.annotate(f"({x:.2f},{y:.2f})\nK={p['K']}, M={p['resolvent_norm_upper_bound']:.0f}",
                     (x, y), xytext=(x + 0.05, y + 0.04), fontsize=7.0, color="#a50f15")
    ax2.set_xlim(0.2, 1.45)
    ax2.set_ylim(0.85, 2.05)
    ax2.set_aspect("equal")
    ax2.set_xlabel(r"$\mathrm{Re}\,z$")
    ax2.set_ylabel(r"$\mathrm{Im}\,z$")
    ax2.set_title(r"Theorem 3 certified resolvent disks inside diamond")
    ax2.legend(loc="upper right", fontsize=8, framealpha=0.92)
    fig.tight_layout()
    save_det(fig, os.path.join(FIG_DIR, "fz_periodic_and_multicone.png"))

    # Figure 2: Theorem 1 lower-norm transfer ratios + Theorem 2 Rouche heteroclinic convergence
    fig, axes = plt.subplots(1, 2, figsize=(11.0, 4.3))
    ln = res["theorem_1"]["lower_norm_samples"]
    labels = [f"n={s['n']}\n({s['lam_re']:.1f}+{s['lam_im']:.1f}i)" for s in ln]
    ratios = [s["ratio_nu_b_over_q_nu_c"] for s in ln]
    x_pos = np.arange(len(ln))
    axes[0].bar(x_pos, ratios, color="#377eb8", edgecolor="#1f4e79", width=0.62)
    axes[0].axhline(1.0, color="#e41a1c", ls="--", lw=1.4, label=r"Theorem 1 lower bound $= 1$")
    axes[0].set_xticks(x_pos)
    axes[0].set_xticklabels(labels, fontsize=7.2)
    axes[0].set_ylabel(r"$\nu(a_b(\phi)-p_k(\lambda)I)\,/\,(|q_u(\lambda)|\,\nu(a_c(\phi)-\lambda I))$")
    axes[0].set_title(r"Theorem 1: Quantitative Lower-Norm Transfer")
    axes[0].set_ylim(0, max(ratios) * 1.18)
    axes[0].legend(fontsize=8)
    axes[0].grid(axis="y", alpha=0.25)

    rc = res["theorem_2"]["rouche_convergence"]
    axr = axes[1]
    if len(rc) >= 2:
        ps = [r["p"] for r in rc]
        ds = [max(r["dist_to_z0"], 1e-35) for r in rc]
        axr.semilogy(ps, ds, "o-", color="#984ea3", lw=1.8, ms=6, label=r"$|z_p - z_0|$ for $\mathrm{tr}(M_{u^p v^p}(z_p))=0$")
        axr.set_xlabel(r"Power $p$ in periodic word $u^p v^p$")
        axr.set_ylabel(r"Distance $|z_p - z_0|$ to heteroclinic point $z_0\in P$")
        u_lbl = "".join("+" if b > 0 else "-" for b in res["theorem_2"]["heteroclinic_pair_u"])
        v_lbl = "".join("+" if b > 0 else "-" for b in res["theorem_2"]["heteroclinic_pair_v"])
        axr.set_title(rf"Theorem 2: Rouché Convergence ($u={u_lbl},\, v={v_lbl}$)")
        axr.legend(fontsize=8)
        axr.grid(True, which="both", alpha=0.25)
    else:
        axr.text(0.5, 0.5, "No heteroclinic pair selected", ha="center", va="center")
    fig.tight_layout()
    save_det(fig, os.path.join(FIG_DIR, "theorem1_theorem2_checks.png"))
    print(json.dumps({"status": "PASS", "figures": ["fz_periodic_and_multicone.png", "theorem1_theorem2_checks.png"]}, indent=2))


if __name__ == "__main__":
    main()
