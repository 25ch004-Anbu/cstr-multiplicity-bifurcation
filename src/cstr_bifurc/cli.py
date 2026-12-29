from __future__ import annotations

import argparse
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from cstr_bifurc.cstr import (
    find_steady_states_and_stability,
    simulate_transient,
    van_heerden_curves,
)


def main() -> None:
    p = argparse.ArgumentParser()
    p.add_argument("--out-dir", default="results")
    out_dir = Path(p.parse_args().out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    tg = np.linspace(300.0, 500.0, 500)
    vh = van_heerden_curves(tg, tc=300.0)
    ss = find_steady_states_and_stability(tc=300.0)
    tr_lo = simulate_transient(0.9, 320.0, 10.0, tc=300.0)
    tr_hi = simulate_transient(0.2, 430.0, 10.0, tc=300.0)
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.4), dpi=180)
    axes[0].plot(tg, vh["Q_gen_K_min"], lw=2, color="#dc2626", label="Heat Generation Q_gen")
    axes[0].plot(tg, vh["Q_rem_K_min"], lw=2, color="#2563eb", label="Heat Removal Q_rem")
    for s in ss:
        axes[0].scatter([s["T_K"]], [float(van_heerden_curves(np.array([s["T_K"]]))["Q_gen_K_min"][0])], s=60, color="#16a34a" if s["stable"] else "#f59e0b", zorder=5)
    axes[0].set(xlabel="Reactor T (K)", ylabel="dT/dt Contribution (K/min)", title=f"Van Heerden Diagram ({len(ss)} Steady States)")
    axes[0].legend(fontsize=8)
    axes[0].grid(alpha=0.25)
    axes[1].plot(tr_lo["t"], tr_lo["T_K"], lw=2, label="Low-T start (320 K)")
    axes[1].plot(tr_hi["t"], tr_hi["T_K"], lw=2, label="High-T start (430 K)")
    axes[1].set(xlabel="Time (min)", ylabel="T (K)", title="Ignition vs Extinction Trajectories")
    axes[1].legend(fontsize=8)
    axes[1].grid(alpha=0.25)
    fig.tight_layout()
    fig.savefig(out_dir / "overview.png", dpi=180, bbox_inches="tight")
    plt.close(fig)
    (out_dir / "summary.json").write_text(json.dumps({"project_id": "B-02", "data_origin": "deterministic_dynamical_system", "steady_states": ss}, indent=2), encoding="utf-8")
    (out_dir / "VERIFICATION_REPORT.md").write_text(f"# B-02 Verification Report\n\n- **Steady states found (Tc=300 K):** {len(ss)}\n- **States:** `{ss}`\n", encoding="utf-8")


if __name__ == "__main__":
    main()
