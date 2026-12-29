"""Exothermic first-order CSTR steady-state van Heerden curves and eigenvalue stability."""
from __future__ import annotations

import numpy as np
from scipy.integrate import solve_ivp


def k_arr(t_k: float | np.ndarray, k0: float = 7.2e10, e_over_r: float = 8750.0) -> float | np.ndarray:
    return k0 * np.exp(-e_over_r / t_k)


def van_heerden_curves(
    t_grid: np.ndarray, tau: float = 1.0, cf: float = 1.0, tf: float = 350.0, tc: float = 300.0,
    dh_neg_rho_cp: float = 209.2, ua_v_rho_cp: float = 2.09, k0: float = 7.2e10, e_over_r: float = 8750.0,
) -> dict[str, np.ndarray]:
    k = k_arr(t_grid, k0, e_over_r)
    q_gen = dh_neg_rho_cp * k * cf / (1.0 + k * tau)
    q_rem = (t_grid - tf) / tau + ua_v_rho_cp * (t_grid - tc)
    return {"T_K": t_grid, "Q_gen_K_min": q_gen, "Q_rem_K_min": q_rem, "residual": q_gen - q_rem}


def find_steady_states_and_stability(
    tau: float = 1.0, cf: float = 1.0, tf: float = 350.0, tc: float = 300.0,
    dh_neg_rho_cp: float = 209.2, ua_v_rho_cp: float = 2.09, k0: float = 7.2e10, e_over_r: float = 8750.0,
) -> list[dict[str, object]]:
    tg = np.linspace(290.0, 520.0, 4000)
    res = van_heerden_curves(tg, tau, cf, tf, tc, dh_neg_rho_cp, ua_v_rho_cp, k0, e_over_r)["residual"]
    idx = np.where(np.diff(np.sign(res)))[0]
    states = []
    for i in idx:
        t_ss = float(tg[i] - res[i] * (tg[i + 1] - tg[i]) / (res[i + 1] - res[i]))
        k = float(k_arr(t_ss, k0, e_over_r))
        c_ss = cf / (1.0 + k * tau)
        dk_dt = k * e_over_r / (t_ss**2)
        j11 = -1.0 / tau - k
        j12 = -dk_dt * c_ss
        j21 = dh_neg_rho_cp * k
        j22 = -1.0 / tau - ua_v_rho_cp + dh_neg_rho_cp * dk_dt * c_ss
        eigs = np.linalg.eigvals(np.array([[j11, j12], [j21, j22]]))
        stable = bool(np.all(np.real(eigs) < 0))
        states.append({"T_K": t_ss, "C": float(c_ss), "conversion": float(1.0 - c_ss / cf), "stable": stable, "max_real_eig": float(np.max(np.real(eigs)))})
    return states


def simulate_transient(c0: float, t0: float, t_end: float = 10.0, tc: float = 300.0) -> dict[str, np.ndarray]:
    def rhs(_t: float, y: np.ndarray) -> np.ndarray:
        c, temp = max(y[0], 0.0), y[1]
        r = float(k_arr(temp)) * c
        return np.array([(1.0 - c) - r, (350.0 - temp) + 209.2 * r - 2.09 * (temp - tc)])
    t_eval = np.linspace(0.0, t_end, 250)
    sol = solve_ivp(rhs, (0.0, t_end), [c0, t0], t_eval=t_eval, method="Radau")
    return {"t": t_eval, "C": sol.y[0], "T_K": sol.y[1]}
