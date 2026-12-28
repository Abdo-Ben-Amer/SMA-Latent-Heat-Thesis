"""sma_baseline.py (Python cross-check): baseline heating-then-cooling duty
cycle with latent heat, no mitigation. Mirrors AppendixA_Baseline.m (Appendix A)."""
import numpy as np
from scipy.integrate import solve_ivp

d, Lwire, rho_m, cp = 150e-6, 10e-3, 6450.0, 837.0
rho_e_A, rho_e_M = 1.00e-6, 0.80e-6  # phase-dependent resistivity, as in the other models
h_conv, Tamb, L_lat = 120.0, 25.0, 24000.0
As_t, Af_t, Ms_t, Mf_t = 68.0, 78.0, 52.0, 42.0
epsilon, sigma_SB = 0.30, 5.670374419e-8
Ac = np.pi * (d / 2) ** 2
Asurf = np.pi * d * Lwire
m = rho_m * Ac * Lwire
R = lambda xi: (rho_e_A + (rho_e_M - rho_e_A) * xi) * Lwire / Ac
a_A = np.pi / (Af_t - As_t)
a_M = np.pi / (Ms_t - Mf_t)
theat, Imax, Tcool_span = 10.0, 0.4, 60.0


def losses(T):
    Qloss = h_conv * Asurf * (T - Tamb)
    Qrad = epsilon * sigma_SB * Asurf * ((T + 273.15) ** 4 - (Tamb + 273.15) ** 4)
    return Qloss, Qrad


def dxidT_heat(T):
    return -0.5 * a_A * np.sin(a_A * (T - As_t)) if As_t < T < Af_t else 0.0


def dxidT_cool(T, xiA0):
    return -(1 - xiA0) / 2 * a_M * np.sin(a_M * (T - Mf_t)) if Mf_t < T < Ms_t else 0.0


def rhs_heat(t, x, Ifun):
    T = x[0]
    Qloss, Qrad = losses(T)
    dxidT = dxidT_heat(T)
    Ceff = m * cp - m * L_lat * dxidT
    dTdt = (Ifun(t) ** 2 * R(x[1]) - Qloss - Qrad) / Ceff
    return [dTdt, dxidT * dTdt]


def rhs_cool(t, x, xiA0, Ifun=lambda t: 0.0):
    T = x[0]
    Qloss, Qrad = losses(T)
    dxidT = dxidT_cool(T, xiA0)
    Ceff = m * cp - m * L_lat * dxidT
    dTdt = (Ifun(t) ** 2 * R(x[1]) - Qloss - Qrad) / Ceff
    return [dTdt, dxidT * dTdt]


def solve(f, tspan, x0, max_step):
    """RK45 (Dormand-Prince, as MATLAB ode45) with RelTol = AbsTol = 1e-8; like MATLAB's
    default Refine = 4, the dense solution is also reported at 1/4, 1/2 and 3/4 of every step"""
    s = solve_ivp(f, tspan, x0, method="RK45", rtol=1e-8, atol=1e-8, max_step=max_step, dense_output=True)
    ts = s.t
    t = np.concatenate([[ts[0]]] + [ts[k] + (ts[k + 1] - ts[k]) * np.array([0.25, 0.5, 0.75, 1.0])
                                     for k in range(len(ts) - 1)])
    y = s.sol(t)
    return t, y[0], y[1]


# heating ramp 0 -> Imax over theat, then natural cooling (I = 0)
Ifun = lambda t: Imax * t / theat
t_h, T_h, xi_h = solve(lambda t, x: rhs_heat(t, x, Ifun), [0, theat], [Tamb, 1.0], theat / 2000)
xiA0 = xi_h[-1]
t_c, T_c, xi_c = solve(lambda t, x: rhs_cool(t, x, xiA0), [0, Tcool_span], [T_h[-1], xi_h[-1]], 0.05)
t_full = np.concatenate([t_h, t_h[-1] + t_c])
T_full = np.concatenate([T_h, T_c])
I_full = np.concatenate([Ifun(t_h), np.zeros_like(t_c)])
heat_tr = (t_full <= theat) & (T_full >= As_t) & (T_full <= Af_t)
cool_tr = (t_full > theat) & (T_full >= Mf_t) & (T_full <= Ms_t)
ih = np.flatnonzero(heat_tr)
ic = np.flatnonzero(cool_tr)

# peak effective specific heat on a fine grid
Tq_h = np.linspace(As_t, Af_t, 400)
ceff_h = cp - L_lat * (-0.5 * a_A * np.sin(a_A * (Tq_h - As_t)))
Tq_c = np.linspace(Mf_t, Ms_t, 400)
ceff_c = cp - L_lat * (-(1 - xiA0) / 2 * a_M * np.sin(a_M * (Tq_c - Mf_t)))

# slow triangular current cycle (Figure 5.5)
t_loop, t_hold = 30.0, 5.0
Iup = lambda t: Imax * t / t_loop
Idn = lambda t: max(Imax * (1 - t / t_loop), 0.0)
t_u, T_u, xi_u = solve(lambda t, x: rhs_heat(t, x, Iup), [0, t_loop], [Tamb, 1.0], 0.01)
t_d, T_d, xi_d = solve(lambda t, x: rhs_cool(t, x, xi_u[-1], Idn), [0, t_loop + t_hold], [T_u[-1], xi_u[-1]], 0.01)
I_u = Iup(t_u)
I_d = np.array([Idn(t) for t in t_d])
up_tr = (T_u >= As_t) & (T_u <= Af_t)
dn_tr = (T_d >= Mf_t) & (T_d <= Ms_t)

Tf = T_h[-1]
Qc, Qr = losses(Tf)
print("=== sma_baseline.py: baseline (problem statement) ===")
print(f"Heating: enters A_s at t = {t_full[ih[0]]:.2f} s (I = {I_full[ih[0]]:.3f} A), "
      f"leaves A_f at t = {t_full[ih[-1]]:.2f} s (I = {I_full[ih[-1]]:.3f} A), plateau = {t_full[ih[-1]] - t_full[ih[0]]:.3f} s")
print(f"Peak C_eff/(m cp), heating = {ceff_h.max() / cp:.2f} at {Tq_h[ceff_h.argmax()]:.1f} degC")
print(f"Cooling: enters M_s at t = {t_full[ic[0]]:.2f} s, leaves M_f at t = {t_full[ic[-1]]:.2f} s, "
      f"plateau = {t_full[ic[-1]] - t_full[ic[0]]:.3f} s")
print(f"Peak C_eff/(m cp), cooling = {ceff_c.max() / cp:.2f} at {Tq_c[ceff_c.argmax()]:.1f} degC")
print(f"End-of-ramp temperature = {Tf:.2f} degC; radiative {Qr * 1e3:.4f} mW = "
      f"{100 * Qr / Qc:.2f}% of convective {Qc * 1e3:.4f} mW")
print(f"Hysteresis loop: heating transformation at I = {I_u[up_tr].min():.3f} -> {I_u[up_tr].max():.3f} A; "
      f"cooling at I = {I_d[dn_tr].max():.3f} -> {I_d[dn_tr].min():.3f} A")
