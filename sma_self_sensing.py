"""sma_self_sensing.py (Python cross-check): realistic discrete-time, resistance-only
self-sensing FF-LHC (heating leg) vs the continuous-time oracle ceiling.
Mirrors AppendixD_SelfSensing.m (Appendix D). The sensor noise uses NumPy's Mersenne
Twister with seed 1; its normal-variate algorithm differs from MATLAB's randn, so the noise
realisation (not the model) differs from the MATLAB run."""
import numpy as np
from scipy.integrate import solve_ivp

d, Lwire, rho_m, cp = 150e-6, 10e-3, 6450.0, 837.0
Tamb, L_lat, As_t, Af_t = 25.0, 24000.0, 68.0, 78.0
rho_A, rho_M = 1.00e-6, 0.80e-6
sigma_SB = 5.670374419e-8
Ac = np.pi * (d / 2) ** 2
Asurf = np.pi * d * Lwire
m = rho_m * Ac * Lwire
a_A = np.pi / (Af_t - As_t)
TRUE = dict(h=120.0, eps=0.30)          # plant
NOM = dict(h=110.0, eps=0.35)           # controller / estimator model (deliberate mismatch)
theat, Tbig, Tset, Ilimit = 10.0, 45.0, Af_t + 12, 0.4
rate_ref = (Tset - Tamb) / theat
sigma_R, tau_filt, xi_dz, L_gain, dt = 0.002, 0.05, 0.03, 0.5, 0.005
R_A = rho_A * Lwire / Ac
R_M = rho_M * Lwire / Ac


def trapz(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def Rwire(xi):
    return (rho_A + (rho_M - rho_A) * xi) * Lwire / Ac


def dxidT(T):
    return -0.5 * a_A * np.sin(a_A * (T - As_t)) if As_t < T < Af_t else 0.0


def losses(T, p):
    return (p["h"] * Asurf * (T - Tamb),
            p["eps"] * sigma_SB * Asurf * ((T + 273.15) ** 4 - (Tamb + 273.15) ** 4))


def deriv(T, xi, I, p):
    g = dxidT(T)
    Qloss, Qrad = losses(T, p)
    dTdt = (I ** 2 * Rwire(xi) - Qloss - Qrad) / (m * cp - m * L_lat * g)
    return dTdt, g * dTdt


def I_ff(T, xi, p):
    rate = rate_ref if T < Tset else 0.0
    Qloss, Qrad = losses(T, p)
    Ceff = m * cp - m * L_lat * dxidT(T)
    return min(np.sqrt(max(0.0, Ceff * rate + Qloss + Qrad) / Rwire(xi)), Ilimit)


def rk4(T, xi, I, p):
    k1 = deriv(T, xi, I, p)
    k2 = deriv(T + dt / 2 * k1[0], xi + dt / 2 * k1[1], I, p)
    k3 = deriv(T + dt / 2 * k2[0], xi + dt / 2 * k2[1], I, p)
    k4 = deriv(T + dt * k3[0], xi + dt * k3[1], I, p)
    Tn = T + dt / 6 * (k1[0] + 2 * k2[0] + 2 * k3[0] + k4[0])
    xn = xi + dt / 6 * (k1[1] + 2 * k2[1] + 2 * k3[1] + k4[1])
    return Tn, min(max(xn, 0.0), 1.0)


# ---- oracle (continuous time, true state and parameters) ----
def rhs_oracle(t, x):
    I = I_ff(x[0], x[1], TRUE)
    return list(deriv(x[0], x[1], I, TRUE))


s = solve_ivp(rhs_oracle, [0, Tbig], [Tamb, 1.0], method="RK45", rtol=1e-8, atol=1e-8,
              max_step=0.01, dense_output=True)
ts = s.t
t_o = np.concatenate([[ts[0]]] + [ts[k] + (ts[k + 1] - ts[k]) * np.array([0.25, 0.5, 0.75, 1.0])
                                   for k in range(len(ts) - 1)])
T_o, xi_o = s.sol(t_o)
I_o = np.array([I_ff(a, b, TRUE) for a, b in zip(T_o, xi_o)])
io = np.flatnonzero(T_o >= Af_t)[0]
tAf_o = t_o[io]
E_o = trapz(I_o[:io + 1] ** 2 * Rwire(xi_o[:io + 1]), t_o[:io + 1])

# ---- realistic discrete-time loop ----
rng = np.random.RandomState(1)
N = int(round(Tbig / dt))
T_t = np.zeros(N + 1); x_t = np.zeros(N + 1); T_h = np.zeros(N + 1); x_h = np.zeros(N + 1)
I_log = np.zeros(N + 1); obs = np.zeros(N + 1, bool)
T_t[0] = T_h[0] = Tamb
x_t[0] = x_h[0] = 1.0
alpha = dt / (tau_filt + dt)
for k in range(N):
    I = I_ff(T_h[k], x_h[k], NOM)
    I_log[k] = I
    T_t[k + 1], x_t[k + 1] = rk4(T_t[k], x_t[k], I, TRUE)
    R_meas = Rwire(x_t[k + 1]) + sigma_R * rng.randn()
    xi_raw = min(max((R_meas - R_A) / (R_M - R_A), 0.0), 1.0)
    x_h[k + 1] = x_h[k] + alpha * (xi_raw - x_h[k])                       # Eq. 2.10
    T_pred, _ = rk4(T_h[k], x_h[k], I, NOM)                                 # dead-reckoning
    obs[k + 1] = xi_dz < x_h[k + 1] < 1 - xi_dz
    if obs[k + 1]:                                                          # Eq. 2.11
        T_alg = As_t + np.arccos(min(max(2 * x_h[k + 1] - 1, -1.0), 1.0)) / a_A
        T_h[k + 1] = T_pred + L_gain * (T_alg - T_pred)
    else:
        T_h[k + 1] = T_pred
t_d = np.arange(N + 1) * dt
ir = np.flatnonzero(T_t >= Af_t)[0]
tAf_r = t_d[ir]
E_r = trapz(I_log[:ir + 1] ** 2 * Rwire(x_t[:ir + 1]), t_d[:ir + 1])
err = T_t - T_h
rms = lambda e: float(np.sqrt(np.mean(e ** 2)))
print("=== sma_self_sensing.py: realistic self-sensing vs oracle ceiling ===")
print(f"t_Af: oracle = {tAf_o:.2f} s, realistic = {tAf_r:.2f} s  ->  ceiling recovered "
      f"{100 * (1 - abs(tAf_r - tAf_o) / tAf_o):.1f}%  (Eq. 4.16)")
print(f"Energy: oracle = {E_o * 1e3:.2f} mJ, realistic = {E_r * 1e3:.2f} mJ")
print(f"Peak current: oracle = {I_o[:io + 1].max():.3f} A, realistic = {I_log[:ir + 1].max():.3f} A")
print(f"RMS(T_true - T_hat): all = {rms(err):.2f}, observable = {rms(err[obs]):.2f}, "
      f"dead-reckoning = {rms(err[~obs]):.2f} degC")
print(f"Steady-state offset T_set - T_true (mean over last 5 s) = {np.mean(Tset - T_t[-1000:]):.2f} degC")
