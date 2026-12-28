"""sma_cooling.py (Python cross-check): COOLING leg, Method 1 (composite,
passive) vs Method 2 (active feed-forward cooling boost, oracle), isolation check and the
cooling-target sweep. Mirrors AppendixC_Cooling.m (Appendix C) and run_cooling of Appendix E."""
import numpy as np
from scipy.integrate import solve_ivp

d, Lwire, rho_m, cp = 150e-6, 10e-3, 6450.0, 837.0
h_conv, Tamb, L_lat = 120.0, 25.0, 24000.0
Af_t, Ms_t, Mf_t = 78.0, 52.0, 42.0
eps_max, epsilon, sigma_SB = 0.04, 0.30, 5.670374419e-8
Ac = np.pi * (d / 2) ** 2
Asurf = np.pi * d * Lwire
m = rho_m * Ac * Lwire
a_M = np.pi / (Ms_t - Mf_t)
phi, rho_f, cp_f = 0.15, 2260.0, 710.0
m_SMA = (1 - phi) * rho_m * Ac * Lwire
m_fil = phi * rho_f * Ac * Lwire
xiA0, Tset, Tcool_span = 0.0, Af_t + 12, 60.0
Qa_max = 5 * h_conv * Asurf * (Tset - Tamb)          # assumed actuator ceiling


def ode45(f, tspan, x0, max_step):
    """RK45 (Dormand-Prince, as MATLAB ode45) with RelTol = AbsTol = 1e-8; like MATLAB's
    default Refine = 4, the dense solution is also reported at 1/4, 1/2 and 3/4 of every step"""
    s = solve_ivp(f, tspan, x0, method="RK45", rtol=1e-8, atol=1e-8, max_step=max_step, dense_output=True)
    ts = s.t
    t = np.concatenate([[ts[0]]] + [ts[k] + (ts[k + 1] - ts[k]) * np.array([0.25, 0.5, 0.75, 1.0])
                                     for k in range(len(ts) - 1)])
    y = s.sol(t)
    return t, y[0], y[1]


def trapz(y, x):
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def losses(T):
    return (h_conv * Asurf * (T - Tamb),
            epsilon * sigma_SB * Asurf * ((T + 273.15) ** 4 - (Tamb + 273.15) ** 4))


def dxidT(T):
    return -(1 - xiA0) / 2 * a_M * np.sin(a_M * (T - Mf_t)) if Mf_t < T < Ms_t else 0.0


def Ceff(T, mS, mF):
    return mS * cp - mS * L_lat * dxidT(T) + mF * cp_f


def Q_active(T, rate):
    """feed-forward cooling boost (Eq. 4.7), clamped to [0, Qa_max]"""
    Qloss, Qrad = losses(T)
    r = rate if T > Mf_t else 0.0
    return min(max(-Ceff(T, m, 0.0) * r - Qloss - Qrad, 0.0), Qa_max)


def run(mS, mF, rate=None):
    def rhs(t, x):
        T = x[0]
        Qloss, Qrad = losses(T)
        Qa = Q_active(T, rate) if rate is not None else 0.0
        dTdt = (-Qloss - Qrad - Qa) / Ceff(T, mS, mF)
        return [dTdt, dxidT(T) * dTdt]
    t, T, xi = ode45(rhs, [0, Tcool_span], [Tset, xiA0], 0.02)
    i = np.flatnonzero(T <= Mf_t)[0]
    Qa = np.array([Q_active(Tk, rate) for Tk in T]) if rate is not None else np.zeros_like(T)
    return dict(t=t, T=T, xi=xi, tMf=t[i], E=trapz(Qa[:i + 1], t[:i + 1]), Qpk=Qa[:i + 1].max())


def fall_9010(t, s, smax):
    return t[np.flatnonzero(s <= 0.1 * smax)[0]] - t[np.flatnonzero(s <= 0.9 * smax)[0]]


rate10 = (Mf_t - Tset) / 10.0
m1 = run(m_SMA, m_fil)                 # Method 1: composite, passive
m2 = run(m, 0.0, rate10)               # Method 2: pure wire + active boost, 10 s target
iso = run(m, 0.0)                      # isolation: pure wire, passive
smax1, smax2 = eps_max * (1 - phi) * Lwire * 1e3, eps_max * Lwire * 1e3
f1 = fall_9010(m1["t"], smax1 * (1 - m1["xi"]), smax1)
f2 = fall_9010(m2["t"], smax2 * (1 - m2["xi"]), smax2)
print("=== sma_cooling.py: COOLING, Method 1 vs Method 2 ===")
print(f"Target rate = {rate10:.3f} degC/s, Q_active,max = {Qa_max * 1e3:.2f} mW")
print(f"t_Mf: Method 1 = {m1['tMf']:.2f} s, Method 2 = {m2['tMf']:.2f} s  ->  "
      f"{100 * (m1['tMf'] - m2['tMf']) / m1['tMf']:.1f}% faster")
print(f"Method 2 auxiliary energy = {m2['E'] * 1e3:.2f} mJ, peak power = {m2['Qpk'] * 1e3:.2f} mW")
print(f"Isolation: pure wire passive = {iso['tMf']:.2f} s  ->  dilution-only speedup "
      f"{100 * (iso['tMf'] - m1['tMf']) / iso['tMf']:.1f}%")
print(f"Stroke fall time 90-10%: Method 1 = {f1:.3f} s, Method 2 = {f2:.3f} s")
print("Cooling-target sweep (same ceiling): target, t_Mf, E_aux, peak Q")
for tgt in [10, 5, 3, 2, 1]:
    r = run(m, 0.0, (Mf_t - Tset) / tgt)
    print(f"  {tgt:4.0f} s  {r['tMf']:6.2f} s  {r['E'] * 1e3:6.1f} mJ  {r['Qpk'] * 1e3:6.1f} mW")
