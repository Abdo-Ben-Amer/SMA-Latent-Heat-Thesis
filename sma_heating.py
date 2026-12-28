"""sma_heating.py (Python cross-check): HEATING leg, Method 1 (composite
dilution, fixed Iset ramp) vs Method 2 (FF-LHC, oracle), isolation check, and the
supplementary feed-forward-without-latent-term and hybrid runs.
Mirrors AppendixB_Heating.m (Appendix B) and run_heating of Appendix E."""
import numpy as np
from scipy.integrate import solve_ivp

d, Lwire, rho_m, cp = 150e-6, 10e-3, 6450.0, 837.0
h_conv, Tamb, L_lat = 120.0, 25.0, 24000.0
As_t, Af_t = 68.0, 78.0
rho_A, rho_M = 1.00e-6, 0.80e-6      # Flexinol datasheet [14]
eps_max, epsilon, sigma_SB = 0.04, 0.30, 5.670374419e-8
Ac = np.pi * (d / 2) ** 2
Asurf = np.pi * d * Lwire
m = rho_m * Ac * Lwire
a_A = np.pi / (Af_t - As_t)
phi, rho_f, cp_f = 0.15, 2260.0, 710.0
m_SMA = (1 - phi) * rho_m * Ac * Lwire
m_fil = phi * rho_f * Ac * Lwire
theat, Tbig, Tset, Ilimit = 10.0, 45.0, Af_t + 12, 0.4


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
    """trapezoidal rule (same as MATLAB trapz)"""
    return float(np.sum((y[1:] + y[:-1]) * np.diff(x)) / 2)


def losses(T):
    return (h_conv * Asurf * (T - Tamb),
            epsilon * sigma_SB * Asurf * ((T + 273.15) ** 4 - (Tamb + 273.15) ** 4))


def Rwire(xi):
    return (rho_A + (rho_M - rho_A) * xi) * Lwire / Ac


def dxidT(T):
    return -0.5 * a_A * np.sin(a_A * (T - As_t)) if As_t < T < Af_t else 0.0


def Ceff_pure(T):
    return m * cp - m * L_lat * dxidT(T)


def Ceff_comp(T, mS=m_SMA, mF=m_fil):
    return mS * cp - mS * L_lat * dxidT(T) + mF * cp_f


Ql, Qr = losses(Tset)
Iset = np.sqrt((Ql + Qr) / Rwire(0.0))         # sized with the austenite resistance (Eq. 4.4)
rate_ref = (Tset - Tamb) / theat


def I_ff(T, xi, cap):
    """feed-forward law (Eq. 2.9); cap(T) is the heat capacity used by the controller"""
    rate = rate_ref if T < Tset else 0.0
    Qloss, Qrad = losses(T)
    return min(np.sqrt(max(0.0, cap(T) * rate + Qloss + Qrad) / Rwire(xi)), Ilimit)


def rhs(t, x, Ifun, plant_cap):
    T, xi = x
    I = Ifun(t, T, xi)
    Qloss, Qrad = losses(T)
    dTdt = (I ** 2 * Rwire(xi) - Qloss - Qrad) / plant_cap(T)
    return [dTdt, dxidT(T) * dTdt]


def run(Ifun, plant_cap):
    t, T, xi = ode45(lambda t, x: rhs(t, x, Ifun, plant_cap), [0, Tbig], [Tamb, 1.0], 0.01)
    I = np.array([Ifun(tk, Tk, xk) for tk, Tk, xk in zip(t, T, xi)])
    i = np.flatnonzero(T >= Af_t)[0]
    E = trapz(I[:i + 1] ** 2 * Rwire(xi[:i + 1]), t[:i + 1])
    return dict(t=t, T=T, xi=xi, I=I, tAf=t[i], E=E, Ipk=I[:i + 1].max())


def rise_1090(t, s, smax):
    return t[np.flatnonzero(s >= 0.9 * smax)[0]] - t[np.flatnonzero(s >= 0.1 * smax)[0]]


ramp = lambda t, T, xi: Iset * min(t / theat, 1.0)
m1 = run(ramp, Ceff_comp)                                         # Method 1
m2 = run(lambda t, T, xi: I_ff(T, xi, Ceff_pure), Ceff_pure)      # Method 2 (FF-LHC)
iso = run(ramp, Ceff_pure)                                        # isolation check
nolat = run(lambda t, T, xi: I_ff(T, xi, lambda T: m * cp), Ceff_pure)   # FF without latent term
hyb = run(lambda t, T, xi: I_ff(T, xi, Ceff_comp), Ceff_comp)    # hybrid: composite + FF-LHC

smax1, smax2 = eps_max * (1 - phi) * Lwire * 1e3, eps_max * Lwire * 1e3
r1 = rise_1090(m1["t"], smax1 * (1 - m1["xi"]), smax1)
r2 = rise_1090(m2["t"], smax2 * (1 - m2["xi"]), smax2)
pct = lambda a, b: 100 * (a - b) / a
print("=== sma_heating.py: HEATING, Method 1 vs Method 2 ===")
print(f"Iset = {Iset:.4f} A")
print(f"t_Af: Method 1 = {m1['tAf']:.2f} s, Method 2 = {m2['tAf']:.2f} s  ->  {pct(m1['tAf'], m2['tAf']):.1f}% faster")
print(f"Energy: Method 1 = {m1['E'] * 1e3:.2f} mJ, Method 2 = {m2['E'] * 1e3:.2f} mJ  ->  {pct(m1['E'], m2['E']):.1f}% less")
print(f"Peak current: Method 1 = {m1['Ipk']:.3f} A, Method 2 = {m2['Ipk']:.3f} A")
print(f"Isolation: pure wire on Iset ramp = {iso['tAf']:.2f} s  ->  dilution-only speedup {pct(iso['tAf'], m1['tAf']):.1f}%")
print(f"Stroke rise time 10-90%: Method 1 = {r1:.3f} s, Method 2 = {r2:.3f} s; max stroke {smax1:.2f} / {smax2:.2f} mm")
print(f"FF without latent term: {nolat['tAf']:.2f} s, {nolat['E'] * 1e3:.1f} mJ  ->  latent-term gain "
      f"{pct(nolat['tAf'], m2['tAf']):.1f}% time, {pct(nolat['E'], m2['E']):.1f}% energy")
print(f"Hybrid (composite + FF-LHC): {hyb['tAf']:.2f} s, {hyb['E'] * 1e3:.1f} mJ")
