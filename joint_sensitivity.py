# Independent Python cross-check of Appendix G (Appendix H of the thesis)
# Run: python joint_sensitivity.py   (needs NumPy 2 or later and SciPy; writes its numbers to a "results" folder)
import itertools
import json
import numpy as np
from scipy.integrate import solve_ivp
sigma_SB = 5.670374419e-8
BASE = dict(
    d=150e-6, Lwire=10e-3, rho_m=6450, cp=837,
    rho_e_A=1.00e-6, rho_e_M=0.80e-6,
    h_conv=120, Tamb=25, L_lat=24000,
    As_t=68, Af_t=78, Ms_t=52, Mf_t=42,
    epsilon=0.3, phi=0.15, rho_filler=2260, cp_filler=710,
    theat=10.0,
    Imax=0.4,
    Ilimit=0.7,
    eps_max=0.04,
)
def losses(T, Tamb, h, Asurf, epsilon):
    Qloss = h * Asurf * (T - Tamb)
    T_K, Tamb_K = T + 273.15, Tamb + 273.15
    Qrad = epsilon * sigma_SB * Asurf * (T_K**4 - Tamb_K**4)
    return Qloss, Qrad
def run_case(p):
    d, Lwire, rho_m, cp = p["d"], p["Lwire"], p["rho_m"], p["cp"]
    rho_e_A, rho_e_M = p["rho_e_A"], p["rho_e_M"]
    h_conv, Tamb, L_lat = p["h_conv"], p["Tamb"], p["L_lat"]
    As_t, Af_t = p["As_t"], p["Af_t"]
    epsilon, phi = p["epsilon"], p["phi"]
    rho_filler, cp_filler = p["rho_filler"], p["cp_filler"]
    theat, Imax, Ilimit = p["theat"], p["Imax"], p["Ilimit"]
    Ac = np.pi * (d / 2) ** 2
    Asurf = np.pi * d * Lwire
    m = rho_m * Ac * Lwire
    a_A = np.pi / (Af_t - As_t)
    m_SMA = (1 - phi) * rho_m * Ac * Lwire
    m_filler = phi * rho_filler * Ac * Lwire
    def dxidT_heat(T):
        return -0.5 * a_A * np.sin(a_A * (T - As_t)) if As_t < T < Af_t else 0.0
    Tset = Af_t + 12
    Tbig = 45.0
    R_A_ss = rho_e_A * Lwire / Ac
    Qloss_ss = h_conv * Asurf * (Tset - Tamb)
    Qrad_ss = epsilon * sigma_SB * Asurf * ((Tset + 273.15)**4 - (Tamb + 273.15)**4)
    Iset = np.sqrt((Qloss_ss + Qrad_ss) / R_A_ss)
    dTref_dt = (Tset - Tamb) / theat
    def Rwire(xi):
        return (rho_e_A + (rho_e_M - rho_e_A) * xi) * Lwire / Ac
    def Ceff_pure(T):
        return m * cp - m * L_lat * dxidT_heat(T)
    def Ceff_composite(T):
        return m_SMA * cp - m_SMA * L_lat * dxidT_heat(T) + m_filler * cp_filler
    Iramp_fun = lambda t: Iset * min(t / theat, 1.0)
    def odef_m1(t, x):
        T, xi = x
        I = Iramp_fun(t)
        R = Rwire(xi)
        dxidT = dxidT_heat(T)
        Ceff = Ceff_composite(T)
        Qloss, Qrad = losses(T, Tamb, h_conv, Asurf, epsilon)
        dTdt = (I**2 * R - Qloss - Qrad) / Ceff
        return [dTdt, dxidT * dTdt]
    def Iff_cmd(T, xi, target_rate):
        dxidT = dxidT_heat(T)
        Ceff = Ceff_pure(T)
        Qloss, Qrad = losses(T, Tamb, h_conv, Asurf, epsilon)
        Qgen_req = Ceff * target_rate + Qloss + Qrad
        R = Rwire(xi)
        I = np.sqrt(max(0.0, Qgen_req) / R)
        return min(I, Ilimit)
    def odef_m2(t, x):
        T, xi = x
        rate = dTref_dt if T < Tset else 0.0
        I = Iff_cmd(T, xi, rate)
        R = Rwire(xi)
        dxidT = dxidT_heat(T)
        Ceff = Ceff_pure(T)
        Qloss, Qrad = losses(T, Tamb, h_conv, Asurf, epsilon)
        dTdt = (I**2 * R - Qloss - Qrad) / Ceff
        return [dTdt, dxidT * dTdt]
    opts = dict(method="RK45", rtol=1e-6, atol=1e-6, max_step=0.1)
    sol_m1 = solve_ivp(odef_m1, [0, Tbig], [Tamb, 1.0], **opts)
    t_m1, T_m1, xi_m1 = sol_m1.t, sol_m1.y[0], sol_m1.y[1]
    I_m1 = np.array([Iramp_fun(t) for t in t_m1])
    R_m1 = np.array([Rwire(xi) for xi in xi_m1])
    sol_m2 = solve_ivp(odef_m2, [0, Tbig], [Tamb, 1.0], **opts)
    t_m2, T_m2, xi_m2 = sol_m2.t, sol_m2.y[0], sol_m2.y[1]
    I_m2 = np.array([Iff_cmd(T, xi, dTref_dt if T < Tset else 0.0) for T, xi in zip(T_m2, xi_m2)])
    R_m2 = np.array([Rwire(xi) for xi in xi_m2])
    integration_success = bool(sol_m1.success and sol_m2.success)
    reached_Af = bool((T_m1 >= Af_t).any() and (T_m2 >= Af_t).any())
    valid = integration_success and reached_Af
    if not valid:
        return dict(
            speedup_pct=np.nan, energy_saving_pct=np.nan,
            E_m2_mJ=np.nan, Ipeak_m2=np.nan, E_m1_mJ=np.nan, Ipeak_m1=np.nan,
            integration_success=integration_success, reached_Af=reached_Af, valid=False,
            max_T_m1=float(T_m1.max()), max_T_m2=float(T_m2.max()),
        )
    i_Af_m1 = np.argmax(T_m1 >= Af_t)
    i_Af_m2 = np.argmax(T_m2 >= Af_t)
    t_Af_m1, t_Af_m2 = t_m1[i_Af_m1], t_m2[i_Af_m2]
    speedup_pct = 100 * (t_Af_m1 - t_Af_m2) / t_Af_m1
    E_m2 = np.trapezoid((I_m2[:i_Af_m2 + 1] ** 2) * R_m2[:i_Af_m2 + 1], t_m2[:i_Af_m2 + 1]) * 1e3
    E_m1 = np.trapezoid((I_m1[:i_Af_m1 + 1] ** 2) * R_m1[:i_Af_m1 + 1], t_m1[:i_Af_m1 + 1]) * 1e3
    Ipeak_m2 = I_m2[:i_Af_m2 + 1].max()
    Ipeak_m1 = I_m1[:i_Af_m1 + 1].max()
    energy_saving_pct = 100 * (E_m1 - E_m2) / E_m1 if E_m1 > 0 else np.nan
    return dict(
        speedup_pct=speedup_pct, energy_saving_pct=energy_saving_pct,
        E_m2_mJ=E_m2, E_m1_mJ=E_m1, Ipeak_m2=Ipeak_m2, Ipeak_m1=Ipeak_m1,
        integration_success=integration_success, reached_Af=reached_Af, valid=True,
    )
def make_params(h_conv, L_lat, window_width, phi, resistivity_scale):
    p = dict(BASE)
    p["h_conv"] = h_conv
    p["L_lat"] = L_lat
    p["Af_t"] = p["As_t"] + window_width
    p["phi"] = phi
    p["rho_e_A"] = BASE["rho_e_A"] * resistivity_scale
    p["rho_e_M"] = BASE["rho_e_M"] * resistivity_scale
    return p
h_levels = [80, 120, 160]
L_levels = [18000, 24000, 30000]
win_levels = [8, 10, 12]
phi_levels = [0.05, 0.10, 0.15, 0.20]
res_levels = [0.8, 1.0, 1.2]
combos = list(itertools.product(h_levels, L_levels, win_levels, phi_levels, res_levels))
print(f"Full factorial: {len(combos)} combinations")
ff_results = []
for (h, L, w, phi, r) in combos:
    p = make_params(h, L, w, phi, r)
    out = run_case(p)
    out.update(h_conv=h, L_lat=L, window=w, phi=phi, res_scale=r)
    ff_results.append(out)
ff_speedups = np.array([r["speedup_pct"] for r in ff_results if r["valid"]])
ff_energy_savings = np.array([r["energy_saving_pct"] for r in ff_results if r["valid"]])
n_conv = len(ff_speedups)
n_total = len(ff_results)
n_negative = int((ff_speedups <= 0).sum())
excluded = [r for r in ff_results if not r["valid"]]
print("\n=== FULL FACTORIAL RESULTS (324 jointly-varied combinations) ===")
print(f"Valid (ODE-solved AND reached A_f) cases: {n_conv}/{n_total}")
print(f"Method-2 speedup range: {ff_speedups.min():.1f}% to {ff_speedups.max():.1f}%")
print(f"Mean: {ff_speedups.mean():.1f}%  Median: {np.median(ff_speedups):.1f}%  Std: {ff_speedups.std():.1f}%")
print(f"Cases where Method 2 does NOT beat Method 1 (speedup <= 0): {n_negative}")
print(f"5th / 95th percentile: {np.percentile(ff_speedups,5):.1f}% / {np.percentile(ff_speedups,95):.1f}%")
print(f"\nExcluded (invalid) cases: {len(excluded)}")
for r in excluded:
    if not r["integration_success"]:
        reason = "ODE solver (solve_ivp) did not report success"
    else:
        af_t_val = BASE["As_t"] + r["window"]
        reason = (f"solver succeeded, but T never reached A_f={af_t_val:.0f} deg C within the "
                   f"fixed Tbig=45 s integration window "
                   f"(Method-1/composite max T={r['max_T_m1']:.2f} deg C, "
                   f"Method-2/FF-LHC max T={r['max_T_m2']:.2f} deg C)")
    print(f"  h={r['h_conv']}, L={r['L_lat']}, window={r['window']}, "
          f"phi={r['phi']}, res_scale={r['res_scale']}: {reason}")
worst = min([r for r in ff_results if r["valid"]], key=lambda r: r["speedup_pct"])
best = max([r for r in ff_results if r["valid"]], key=lambda r: r["speedup_pct"])
print(f"\nWorst case for Method 2: speedup={worst['speedup_pct']:.1f}% at "
      f"h={worst['h_conv']}, L={worst['L_lat']}, window={worst['window']}, phi={worst['phi']}, res_scale={worst['res_scale']}")
print(f"Best case for Method 2: speedup={best['speedup_pct']:.1f}% at "
      f"h={best['h_conv']}, L={best['L_lat']}, window={best['window']}, phi={best['phi']}, res_scale={best['res_scale']}")
rng = np.random.default_rng(42)
N = 800
h_s = rng.uniform(80, 160, N)
L_s = rng.uniform(18000, 30000, N)
w_s = rng.uniform(8, 12, N)
phi_s = rng.uniform(0.05, 0.20, N)
res_s = rng.uniform(0.8, 1.2, N)
mc_speedups = []
mc_energy = []
mc_excluded = 0
for i in range(N):
    p = make_params(h_s[i], L_s[i], w_s[i], phi_s[i], res_s[i])
    out = run_case(p)
    if out["valid"]:
        mc_speedups.append(out["speedup_pct"])
        mc_energy.append(out["energy_saving_pct"])
    else:
        mc_excluded += 1
mc_speedups = np.array(mc_speedups)
mc_energy = np.array(mc_energy)
print(f"\n=== MONTE CARLO RESULTS ({len(mc_speedups)}/{N} valid draws, {mc_excluded} excluded) ===")
print(f"Speedup: mean={mc_speedups.mean():.1f}%  std={mc_speedups.std():.1f}%  "
      f"min={mc_speedups.min():.1f}%  max={mc_speedups.max():.1f}%")
print(f"5th / 95th percentile speedup: {np.percentile(mc_speedups,5):.1f}% / {np.percentile(mc_speedups,95):.1f}%")
print(f"Fraction of draws where Method 2 does NOT beat Method 1: {(mc_speedups<=0).mean()*100:.2f}%")
print(f"Energy saving: mean={mc_energy.mean():.1f}%  std={mc_energy.std():.1f}%  "
      f"min={mc_energy.min():.1f}%  max={mc_energy.max():.1f}%")
import os
os.makedirs("results", exist_ok=True)
results_summary = dict(
    full_factorial=dict(
        n=n_total, n_valid=n_conv, n_excluded=len(excluded), n_nonpositive=n_negative,
        excluded_cases=[{k: r[k] for k in ("h_conv", "L_lat", "window", "phi", "res_scale",
                                            "integration_success", "reached_Af")} for r in excluded],
        speedup_min=float(ff_speedups.min()), speedup_max=float(ff_speedups.max()),
        speedup_mean=float(ff_speedups.mean()), speedup_median=float(np.median(ff_speedups)),
        speedup_std=float(ff_speedups.std()),
        speedup_p5=float(np.percentile(ff_speedups, 5)), speedup_p95=float(np.percentile(ff_speedups, 95)),
        energy_min=float(ff_energy_savings.min()), energy_max=float(ff_energy_savings.max()),
        energy_mean=float(ff_energy_savings.mean()), energy_std=float(ff_energy_savings.std()),
        worst_case=worst, best_case=best,
    ),
    monte_carlo=dict(
        n=N, n_valid=len(mc_speedups), n_excluded=mc_excluded,
        speedup_mean=float(mc_speedups.mean()), speedup_std=float(mc_speedups.std()),
        speedup_min=float(mc_speedups.min()), speedup_max=float(mc_speedups.max()),
        speedup_p5=float(np.percentile(mc_speedups, 5)), speedup_p95=float(np.percentile(mc_speedups, 95)),
        frac_nonpositive=float((mc_speedups <= 0).mean()),
        energy_mean=float(mc_energy.mean()), energy_std=float(mc_energy.std()),
        energy_min=float(mc_energy.min()), energy_max=float(mc_energy.max()),
    ),
)
with open("results/mc_results.json", "w") as f:
    json.dump(results_summary, f, indent=2, default=str)
np.save("results/mc_speedups.npy", mc_speedups)
np.save("results/mc_energy.npy", mc_energy)
np.save("results/ff_speedups.npy", ff_speedups)
np.save("results/ff_energy_savings.npy", ff_energy_savings)
print("\nDone. Saved results/mc_results.json, results/mc_speedups.npy, "
      "results/mc_energy.npy, results/ff_speedups.npy, results/ff_energy_savings.npy")
