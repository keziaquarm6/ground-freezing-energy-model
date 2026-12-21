"""
Ground freezing: energy demand and freezing-front advance in saturated soil.

Part 1  Energy needed to freeze a volume of water-saturated ground
        (sensible heat above freezing + latent heat + sensible heat below freezing).
Part 2  1D freezing front advancing from a cold boundary (e.g. a freeze pipe or
        a cold wall) into saturated ground, solved with an enthalpy-method finite
        difference scheme and checked against the classical analytical
        one-phase Stefan solution (Neumann).

Simplifications (deliberate, listed in README.md):
  - 1D, constant thermal properties in each phase
  - all pore water freezes at exactly 0 C (no unfrozen water content)
  - no groundwater flow, no frost heave, no mechanics
  - property values are typical textbook-range numbers, NOT site data
"""
import csv
import os
import numpy as np
from scipy.optimize import brentq
from scipy.special import erf
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "results")
os.makedirs(OUT, exist_ok=True)

# ----------------------------------------------------------------------------
# Illustrative properties of saturated sand (typical textbook ranges)
# ----------------------------------------------------------------------------
n = 0.35            # porosity (-)
rho_w = 1000.0      # water density (kg/m3)
L_w = 334e3         # latent heat of fusion of water (J/kg)
L_v = n * rho_w * L_w        # volumetric latent heat of the saturated soil (J/m3)

C_u = 2.9e6         # volumetric heat capacity, unfrozen saturated soil (J/m3/K)
C_f = 2.1e6         # volumetric heat capacity, frozen saturated soil (J/m3/K)
k_u = 2.0           # thermal conductivity, unfrozen (W/m/K)
k_f = 2.6           # thermal conductivity, frozen (W/m/K)
T_f = 0.0           # freezing temperature (C)

DAY = 86400.0


# ----------------------------------------------------------------------------
# Part 1: energy to freeze a volume
# ----------------------------------------------------------------------------
def energy_per_m3(T_initial, T_final):
    """Energy to remove from 1 m3 of saturated ground, J/m3.
    T_initial >= 0 C (unfrozen), T_final <= 0 C (frozen)."""
    sensible_unfrozen = C_u * (T_initial - T_f)
    latent = L_v
    sensible_frozen = C_f * (T_f - T_final)
    return sensible_unfrozen + latent + sensible_frozen, sensible_unfrozen, latent, sensible_frozen


def energy_table():
    rows = []
    for T0 in (2.0, 5.0, 10.0):
        for T1 in (-5.0, -10.0, -20.0):
            tot, su, la, sf = energy_per_m3(T0, T1)
            rows.append({
                "T_initial_C": T0, "T_final_C": T1,
                "sensible_unfrozen_MJ_m3": su / 1e6,
                "latent_MJ_m3": la / 1e6,
                "sensible_frozen_MJ_m3": sf / 1e6,
                "total_MJ_m3": tot / 1e6,
                "total_kWh_m3": tot / 3.6e6,
                "latent_share_pct": 100 * la / tot,
            })
    with open(os.path.join(OUT, "energy_to_freeze.csv"), "w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=list(rows[0].keys()))
        w.writeheader()
        for r in rows:
            w.writerow({k: (round(v, 3) if isinstance(v, float) else v) for k, v in r.items()})
    return rows


# ----------------------------------------------------------------------------
# Part 2a: analytical one-phase Stefan (Neumann) solution
#   Soil initially at T_f (unfrozen, isothermal). Boundary at x=0 held at T_s < T_f.
#   Front: s(t) = 2 * lam * sqrt(alpha_f * t)
#   lam * exp(lam^2) * erf(lam) = Ste / sqrt(pi),  Ste = C_f * (T_f - T_s) / L_v
# ----------------------------------------------------------------------------
def stefan_lambda(T_s):
    ste = C_f * (T_f - T_s) / L_v
    g = lambda lam: lam * np.exp(lam ** 2) * erf(lam) - ste / np.sqrt(np.pi)
    return brentq(g, 1e-9, 5.0), ste


def front_analytical(t, T_s):
    lam, _ = stefan_lambda(T_s)
    alpha_f = k_f / C_f
    return 2.0 * lam * np.sqrt(alpha_f * t)


# ----------------------------------------------------------------------------
# Part 2b: enthalpy-method finite-difference solver (explicit)
#   H [J/m3]: H<-L_v frozen, -L_v<=H<=0 mushy (T=T_f), H>0 unfrozen
# ----------------------------------------------------------------------------
def temp_from_H(H):
    T = np.empty_like(H)
    fro = H < -L_v
    liq = H > 0.0
    mush = ~(fro | liq)
    T[fro] = T_f + (H[fro] + L_v) / C_f
    T[mush] = T_f
    T[liq] = T_f + H[liq] / C_u
    return T


def frozen_fraction(H):
    return np.clip(-H / L_v, 0.0, 1.0)


def solve(T_s, T_0, length, dx, t_end, n_out=200):
    """Boundary x=0 at T_s (fixed); far end insulated. Returns times, front, energy, T profile."""
    N = int(round(length / dx))
    x = (np.arange(N) + 0.5) * dx
    H = np.where(T_0 > T_f, C_u * (T_0 - T_f), 0.0) * np.ones(N)
    # stable explicit step (use the larger diffusivity)
    alpha_max = max(k_f / C_f, k_u / C_u)
    dt = 0.4 * dx * dx / alpha_max
    steps = int(np.ceil(t_end / dt))
    dt = t_end / steps
    out_every = max(1, steps // n_out)

    times, fronts, extracted = [0.0], [0.0], [0.0]
    H0_total = H.sum() * dx
    for step in range(1, steps + 1):
        T = temp_from_H(H)
        k = np.where(frozen_fraction(H) > 0.5, k_f, k_u)
        # conductivity at faces: harmonic mean
        kf = 2 * k[:-1] * k[1:] / (k[:-1] + k[1:])
        flux = -kf * (T[1:] - T[:-1]) / dx            # W/m2, positive in +x
        # boundary face at x=0: half-cell distance to the fixed temperature
        flux0 = -k[0] * (T[0] - T_s) / (0.5 * dx)
        dH = np.zeros(N)
        dH[0] += (flux0 - flux[0])
        dH[1:-1] += (flux[:-1] - flux[1:])
        dH[-1] += flux[-1]                              # insulated far end: flux out = 0
        H += dt * dH / dx
        if step % out_every == 0 or step == steps:
            times.append(step * dt)
            fronts.append(frozen_fraction(H).sum() * dx)
            extracted.append(-(H.sum() * dx - H0_total))
    return np.array(times), np.array(fronts), np.array(extracted), x, temp_from_H(H)


def run():
    T_s = -20.0
    T_0 = T_f                  # isothermal at freezing: matches the one-phase analytical case
    length = 6.0               # m, long enough that the far end is not reached
    t_end = 90 * DAY

    lam, ste = stefan_lambda(T_s)
    print(f"Stefan number = {ste:.4f}, lambda = {lam:.4f}")

    # Convergence study at t = t_end
    s_exact = front_analytical(t_end, T_s)
    conv_rows = []
    for dx in (0.04, 0.02, 0.01, 0.005):
        t, s, E, x, T = solve(T_s, T_0, length, dx, t_end)
        err = abs(s[-1] - s_exact)
        conv_rows.append((dx, s[-1], s_exact, err, 100 * err / s_exact))
        print(f"dx={dx:6.3f} m  front={s[-1]:.4f} m  exact={s_exact:.4f} m  "
              f"abs err={err:.4f} m ({100*err/s_exact:.2f} %)")
    with open(os.path.join(OUT, "convergence.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["dx_m", "front_numerical_m", "front_analytical_m", "abs_error_m", "rel_error_pct"])
        for r in conv_rows:
            w.writerow([r[0], round(r[1], 5), round(r[2], 5), round(r[3], 5), round(r[4], 3)])

    # Fine solution for plots
    dx_fine = 0.005
    t, s, E, x, Tprof = solve(T_s, T_0, length, dx_fine, t_end)
    s_an = front_analytical(t, T_s)

    # Energy check: extracted energy per m2 vs analytical one-phase value
    # analytical: L_v*s + C_f*integral of (T_f - T) over frozen zone; use numerical profile for the sum check
    # Here we check: energy extracted equals L_v*s + sensible cooling of the frozen zone (profile)
    T_final = Tprof
    frozen_mask = T_final < T_f - 1e-9
    sens = (C_f * (T_f - T_final[frozen_mask])).sum() * dx_fine
    E_profile = L_v * s[-1] + sens
    print(f"Energy extracted (boundary history) = {E[-1]/1e6:.3f} MJ/m2; "
          f"from final profile = {E_profile/1e6:.3f} MJ/m2; "
          f"difference = {100*abs(E[-1]-E_profile)/E[-1]:.2f} %")

    # ---- Figure 1: front position vs time
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.plot(t / DAY, s_an, "k-", lw=2, label="Analytical (Neumann one-phase)")
    ax.plot(t / DAY, s, "r--", lw=2, label=f"Finite difference (dx = {dx_fine*100:.1f} cm)")
    ax.set_xlabel("Time (days)")
    ax.set_ylabel("Freezing front position (m)")
    ax.set_title("Freezing front into saturated ground, boundary at -20 C")
    ax.legend(frameon=False)
    ax.margins(0.04)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "front_vs_time.png"), dpi=200)
    plt.close(fig)

    # ---- Figure 2: convergence
    fig, ax = plt.subplots(figsize=(5.0, 4.0))
    dxs = [r[0] * 100 for r in conv_rows]
    errs = [r[4] for r in conv_rows]
    ax.loglog(dxs, errs, "o-", color="tab:blue")
    ax.set_xticks(dxs)
    ax.set_xticklabels([f"{d:g}" for d in dxs])
    ax.minorticks_off()
    ax.set_yticks([0.02, 0.05, 0.1])
    ax.set_yticklabels(["0.02", "0.05", "0.1"])
    ax.set_xlabel("Cell size dx (cm)")
    ax.set_ylabel("Front error at 90 days (%)")
    ax.set_title("Numerical error shrinks with grid refinement")
    ax.margins(0.1)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "convergence.png"), dpi=200)
    plt.close(fig)

    # ---- Figure 3: temperature profile at 90 days
    fig, ax = plt.subplots(figsize=(6.0, 4.0))
    ax.plot(x, Tprof, color="tab:blue", lw=2)
    ax.axvline(s[-1], color="gray", ls=":", label="Front position")
    ax.set_xlim(0, 3.0)
    ax.set_xlabel("Distance from cold boundary (m)")
    ax.set_ylabel("Temperature (C)")
    ax.set_title("Temperature profile after 90 days")
    ax.legend(frameon=False)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "temperature_profile.png"), dpi=200)
    plt.close(fig)

    # ---- Energy table and per-metre-of-front estimates
    rows = energy_table()
    r = [x for x in rows if x["T_initial_C"] == 5.0 and x["T_final_C"] == -10.0][0]
    print("Energy to freeze 1 m3 from +5 C to -10 C: "
          f"{r['total_MJ_m3']:.1f} MJ = {r['total_kWh_m3']:.1f} kWh; "
          f"latent share = {r['latent_share_pct']:.0f} %")

    # Front position at selected times
    summary = []
    for d in (7, 30, 60, 90):
        summary.append((d, float(front_analytical(d * DAY, T_s)), float(np.interp(d * DAY, t, s))))
    with open(os.path.join(OUT, "front_summary.csv"), "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["day", "front_analytical_m", "front_numerical_m"])
        for d, a, nmr in summary:
            w.writerow([d, round(a, 4), round(nmr, 4)])
    for d, a, nmr in summary:
        print(f"day {d:3d}: analytical {a:.3f} m, numerical {nmr:.3f} m")


if __name__ == "__main__":
    run()
