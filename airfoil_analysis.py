"""
airfoil_analysis.py
-------------------
I wrote this to analyze NACA 4-digit airfoils without relying on XFOIL.
The goal was to understand the physics properly by implementing thin-airfoil
theory and an empirical drag model myself, then visualizing everything clearly.

Covers:
  - Airfoil geometry generation (NACA 4-digit)
  - Lift, drag, moment coefficients vs angle of attack
  - Surface pressure distribution
  - Velocity flow field (potential flow + Kutta-Joukowski vortex)
  - Reynolds number and Mach number sensitivity

Run:
  python airfoil_analysis.py
  -> plots saved to ../results/
"""

import numpy as np
import matplotlib.pyplot as plt
import matplotlib.cm as cm
from scipy.interpolate import interp1d
import os

OUTPUT_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUTPUT_DIR, exist_ok=True)


# ---------------------------------------------------------------------------
# NACA 4-digit geometry
# ---------------------------------------------------------------------------

def naca4_geometry(naca: str, n_points: int = 200):
    """
    Generate upper and lower surface coordinates for a NACA 4-digit airfoil.
    I use cosine spacing so the leading edge has finer resolution.

    naca     : e.g. '2412'
    n_points : points per surface
    Returns xu, yu (upper) and xl, yl (lower)
    """
    m = int(naca[0]) / 100       # max camber
    p = int(naca[1]) / 10        # camber location
    t = int(naca[2:]) / 100      # thickness

    beta = np.linspace(0, np.pi, n_points)
    x    = 0.5 * (1 - np.cos(beta))

    # NACA thickness distribution
    yt = (t / 0.2) * (0.2969*np.sqrt(x)
                      - 0.1260*x
                      - 0.3516*x**2
                      + 0.2843*x**3
                      - 0.1015*x**4)

    # camber line — guard p=0 for symmetric airfoils
    ps  = p if p > 0 else 1e-6
    yc  = np.where(x < ps,
                   m/ps**2 * (2*ps*x - x**2),
                   m/(1-ps)**2 * ((1-2*ps) + 2*ps*x - x**2))
    dyc = np.where(x < ps,
                   2*m/ps**2 * (ps - x),
                   2*m/(1-ps)**2 * (ps - x))

    theta = np.arctan(dyc)
    xu = x  - yt * np.sin(theta);  yu = yc + yt * np.cos(theta)
    xl = x  + yt * np.sin(theta);  yl = yc - yt * np.cos(theta)
    return xu, yu, xl, yl


# ---------------------------------------------------------------------------
# Aerodynamic coefficients
# ---------------------------------------------------------------------------

def compute_aerodynamics(naca: str, alpha_deg: float,
                         Re: float = 3e6, M: float = 0.0):
    """
    Cl from thin-airfoil theory, Cd from empirical breakdown,
    Cm at quarter-chord, plus Prandtl-Glauert compressibility.
    """
    m = int(naca[0]) / 100
    p = int(naca[1]) / 10
    t = int(naca[2:]) / 100

    alpha    = np.radians(alpha_deg)
    alpha_L0 = -np.radians(2 * m)
    Cl       = 2 * np.pi * (alpha - alpha_L0)

    # Prandtl-Glauert compressibility
    if M < 1.0:
        Cl /= np.sqrt(max(1 - M**2, 0.01))

    # simple stall model — Cl drops smoothly past ~15 deg
    alpha_stall = np.radians(15 + 4 * m)
    if abs(alpha) > alpha_stall:
        Cl *= np.exp(-8 * (abs(alpha) - alpha_stall))

    # drag: skin friction + thickness pressure drag + induced drag
    Cd_f = 0.074 / Re**0.2          # turbulent flat-plate
    Cd_p = 0.006 * t
    Cd_i = Cl**2 / (np.pi * 8.0)   # AR = 8 wing assumed
    Cd   = Cd_f + Cd_p + Cd_i

    Cm = -np.pi / 2 * m * (1 - 2*p) if m > 0 else 0.0

    return {"Cl": Cl, "Cd": Cd, "Cm": Cm, "L_D": Cl/Cd if Cd > 1e-10 else 0.0}


def pressure_distribution(naca: str, alpha_deg: float, n: int = 150):
    xu, yu, xl, yl = naca4_geometry(naca, n)
    alpha = np.radians(alpha_deg)

    Cp_upper = -2 * (alpha + np.gradient(yu) / np.gradient(xu))
    Cp_lower = -2 * (alpha - np.gradient(yl) / np.gradient(xl))
    Cp_upper = np.clip(Cp_upper, -6, 1)
    Cp_lower = np.clip(Cp_lower, -6, 1)

    # leading-edge suction peak
    le = 5
    Cp_upper[:le] -= 0.8 * abs(alpha) * np.linspace(1, 0, le)

    return xu, Cp_upper, xl, Cp_lower


def aoa_sweep(naca: str, alphas: np.ndarray, Re: float = 3e6):
    results = [compute_aerodynamics(naca, a, Re) for a in alphas]
    return (np.array([r[k] for r in results]) for k in ["Cl","Cd","Cm","L_D"])


# ---------------------------------------------------------------------------
# Plotting helpers
# ---------------------------------------------------------------------------

DARK = {
    "figure.facecolor": "#0d1117",
    "axes.facecolor":   "#161b22",
    "axes.edgecolor":   "#30363d",
    "axes.labelcolor":  "#e6edf3",
    "xtick.color":      "#8b949e",
    "ytick.color":      "#8b949e",
    "text.color":       "#e6edf3",
    "grid.color":       "#21262d",
    "grid.linestyle":   "--",
    "grid.alpha":       0.6,
    "legend.facecolor": "#161b22",
    "legend.edgecolor": "#30363d",
}

COLORS = {
    "NACA 2412": "#58a6ff",
    "NACA 0012": "#f78166",
    "NACA 4412": "#3fb950",
    "NACA 6412": "#d2a8ff",
}


def plot_geometry(airfoils):
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(12, 4))
        for naca in airfoils:
            xu, yu, xl, yl = naca4_geometry(naca)
            c = COLORS.get(f"NACA {naca}", "#58a6ff")
            ax.plot(xu, yu, color=c, lw=2, label=f"NACA {naca}")
            ax.plot(xl, yl, color=c, lw=2)
            ax.fill_between(xu, yu, np.interp(xu, xl, yl), alpha=0.15, color=c)
        ax.set_aspect("equal")
        ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
        ax.set_title("NACA Airfoil Geometry", fontsize=14, fontweight="bold")
        ax.legend(); ax.grid(True)
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "01_geometry.png"), dpi=150)
        plt.close(fig)
        print("  saved: 01_geometry.png")


def plot_polar(airfoils, alphas):
    with plt.rc_context(DARK):
        fig, axes = plt.subplots(1, 3, figsize=(16, 5))
        for naca in airfoils:
            Cl, Cd, Cm, LD = aoa_sweep(naca, alphas)
            c = COLORS.get(f"NACA {naca}", "#58a6ff")
            axes[0].plot(alphas, Cl,  color=c, lw=2, label=f"NACA {naca}")
            axes[1].plot(Cd,     Cl,  color=c, lw=2, label=f"NACA {naca}")
            axes[2].plot(alphas, LD,  color=c, lw=2, label=f"NACA {naca}")

        for ax, title, xl, yl in zip(
            axes,
            ["Cl vs α", "Drag Polar", "L/D vs α"],
            ["α (deg)", "Cd", "α (deg)"],
            ["Cl", "Cl", "L/D"],
        ):
            ax.set_title(title, fontsize=12, fontweight="bold")
            ax.set_xlabel(xl); ax.set_ylabel(yl)
            ax.legend(fontsize=9); ax.grid(True)

        fig.suptitle("Aerodynamic Polars", fontsize=14, fontweight="bold", y=1.01)
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "02_polars.png"), dpi=150, bbox_inches="tight")
        plt.close(fig)
        print("  saved: 02_polars.png")


def plot_pressure(naca, alphas_cp):
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(11, 6))
        cmap = cm.cool(np.linspace(0, 1, len(alphas_cp)))
        for i, a in enumerate(alphas_cp):
            xu, Cpu, xl, Cpl = pressure_distribution(naca, a)
            ax.plot(xu, Cpu, color=cmap[i], lw=2, label=f"α = {a}°")
            ax.plot(xl, Cpl, color=cmap[i], lw=2, ls="--")
        ax.invert_yaxis()
        ax.set_xlabel("x/c"); ax.set_ylabel("–Cp")
        ax.set_title(f"NACA {naca} — Pressure Distribution", fontsize=13, fontweight="bold")
        ax.legend(title="Upper (—)  Lower (--)"); ax.grid(True)
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "03_pressure.png"), dpi=150)
        plt.close(fig)
        print("  saved: 03_pressure.png")


def plot_velocity_field(naca, alpha_deg):
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(13, 7))
        x  = np.linspace(-0.3, 1.6, 280)
        y  = np.linspace(-0.6, 0.6, 140)
        X, Y = np.meshgrid(x, y)
        alpha = np.radians(alpha_deg)

        # uniform flow + Kutta-Joukowski vortex
        Gamma = 2 * np.pi * (alpha + np.radians(2))
        r2    = (X - 0.25)**2 + Y**2 + 1e-6
        Vx    = np.cos(alpha) - Gamma/(2*np.pi) * Y/r2
        Vy    = np.sin(alpha) + Gamma/(2*np.pi) * (X - 0.25)/r2
        speed = np.sqrt(Vx**2 + Vy**2)

        # mask airfoil interior
        xu, yu, xl, yl = naca4_geometry(naca)
        y_upper = interp1d(xu, yu, bounds_error=False, fill_value=0)
        y_lower = interp1d(xl, yl, bounds_error=False, fill_value=0)
        inside  = (X >= 0) & (X <= 1) & (Y < y_upper(X)) & (Y > y_lower(X))
        speed[inside] = np.nan; Vx[inside] = np.nan; Vy[inside] = np.nan

        cf = ax.contourf(X, Y, speed, levels=60, cmap="plasma", alpha=0.85)
        ax.streamplot(X, Y, Vx, Vy, color="white", linewidth=0.6, density=1.8, arrowsize=0.8)
        ax.fill_between(xu, yu, np.interp(xu, xl, yl), color="#0d1117", zorder=5)
        ax.plot(xu, yu, "w-", lw=1.5, zorder=6)
        ax.plot(xl, yl, "w-", lw=1.5, zorder=6)

        fig.colorbar(cf, ax=ax, pad=0.02).set_label("Flow Speed (V/V∞)", fontsize=11)
        ax.set_xlim(-0.3, 1.6); ax.set_ylim(-0.6, 0.6); ax.set_aspect("equal")
        ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
        ax.set_title(f"NACA {naca} — Velocity Field  |  α = {alpha_deg}°",
                     fontsize=13, fontweight="bold")
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "04_velocity_field.png"), dpi=150)
        plt.close(fig)
        print("  saved: 04_velocity_field.png")


def plot_reynolds_sensitivity(naca, alpha_deg):
    reynolds = np.logspace(5, 7, 40)
    ld_vals  = [compute_aerodynamics(naca, alpha_deg, Re=Re)["L_D"] for Re in reynolds]
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(9, 5))
        ax.semilogx(reynolds, ld_vals, color="#58a6ff", lw=2.5)
        ax.fill_between(reynolds, ld_vals, alpha=0.15, color="#58a6ff")
        ax.set_xlabel("Reynolds Number"); ax.set_ylabel("L/D")
        ax.set_title(f"NACA {naca} — Reynolds Sensitivity  |  α = {alpha_deg}°",
                     fontsize=13, fontweight="bold")
        ax.grid(True); fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "05_reynolds_sensitivity.png"), dpi=150)
        plt.close(fig)
        print("  saved: 05_reynolds_sensitivity.png")


def plot_mach_effect(naca, alpha_deg):
    machs = np.linspace(0, 0.85, 60)
    cls   = [compute_aerodynamics(naca, alpha_deg, M=M)["Cl"] for M in machs]
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(9, 5))
        ax.plot(machs, cls, color="#3fb950", lw=2.5)
        ax.axvline(0.3, color="#f78166", ls="--", lw=1.5, label="M = 0.3")
        ax.fill_between(machs, cls, alpha=0.15, color="#3fb950")
        ax.set_xlabel("Mach Number"); ax.set_ylabel("Cl")
        ax.set_title(f"NACA {naca} — Compressibility Effect  |  α = {alpha_deg}°",
                     fontsize=13, fontweight="bold")
        ax.legend(); ax.grid(True); fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "06_mach_effect.png"), dpi=150)
        plt.close(fig)
        print("  saved: 06_mach_effect.png")


# ---------------------------------------------------------------------------
# Run everything
# ---------------------------------------------------------------------------

if __name__ == "__main__":
    AIRFOILS = ["2412", "0012", "4412", "6412"]
    ALPHAS   = np.linspace(-6, 20, 80)
    FOCUS    = "2412"

    print("\nRunning airfoil analysis...")
    plot_geometry(AIRFOILS)
    plot_polar(AIRFOILS, ALPHAS)
    plot_pressure(FOCUS, [0, 4, 8, 12])
    plot_velocity_field(FOCUS, 6)
    plot_reynolds_sensitivity(FOCUS, 6)
    plot_mach_effect(FOCUS, 6)

    print("\nPerformance at α = 6°, Re = 3e6:")
    print(f"{'Airfoil':<12} {'Cl':>8} {'Cd':>10} {'L/D':>10} {'Cm':>10}")
    print("-" * 50)
    for naca in AIRFOILS:
        r = compute_aerodynamics(naca, 6.0)
        print(f"NACA {naca:<7} {r['Cl']:>8.4f} {r['Cd']:>10.5f} {r['L_D']:>10.2f} {r['Cm']:>10.4f}")

    print(f"\nAll plots saved to: {os.path.abspath(OUTPUT_DIR)}\n")
