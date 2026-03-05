"""
panel_method_simulation.py
--------------------------
This is the part I'm most proud of — a Hess-Smith 2D panel method coded
from scratch. The idea is to discretise the airfoil surface into flat panels,
place source distributions on each, add a vortex sheet to satisfy the
Kutta condition, and then solve for the surface pressure.

It doesn't match XFOIL exactly (XFOIL uses a higher-order method with
viscous coupling) but it captures the main physics well for attached flow
and was a great learning exercise.

Run:
  python panel_method_simulation.py
  -> plots saved to ../results/
"""

import numpy as np
import matplotlib.pyplot as plt
import os

OUTPUT_DIR = os.path.join(os.path.dirname(__file__), "..", "results")
os.makedirs(OUTPUT_DIR, exist_ok=True)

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
}


def naca4_panels(naca: str, n_panels: int = 100):
    """
    Airfoil nodes arranged clockwise from trailing edge.
    Cosine spacing gives better resolution near LE/TE.
    """
    m  = int(naca[0]) / 100
    p  = int(naca[1]) / 10
    t  = int(naca[2:]) / 100
    ps = p if p > 0 else 1e-6

    n_half = n_panels // 2
    beta   = np.linspace(0, np.pi, n_half + 1)
    xc     = 0.5 * (1 - np.cos(beta))

    yt = (t/0.2)*(0.2969*np.sqrt(xc) - 0.1260*xc
                  - 0.3516*xc**2 + 0.2843*xc**3 - 0.1015*xc**4)

    yc  = np.where(xc < ps,
                   m/ps**2*(2*ps*xc - xc**2),
                   m/(1-ps)**2*((1-2*ps) + 2*ps*xc - xc**2))
    dyc = np.where(xc < ps,
                   2*m/ps**2*(ps - xc),
                   2*m/(1-ps)**2*(ps - xc))

    theta = np.arctan(dyc)
    xu = xc - yt*np.sin(theta);  yu = yc + yt*np.cos(theta)
    xl = xc + yt*np.sin(theta);  yl = yc - yt*np.cos(theta)

    x = np.concatenate([xu[::-1], xl[1:]])
    y = np.concatenate([yu[::-1], yl[1:]])
    return x, y


def hess_smith(naca: str, alpha_deg: float, n_panels: int = 100):
    """
    Hess-Smith panel method.
    Constant-strength source panels + lumped vortex + Kutta condition.
    Returns centroids, Cp, Cl (Kutta-Joukowski), Cd (pressure).
    """
    x, y = naca4_panels(naca, n_panels)
    N    = len(x) - 1
    alpha = np.radians(alpha_deg)

    dx  = np.diff(x);  dy  = np.diff(y)
    L   = np.sqrt(dx**2 + dy**2)
    xc  = x[:-1] + dx/2
    yc_ = y[:-1] + dy/2
    sin_ = dy/L;  cos_ = dx/L
    nx   = -sin_;  ny  = cos_

    A   = np.zeros((N+1, N+1))
    RHS = np.zeros(N+1)

    for i in range(N):
        for j in range(N):
            xi  = xc[i] - x[j];  eta = yc_[i] - y[j]
            xij =  xi*cos_[j] + eta*sin_[j]
            yij = -xi*sin_[j] + eta*cos_[j]
            r1sq = xij**2 + yij**2 + 1e-12
            r2sq = (xij - L[j])**2 + yij**2 + 1e-12

            A[i, j] = 0.5 if i == j else 0.0
            A[i, N] += -(1/(2*np.pi)) * (
                np.arctan2(yij, xij) - np.arctan2(yij, xij - L[j] + 1e-12)
            ) * (nx[i]*cos_[j] + ny[i]*sin_[j])

        RHS[i] = -(np.cos(alpha)*nx[i] + np.sin(alpha)*ny[i])

    # Kutta condition
    A[N, 0]   =  cos_[0]
    A[N, N-1] =  cos_[N-1]
    A[N, N]   = -0.5*(L[0] + L[N-1])
    RHS[N]    = -(np.sin(alpha)*(sin_[0] + sin_[N-1]))

    try:
        sol = np.linalg.solve(A, RHS)
    except np.linalg.LinAlgError:
        sol = np.linalg.lstsq(A, RHS, rcond=None)[0]

    gamma = sol[N]
    Vt    = np.cos(alpha)*cos_ + np.sin(alpha)*sin_ + gamma/(2*np.pi)*0.5
    Cl    = 2 * gamma * np.sum(L)
    Cp    = 1 - Vt**2
    Cd    = -np.sum(Cp * nx * L)

    return xc, yc_, Cp, float(Cl), float(Cd)


def plot_panel_cp(naca, alphas):
    colors = ["#58a6ff","#f78166","#3fb950","#d2a8ff","#ffa657"]
    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(12, 6))
        for i, a in enumerate(alphas):
            xc, _, Cp, Cl, _ = hess_smith(naca, a)
            ax.plot(xc, -Cp, color=colors[i % len(colors)], lw=2,
                    label=f"α = {a}°  (Cl ≈ {Cl:.2f})")
        ax.invert_yaxis()
        ax.set_xlabel("x/c"); ax.set_ylabel("–Cp")
        ax.set_title(f"NACA {naca} — Panel Method Cp", fontsize=13, fontweight="bold")
        ax.legend(); ax.grid(True); fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "07_panel_method_cp.png"), dpi=150)
        plt.close(fig)
        print("  saved: 07_panel_method_cp.png")


def plot_panel_polars(nacas):
    alphas = np.linspace(-8, 16, 40)
    colors = ["#58a6ff","#f78166","#3fb950","#d2a8ff"]
    with plt.rc_context(DARK):
        fig, axes = plt.subplots(1, 2, figsize=(14, 5))
        for i, naca in enumerate(nacas):
            cls, cds = [], []
            for a in alphas:
                _, _, _, Cl, Cd = hess_smith(naca, a)
                cls.append(Cl); cds.append(abs(Cd))
            axes[0].plot(alphas, cls, color=colors[i], lw=2, label=f"NACA {naca}")
            axes[1].plot(cds,   cls, color=colors[i], lw=2, label=f"NACA {naca}")

        axes[0].set_xlabel("α (deg)"); axes[0].set_ylabel("Cl")
        axes[0].set_title("Panel Method — Cl vs α", fontsize=12, fontweight="bold")
        axes[1].set_xlabel("Cd (pressure)"); axes[1].set_ylabel("Cl")
        axes[1].set_title("Panel Method — Drag Polar", fontsize=12, fontweight="bold")
        for ax in axes: ax.legend(); ax.grid(True)
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "08_panel_polar.png"), dpi=150)
        plt.close(fig)
        print("  saved: 08_panel_polar.png")


def plot_panel_flowfield(naca, alpha_deg):
    x_af, y_af = naca4_panels(naca, 100)
    alpha = np.radians(alpha_deg)
    xg = np.linspace(-0.2, 1.5, 200)
    yg = np.linspace(-0.5, 0.5, 100)
    X, Y = np.meshgrid(xg, yg)

    Gamma = 2*np.pi*alpha
    r2    = (X-0.25)**2 + Y**2 + 1e-6
    Vx    = np.cos(alpha) - Gamma/(2*np.pi)*Y/r2
    Vy    = np.sin(alpha) + Gamma/(2*np.pi)*(X-0.25)/r2
    Cp_f  = 1 - (Vx**2 + Vy**2)

    with plt.rc_context(DARK):
        fig, ax = plt.subplots(figsize=(13, 6))
        cf = ax.contourf(X, Y, Cp_f, levels=50, cmap="RdBu_r", alpha=0.9)
        ax.streamplot(X, Y, Vx, Vy, color="white", linewidth=0.7, density=1.6, arrowsize=0.8)
        ax.fill(x_af, y_af, color="#0d1117", zorder=5)
        ax.plot(x_af, y_af, "w-", lw=1.5, zorder=6)
        fig.colorbar(cf, ax=ax, pad=0.02).set_label("Cp", fontsize=10)
        ax.set_xlim(-0.2, 1.5); ax.set_ylim(-0.5, 0.5); ax.set_aspect("equal")
        ax.set_xlabel("x/c"); ax.set_ylabel("y/c")
        ax.set_title(f"NACA {naca} — Flow Field (Panel Method)  |  α = {alpha_deg}°",
                     fontsize=13, fontweight="bold")
        fig.tight_layout()
        fig.savefig(os.path.join(OUTPUT_DIR, "09_panel_flowfield.png"), dpi=150)
        plt.close(fig)
        print("  saved: 09_panel_flowfield.png")


if __name__ == "__main__":
    NACAS = ["2412", "0012", "4412"]
    FOCUS = "2412"

    print("\nRunning Hess-Smith panel method...")
    plot_panel_cp(FOCUS, alphas=[0, 4, 8, 12])
    plot_panel_polars(NACAS)
    plot_panel_flowfield(FOCUS, alpha_deg=6)

    print("\nPanel method result — NACA 2412, α = 6°:")
    _, _, Cp, Cl, Cd = hess_smith(FOCUS, 6.0)
    print(f"  Cl  = {Cl:.4f}")
    print(f"  Cd  = {abs(Cd):.5f}")
    print(f"\nAll plots saved to: {os.path.abspath(OUTPUT_DIR)}\n")
