"""
==============================================================================
Snell's Law as a Noether Invariant of the Gordon Optical Spacetime
==============================================================================
Author : Fábio Dayan Soares de Melo
ORCID  : https://orcid.org/0009-0006-6475-0187
E-mail : fdayan.melo@proton.me
GitHub : https://github.com/fdayan588/snell-gordon-noether
Year   : 2025
------------------------------------------------------------------------------

PHYSICAL SETUP
--------------
Light propagates in a 2D medium with refractive index n = n(x) in the x-z
plane.  The correct Gordon optical metric for a static dielectric at rest
(signature +---  c=1) is:

    ds^2 = (1/n^2) dt^2 - dx^2 - dz^2

This metric admits two independent Killing vectors:
    d_t  ->  (1/n^2) t_dot  =  E  =  const   (temporal symmetry)
    d_z  ->  -z_dot          =  P  =  const   (longitudinal symmetry)

Null geodesic condition (ds^2 = 0):
    x_dot^2 + z_dot^2 = E^2 * n(x)^2

With E = 1:
    x_dot = +/- sqrt( n(x)^2 - P^2 )
    z_dot = -P  (constant)

The angle theta from the interface normal (x-axis):
    sin(theta) = |z_dot| / sqrt(x_dot^2 + z_dot^2) = P / n(x)

Therefore:
    n(x) * sin(theta(x)) = P = const   <-- Snell's law as Noether invariant

NUMERICAL METHOD
----------------
The geodesic equation for x:
    d^2 x / d lambda^2 = n(x) * n'(x)

integrated via scipy solve_ivp (RK45, rtol=1e-11).

FIGURES
-------
  Fig. 1 -- Refractive index profile n(x)
  Fig. 2 -- Null geodesic ray trajectory in the x-z plane
  Fig. 3 -- Snell invariant n(x)*sin(theta) along the trajectory

==============================================================================
"""

# %% Imports
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp

plt.rcParams.update({
    "font.family": "serif",
    "font.size":   12,
    "axes.labelsize": 13,
    "axes.titlesize": 13,
    "legend.fontsize": 11,
    "figure.dpi": 120,
})

# %% Refractive index profile

def n_profile(x, n1=1.0, n2=1.5, x_center=0.0, width=0.5):
    """
    Smooth sigmoidal transition from n1 (x->-inf) to n2 (x->+inf).
        n(x) = n1 + (n2-n1) * [1 + tanh((x - x_center)/width)] / 2
    """
    return n1 + (n2 - n1) * 0.5 * (1.0 + np.tanh((x - x_center) / width))


def dn_dx(x, n1=1.0, n2=1.5, x_center=0.0, width=0.5):
    """
    Analytic derivative dn/dx.
        dn/dx = (n2-n1) / (2*width) * sech^2((x - x_center)/width)
    """
    t = np.tanh((x - x_center) / width)
    return (n2 - n1) / (2.0 * width) * (1.0 - t**2)


# %% Geodesic ODE  (Gordon metric, E = c = 1)
#
# State: s = [x, vx]
# vz = -P = const  (Killing d_z)
# Null: vx^2 = n(x)^2 - P^2
# Geodesic eq: d^2x/dlambda^2 = n(x) * n'(x)

def geodesic_ode(lam, state, P, n1, n2, x_center, width):
    x, vx = state
    nx  = n_profile(x, n1, n2, x_center, width)
    dnx = dn_dx(x,    n1, n2, x_center, width)
    return [vx, nx * dnx]


# %% Parameters

N1       = 1.0          # incident medium index
N2       = 1.5          # refracted medium index
X_CENTER = 0.0          # interface centre
WIDTH    = 0.6          # interface smoothness
THETA0   = np.radians(35.0)    # incident angle [rad]

# Snell invariant K = n1*sin(theta1) = P  (since E = c = 1)
K = N1 * np.sin(THETA0)
P = K

THETA2 = np.arcsin(K / N2)     # predicted refracted angle

print("=" * 58)
print("  Snell's Law via Gordon Metric -- Numerical Verification")
print("=" * 58)
print(f"  n1          = {N1:.4f}")
print(f"  n2          = {N2:.4f}")
print(f"  theta1      = {np.degrees(THETA0):.2f} deg  (incident)")
print(f"  theta2      = {np.degrees(THETA2):.2f} deg  (predicted by Snell)")
print(f"  K = n*sin   = {K:.8f}  (must stay constant)")
print()

# %% Initial conditions

X_START = -3.5      # well inside medium n1
n_start = n_profile(X_START, N1, N2, X_CENTER, WIDTH)
vx0     = np.sqrt(n_start**2 - P**2)   # null condition
state0  = [X_START, vx0]

# %% Integrate

LAM_SPAN = (0, 80)
LAM_EVAL = np.linspace(0, 80, 20_000)

sol = solve_ivp(
    geodesic_ode, LAM_SPAN, state0,
    args         = (P, N1, N2, X_CENTER, WIDTH),
    t_eval       = LAM_EVAL,
    method       = "RK45",
    rtol         = 1e-11,
    atol         = 1e-13,
    dense_output = False,
)

if not sol.success:
    raise RuntimeError("Integration failed: " + sol.message)

x_  = sol.y[0]
vx_ = sol.y[1]
vz_ = np.full_like(x_, -P)     # constant by Killing

# Reconstruct z(x) via trapezoidal integration of dz/dx = vz/vx
dz_dx_vals = vz_ / vx_
z_ = np.zeros_like(x_)
for i in range(1, len(x_)):
    z_[i] = z_[i-1] + 0.5 * (dz_dx_vals[i] + dz_dx_vals[i-1]) * (x_[i] - x_[i-1])

# %% Verify Snell invariant

n_path      = n_profile(x_, N1, N2, X_CENTER, WIDTH)
k_spatial   = np.sqrt(vx_**2 + vz_**2)   # = n(x)  from null condition
sin_theta   = np.abs(vz_) / k_spatial     # = P / n(x)
n_sin_theta = n_path * sin_theta           # must equal K everywhere

max_err = np.max(np.abs(n_sin_theta - K))
rel_err = max_err / K

print(f"  Verification of n(x)*sin(theta(x)) = K:")
print(f"  max |n*sin(theta) - K| = {max_err:.3e}")
print(f"  relative error         = {rel_err:.3e}")
print()

mask1 = x_ < -2.5
mask2 = x_ >  2.5
t1 = np.degrees(np.arcsin(np.mean(sin_theta[mask1])))
t2 = np.degrees(np.arcsin(np.mean(sin_theta[mask2])))
print(f"  theta1 (numerical) = {t1:.3f} deg   (expected {np.degrees(THETA0):.3f})")
print(f"  theta2 (numerical) = {t2:.3f} deg   (expected {np.degrees(THETA2):.3f})")
print(f"  n1*sin(theta1)     = {N1*np.sin(np.radians(t1)):.6f}")
print(f"  n2*sin(theta2)     = {N2*np.sin(np.radians(t2)):.6f}")
print("=" * 58)

# %% Figures

fig, axes = plt.subplots(1, 3, figsize=(15, 5))
fig.suptitle(
    "Snell's Law as a Noether Invariant of the Gordon Optical Spacetime\n"
    r"$ds^2 = (c^2/n^2)\,dt^2 - dx^2 - dz^2$"
    r"   $\Rightarrow$   "
    r"$n(x)\sin\theta = P\,c/E = \mathrm{const}$",
    fontsize=12, y=1.02
)

# Fig 1: n(x) profile
ax = axes[0]
x_plot = np.linspace(-4, 4, 800)
ax.plot(x_plot, n_profile(x_plot, N1, N2, X_CENTER, WIDTH),
        color="steelblue", linewidth=2.5, label=r"$n(x)$")
ax.axhline(N1, color="gray", linestyle="--", alpha=0.6, label=rf"$n_1={N1}$")
ax.axhline(N2, color="gray", linestyle=":",  alpha=0.6, label=rf"$n_2={N2}$")
ax.axvline(0,  color="black", linestyle="-", alpha=0.25, linewidth=0.8)
ax.fill_betweenx([0.95, 1.6], -0.8, 0.8, alpha=0.07, color="orange",
                 label="Transition")
ax.set_xlabel(r"$x$")
ax.set_ylabel(r"$n(x)$")
ax.set_title("Fig. 1 — Refractive index profile")
ax.legend(loc="upper left", fontsize=10)
ax.set_xlim(-4, 4); ax.set_ylim(0.95, 1.6)
ax.grid(True, alpha=0.3)

# Fig 2: Ray trajectory
ax = axes[1]
ax.plot(z_, x_, color="darkorange", linewidth=2.2,
        label="Null geodesic (Gordon metric)")
ax.axhline(0, color="black", linestyle="--", alpha=0.4,
           label="Interface ($x=0$)")
ax.annotate(rf"$\theta_1={np.degrees(THETA0):.0f}°$",
            xy=(z_[mask1][-1], x_[mask1][-1]),
            xytext=(z_[mask1][-1]-0.8, x_[mask1][-1]+0.4),
            arrowprops=dict(arrowstyle="->", color="gray"),
            fontsize=10, color="gray")
ax.annotate(rf"$\theta_2={np.degrees(THETA2):.1f}°$",
            xy=(z_[mask2][10], x_[mask2][10]),
            xytext=(z_[mask2][10]+0.5, x_[mask2][10]-0.5),
            arrowprops=dict(arrowstyle="->", color="gray"),
            fontsize=10, color="gray")
ax.set_xlabel(r"$z$ (propagation direction)")
ax.set_ylabel(r"$x$ (transverse direction)")
ax.set_title("Fig. 2 — Ray trajectory (null geodesic)")
ax.legend(loc="upper left", fontsize=10)
ax.grid(True, alpha=0.3)

# Fig 3: Snell invariant
ax = axes[2]
ax.plot(x_, n_sin_theta, color="seagreen", linewidth=2.0, alpha=0.85,
        label=r"$n(x)\sin\theta(x)$ [numerical]")
ax.axhline(K, color="crimson", linestyle="--", linewidth=2.0,
           label=rf"$K={K:.5f}$ [exact]")
ax.axhline(N2*np.sin(THETA2), color="navy", linestyle=":", linewidth=1.5,
           alpha=0.7, label=rf"$n_2\sin\theta_2={N2*np.sin(THETA2):.5f}$")
ax.set_xlabel(r"$x$")
ax.set_ylabel(r"$n(x)\sin\theta(x)$")
ax.set_title("Fig. 3 — Snell invariant\n"
             r"(Noether charge of $\partial_z$ Killing vector)")
ax.legend(loc="center right", fontsize=10)
ax.set_ylim([K*0.94, K*1.06])
ax.grid(True, alpha=0.3)
margin = 0.08*(x_.max()-x_.min())
ax.set_xlim(x_.min()-margin, x_.max()+margin)

# Residual inset
ax_ins = ax.inset_axes([0.05, 0.05, 0.45, 0.30])
ax_ins.plot(x_, (n_sin_theta-K)/K * 1e10, color="seagreen", linewidth=1.0)
ax_ins.axhline(0, color="gray", linewidth=0.8)
ax_ins.set_xlabel(r"$x$", fontsize=8)
ax_ins.set_ylabel(r"resid. ($\times10^{-10}$)", fontsize=8)
ax_ins.tick_params(labelsize=7)
ax_ins.set_title("Relative residual", fontsize=8)
ax_ins.grid(True, alpha=0.2)

plt.tight_layout()
plt.savefig("snell_gordon_noether_verification.pdf", bbox_inches="tight")
plt.savefig("snell_gordon_noether_verification.png", dpi=150, bbox_inches="tight")
plt.show()
print("Figures saved: snell_gordon_noether_verification.pdf  /  .png")
