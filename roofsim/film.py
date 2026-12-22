"""Thin-film flow of rainwater down a roof.

In a cloudburst, rain landing on a roof joins a continuous sheet of water that
flows toward the eave, so the speed of water leaving the eave is set by this
film rather than by individual drops sliding down.

Rain falls vertically, so the flow per unit width at a point is the rain rate
times the horizontal distance x back up to the ridge: q = r * x. Two friction
laws are available:

  laminar  Smooth glazed tiles. Wall stress tau/rho = 3 nu u / h (Nusselt film).
  manning  Rough tiles. Manning friction with roughness coefficient n.
"""
import numpy as np
from scipy.integrate import solve_ivp

from .physics import G, NU_WATER


def rain_rate(mm_per_h):
    """Convert a rain intensity in mm/h to m/s."""
    return mm_per_h / 1000.0 / 3600.0


def equilibrium_velocity(q, theta, regime="laminar", manning_n=0.013):
    """Mean film speed (m/s) when gravity exactly balances wall friction."""
    sin_t = np.sin(theta)
    if regime == "laminar":
        return np.cbrt(G * q**2 * sin_t / (3.0 * NU_WATER))
    if regime == "manning":
        h = (manning_n * q / np.sqrt(sin_t)) ** 0.6
        return q / h
    raise ValueError(f"unknown regime {regime!r}")


def _friction(u, h, regime, manning_n):
    """Wall stress divided by water density (m^2/s^2)."""
    if regime == "laminar":
        return 3.0 * NU_WATER * u / h
    return G * manning_n**2 * u**2 / h ** (1.0 / 3.0)


def film_flow(profile, rain_mm_per_h=100.0, regime="laminar", channel_factor=2.0,
              manning_n=0.013, inertial=True):
    """Film speed u(s) and thickness h(s) along the roof.

    channel_factor accounts for traditional tiles gathering water into channels
    between rows, which concentrates the flow (2 means half the width carries
    all the water).

    With inertial=True, the depth-averaged momentum equation
        d(q u)/ds = g h sin(theta) - tau/rho
    is integrated down the roof, so water can carry momentum from a steep
    section onto a shallower one. With inertial=False, the film is assumed to
    be in local equilibrium everywhere.

    Returns (s, u, h).
    """
    r = rain_rate(rain_mm_per_h) * channel_factor
    s_all = profile.s

    def q_at(s):
        return r * np.interp(s, s_all, profile.x)

    def theta_at(s):
        return np.interp(s, s_all, profile.theta)

    # Start just below the ridge, where the film is in equilibrium.
    s0 = 1e-3 * s_all[-1]
    if not inertial:
        s = s_all[s_all >= s0]
        q = q_at(s)
        u = equilibrium_velocity(q, theta_at(s), regime, manning_n)
        return s, u, q / u

    theta0 = max(theta_at(s0), np.radians(1.0))
    u0 = equilibrium_velocity(q_at(s0), theta0, regime, manning_n)

    def rhs(s, state):
        m = state[0]              # momentum flux per unit width / density, q * u
        q = q_at(s)
        u = m / q
        h = q / u
        return [G * h * np.sin(theta_at(s)) - _friction(u, h, regime, manning_n)]

    sol = solve_ivp(rhs, (s0, s_all[-1]), [q_at(s0) * u0], method="LSODA",
                    t_eval=s_all[s_all >= s0], rtol=1e-8, atol=1e-14)
    s = sol.t
    q = q_at(s)
    u = sol.y[0] / q
    return s, u, q / u


def launch_velocity(profile, **film_kwargs):
    """Speed (m/s) and downward angle (radians) of water leaving the eave tip."""
    _, u, _ = film_flow(profile, **film_kwargs)
    return u[-1], profile.theta[-1]
