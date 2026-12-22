"""Falling water drops: measured terminal velocities and quadratic air drag."""
import numpy as np
from scipy.integrate import solve_ivp

G = 9.81            # gravitational acceleration, m/s^2
NU_WATER = 1.0e-6   # kinematic viscosity of water at about 20 C, m^2/s


def terminal_velocity(d_mm):
    """Terminal fall speed (m/s) of a raindrop with diameter d_mm (mm).

    Uses the Atlas et al. (1973) fit to Gunn and Kinzer's (1949) measurements,
    v = 9.65 - 10.3 exp(-0.6 D), which holds for drops of about 0.6 to 5.8 mm.
    """
    d = np.clip(d_mm, 0.6, 5.8)
    return 9.65 - 10.3 * np.exp(-0.6 * d)


def drag_constant(d_mm):
    """Quadratic drag constant k (1/m), so the drag acceleration is -k |v| v.

    Choosing k = g / v_t^2 makes a falling drop reach its measured terminal
    velocity v_t. At raindrop sizes, drag grows with the square of speed;
    linear (Stokes) drag only applies to droplets far smaller than raindrops.
    """
    return G / terminal_velocity(d_mm) ** 2


def trajectory(x0, y0, vx0, vy0, d_mm, wind_x=0.0, drag=True, max_time=20.0):
    """Fly a drop from (x0, y0) with velocity (vx0, vy0) until it hits y = 0.

    wind_x is a steady horizontal air velocity (m/s). Returns (t, x, y) arrays,
    ending at the landing point.
    """
    k = drag_constant(d_mm) if drag else 0.0

    def rhs(t, state):
        x, y, vx, vy = state
        rel_x, rel_y = vx - wind_x, vy          # velocity relative to the air
        speed = np.hypot(rel_x, rel_y)
        return [vx, vy, -k * speed * rel_x, -G - k * speed * rel_y]

    def hit_ground(t, state):
        return state[1]
    hit_ground.terminal = True
    hit_ground.direction = -1

    sol = solve_ivp(rhs, (0.0, max_time), [x0, y0, vx0, vy0], events=hit_ground,
                    rtol=1e-8, atol=1e-10, dense_output=True)
    if sol.status != 1:
        raise RuntimeError("drop did not reach the ground within max_time")
    t_land = sol.t_events[0][0]
    t = np.linspace(0.0, t_land, 200)
    x, y, _, _ = sol.sol(t)
    y[-1] = 0.0
    return t, x, y
