import numpy as np
import pytest
from scipy.integrate import dblquad

from roofsim.physics import G, terminal_velocity, trajectory


def test_terminal_velocity_matches_measurements():
    # Gunn and Kinzer (1949) measured about 6.5 m/s for a 2 mm drop and about 9 m/s for 5 mm
    assert terminal_velocity(2.0) == pytest.approx(6.55, abs=0.1)
    assert terminal_velocity(5.0) == pytest.approx(9.1, abs=0.15)


def test_drop_falling_from_rest_reaches_terminal_velocity():
    t, x, y = trajectory(0.0, 50.0, 0.0, 0.0, d_mm=2.0)
    fall_speed = -np.gradient(y, t)[-5]
    assert fall_speed == pytest.approx(terminal_velocity(2.0), rel=0.01)


def test_without_drag_matches_projectile_formula():
    h, vx, vy = 3.0, 1.5, -0.5
    _, x, _ = trajectory(0.0, h, vx, vy, d_mm=4.0, drag=False)
    t_land = (vy + np.sqrt(vy**2 + 2 * G * h)) / G
    assert x[-1] == pytest.approx(vx * t_land, rel=1e-6)


def test_drag_shortens_horizontal_throw():
    _, x_drag, _ = trajectory(0.0, 3.0, 2.0, 0.0, d_mm=3.0)
    _, x_free, _ = trajectory(0.0, 3.0, 2.0, 0.0, d_mm=3.0, drag=False)
    assert x_drag[-1] < x_free[-1]


def test_surface_tension_gives_no_net_force_on_a_drop():
    # The Young-Laplace pressure 2*gamma/r acts evenly over the whole drop, so its
    # vertical components cancel. Integrating over only the top half (as our
    # competition paper did) gives a spurious net force.
    r, gamma = 1e-3, 0.072
    p = 2 * gamma / r

    def vertical(phi, theta):
        return p * np.cos(phi) * r**2 * np.sin(phi)

    full, _ = dblquad(vertical, 0, 2 * np.pi, 0, np.pi)
    top_half, _ = dblquad(vertical, 0, 2 * np.pi, 0, np.pi / 2)
    assert abs(full) < 1e-12
    assert top_half == pytest.approx(2 * np.pi * r * gamma)
