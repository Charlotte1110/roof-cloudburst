import numpy as np
import pytest

from roofsim import profiles
from roofsim.film import NU_WATER, equilibrium_velocity, film_flow, rain_rate
from roofsim.physics import G


def test_laminar_equilibrium_matches_nusselt_film():
    q, theta = 2e-4, np.radians(30)
    h = (3 * NU_WATER * q / (G * np.sin(theta))) ** (1 / 3)   # Nusselt film thickness
    assert equilibrium_velocity(q, theta, "laminar") == pytest.approx(q / h, rel=1e-9)


def test_manning_equilibrium_satisfies_manning_equation():
    q, theta, n = 2e-4, np.radians(30), 0.013
    u = equilibrium_velocity(q, theta, "manning", n)
    h = q / u
    assert u == pytest.approx(h ** (2 / 3) * np.sqrt(np.sin(theta)) / n, rel=1e-9)


@pytest.mark.parametrize("regime", ["laminar", "manning"])
def test_inertial_film_relaxes_to_equilibrium_on_a_straight_roof(regime):
    roof = profiles.straight(30, run=5.0)
    s, u, _ = film_flow(roof, rain_mm_per_h=100, regime=regime, inertial=True)
    _, u_eq, _ = film_flow(roof, rain_mm_per_h=100, regime=regime, inertial=False)
    assert u[-1] == pytest.approx(u_eq[-1], rel=0.01)


def test_flow_rate_at_eave_equals_rain_on_the_roof_plan():
    roof = profiles.concave(40, 10, run=4.0)
    _, u, h = film_flow(roof, rain_mm_per_h=120, channel_factor=1.0)
    assert u[-1] * h[-1] == pytest.approx(rain_rate(120) * 4.0, rel=1e-6)


def test_roof_cannot_slope_upward():
    with pytest.raises(ValueError):
        profiles.concave(30, -5)
