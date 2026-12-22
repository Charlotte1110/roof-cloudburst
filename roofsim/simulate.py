"""How far water is thrown from the eave, and where it lands."""
from dataclasses import dataclass, field

import numpy as np

from .film import launch_velocity
from .physics import trajectory


@dataclass
class Scenario:
    rain_mm_per_h: float = 100.0      # a cloudburst; China's warning threshold is 50 mm/h
    eave_height: float = 3.5          # height of the eave tip above the ground (m)
    regime: str = "laminar"           # "laminar" (glazed tiles) or "manning" (rough tiles)
    channel_factor: float = 2.0       # flow concentration in tile channels
    manning_n: float = 0.013
    drop_d_mm: tuple = (2.0, 6.0)     # range of drop sizes when the sheet breaks up
    wind_sigma: float = 0.3           # light air movement (m/s), since there is no major wind
    n_samples: int = 400
    seed: int = 0
    film_kwargs: dict = field(init=False)

    def __post_init__(self):
        self.film_kwargs = dict(rain_mm_per_h=self.rain_mm_per_h, regime=self.regime,
                                channel_factor=self.channel_factor, manning_n=self.manning_n)


def throw_distance(profile, scenario, d_mm=4.0, wind_x=0.0, launch=None):
    """Horizontal distance (m) from the eave tip to where the water lands."""
    speed, angle = launch if launch is not None else launch_velocity(profile, **scenario.film_kwargs)
    _, x, _ = trajectory(0.0, scenario.eave_height, speed * np.cos(angle), -speed * np.sin(angle),
                         d_mm, wind_x=wind_x)
    return x[-1]


def throw_samples(profile, scenario):
    """Monte Carlo throw distances over breakup drop sizes and light air movement."""
    rng = np.random.default_rng(scenario.seed)
    launch = launch_velocity(profile, **scenario.film_kwargs)
    sizes = rng.uniform(*scenario.drop_d_mm, scenario.n_samples)
    winds = rng.normal(0.0, scenario.wind_sigma, scenario.n_samples)
    return np.array([throw_distance(profile, scenario, d, w, launch) for d, w in zip(sizes, winds)])
