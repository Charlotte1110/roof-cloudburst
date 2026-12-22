"""Roof cross-sections, from the ridge (x = 0) down to the eave tip (x = run)."""
from dataclasses import dataclass

import numpy as np


@dataclass
class Profile:
    """A roof cross-section sampled along the horizontal coordinate x (m).

    theta is the downward slope angle (radians) at each point.
    """
    name: str
    x: np.ndarray
    y: np.ndarray
    theta: np.ndarray

    def __post_init__(self):
        # The problem rules out concave spots that hold water, so the roof must
        # slope downward everywhere below the ridge, including at the eave tip.
        if np.any(self.theta[1:] <= 0):
            raise ValueError(f"{self.name}: roof must slope downward everywhere below the ridge")

    @property
    def s(self):
        """Distance measured along the roof surface from the ridge (m)."""
        return np.concatenate([[0.0], np.cumsum(np.hypot(np.diff(self.x), np.diff(self.y)))])

    @property
    def tip_angle_deg(self):
        return np.degrees(self.theta[-1])


def _from_angles(name, x, theta, ridge_height):
    # Integrate the slope to get heights: dy/dx = -tan(theta)
    dy = -np.tan(0.5 * (theta[1:] + theta[:-1])) * np.diff(x)
    y = ridge_height + np.concatenate([[0.0], np.cumsum(dy)])
    return Profile(name, x, y, theta)


def straight(angle_deg, run=5.0, ridge_height=0.0, n=400, name=None):
    """A flat roof plane at a constant angle."""
    x = np.linspace(0.0, run, n)
    theta = np.full(n, np.radians(angle_deg))
    return _from_angles(name or f"Straight {angle_deg:g}°", x, theta, ridge_height)


def broken(upper_deg, lower_deg, break_fraction=0.5, run=5.0, ridge_height=0.0, n=400, name=None):
    """A steeper upper slope that breaks to a shallower lower slope."""
    x = np.linspace(0.0, run, n)
    theta = np.where(x < break_fraction * run, np.radians(upper_deg), np.radians(lower_deg))
    return _from_angles(name or f"Broken {upper_deg:g}°/{lower_deg:g}°", x, theta, ridge_height)


def concave(top_deg, tip_deg, run=5.0, ridge_height=0.0, power=1.0, n=400, name=None):
    """A curved roof that is steep near the ridge and flattens toward the eave.

    The slope angle changes smoothly from top_deg at the ridge to tip_deg at
    the eave, like the curved profiles of traditional Chinese halls. A small
    tip_deg gives an upturned-looking eave.
    """
    x = np.linspace(0.0, run, n)
    theta = np.radians(top_deg + (tip_deg - top_deg) * (x / run) ** power)
    return _from_angles(name or f"Concave {top_deg:g}°→{tip_deg:g}°", x, theta, ridge_height)


def horseback(angle_deg, ridge_fraction=0.15, run=5.0, ridge_height=0.0, n=400, name=None):
    """A rounded "horseback" ridge that curves into a straight slope."""
    x = np.linspace(0.0, run, n)
    ridge_end = ridge_fraction * run
    ramp = np.clip(x / ridge_end, 0.0, 1.0)
    theta = np.radians(angle_deg) * np.sin(0.5 * np.pi * ramp)
    return _from_angles(name or f"Horseback {angle_deg:g}°", x, theta, ridge_height)


def paper_profiles(run=5.0):
    """Cross-sections standing in for the four roofs compared in our IMMC paper."""
    return [
        straight(30, run, name="Courtyard house (straight 30°)"),
        concave(37, 10, run, name="Glazed pavilion (37°→10° upturned)"),
        horseback(30, run=run, name="Horseback ridge (30°)"),
        broken(30, 15, run=run, name="Chiwei hall (30°/15° broken)"),
    ]
