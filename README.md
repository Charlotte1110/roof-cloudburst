# The Roof in a Cloudburst

How far does a traditional Chinese roof throw rainwater away from the building? This project simulates rain running off different roof profiles in an extreme downpour, and finds that the answer depends almost entirely on one thing: the slope angle at the very tip of the eave.

This started as our team's solution to **Problem B of IMMC 2024 (Greater China, Autumn)**, the International Mathematical Modeling Challenge. The competition code was lost, so I rebuilt the simulation from scratch afterward and fixed two physics errors in our original model (see [What changed from the competition paper](#what-changed-from-the-competition-paper)).

<p align="center">
  <img src="figures/roof_comparison.png" alt="Roof cross-sections and the throw distance for each roof" width="95%">
</p>

## Findings

1. **The eave-tip angle decides the throw distance.** In heavy rain, water flows down a roof as a thin, continuous sheet. The sheet's speed adjusts to the local slope within a few centimeters, so the shape of the upper roof is quickly "forgotten." Only the angle at the edge sets how fast and in what direction the water leaves.
2. **The best tip angle is about 30°.** A steeper tip launches water faster but aims it downward. A flatter tip aims it outward but slows the sheet down. The two effects balance at about 28–29°, for both smooth and rough tiles.
3. **Upturned eaves don't throw water further.** The architectural legend in the problem says upturned eaves send rainwater far from the building. In this model, flattening the tip to 10° cuts the throw by nearly 20% compared with a 30° tip. The real protection from traditional roofs more likely comes from their deep overhangs, which the curved profile makes possible without blocking light.
4. **The ranking holds across rain intensities.** Heavier rain makes the sheet thicker and faster, so all roofs throw water further, but the order of the roofs stays the same from 20 to 200 mm/h.

<p align="center">
  <img src="figures/tip_angle.png" alt="Throw distance against eave-tip angle, peaking near 30 degrees" width="48%">
  &nbsp;
  <img src="figures/film_momentum.png" alt="Film speed down a roof with a slope break, showing fast relaxation to equilibrium" width="48%">
</p>

### Throw distance from the eave tip (100 mm/h, 3.5 m eave height)

| Roof | Tip angle | Smooth tiles | Rough tiles |
|---|---|---|---|
| Courtyard house (straight 30°) | 30° | 0.32 ± 0.05 m | 0.27 ± 0.04 m |
| Glazed pavilion (37°→10° upturned) | 10° | 0.27 ± 0.04 m | 0.23 ± 0.04 m |
| Horseback ridge (30°) | 30° | 0.32 ± 0.05 m | 0.27 ± 0.04 m |
| Chiwei hall (30°/15° broken) | 15° | 0.29 ± 0.05 m | 0.25 ± 0.04 m |

The cross-sections stand in for the four roofs our paper compared, based on its descriptions (for example, the glazed pavilion's 37° tiles). Values are mean ± standard deviation over 400 simulated drops with different sizes and light air movement. Full results, including the rain-intensity sensitivity analysis, are in [`results.md`](results.md).

<p align="center">
  <img src="figures/landing_maps.png" alt="Plan view of where rainwater lands around gable, hip, and shed roofs" width="95%">
</p>

## The model

### 1. Rain becomes a sheet of water on the roof

Rain falls vertically, so at a point a horizontal distance $x$ from the ridge, the flow per unit width of roof is the rain rate $r$ times $x$:

$$q(x) = c\, r\, x$$

where $c$ accounts for tile channels concentrating the flow (default $c = 2$). The sheet's depth-averaged momentum along the roof follows

$$\frac{d(qu)}{ds} = g h \sin\theta - \frac{\tau}{\rho}, \qquad h = \frac{q}{u}$$

where $u$ is the sheet's speed, $h$ its thickness, $\theta$ the local slope, and $\tau/\rho$ the friction from the tiles. Two friction laws cover the range of real roofs:

- **Smooth glazed tiles (laminar film):** $\tau/\rho = 3\nu u / h$. In equilibrium this gives the classic Nusselt film, $u = \left(g q^2 \sin\theta / 3\nu\right)^{1/3}$.
- **Rough tiles (Manning friction):** $\tau/\rho = g n^2 u^2 / h^{1/3}$, with roughness $n = 0.013$.

At 100 mm/h, the sheet's Reynolds number $q/\nu$ is about 280, between the laminar and turbulent regimes, so the results are reported for both.

### 2. Water leaves the eave and falls

Water leaves the eave tip moving along the roof's tangent at the sheet's speed, breaks into drops 2–6 mm across, and falls with quadratic air drag:

$$\frac{d\mathbf{v}}{dt} = -g\,\hat{\mathbf{y}} - k\,|\mathbf{v} - \mathbf{w}|\,(\mathbf{v} - \mathbf{w}), \qquad k = \frac{g}{v_t^2}$$

where $\mathbf{w}$ is the air velocity and $v_t$ is the drop's measured terminal velocity, from the Atlas et al. (1973) fit to Gunn and Kinzer's (1949) data:

$$v_t = 9.65 - 10.3\, e^{-0.6 D} \quad \text{(m/s, with } D \text{ in mm)}$$

A Monte Carlo simulation over drop sizes and light air movement (σ = 0.3 m/s, since the problem specifies no major wind) gives the spread of landing points.

### 3. Model B: weighing other factors with AHP

The second task asks why simpler roofs were preferred in some regions. Our paper scored each roof on shape (drainage), material (cost and insulation), and cultural factors, weighted by the Analytic Hierarchy Process for four climate types. [`roofsim/ahp.py`](roofsim/ahp.py) computes these weights and their consistency ratios:

| Climate | Shape | Material | Culture | Consistency ratio |
|---|---|---|---|---|
| Dry (<400 mm/yr), subtropical | 0.163 | 0.540 | 0.297 | 0.008 |
| Dry (<400 mm/yr), temperate or tropical | 0.128 | 0.595 | 0.276 | 0.005 |
| Wet (>400 mm/yr), subtropical | 0.648 | 0.230 | 0.122 | 0.003 |
| Wet (>400 mm/yr), temperate or tropical | 0.400 | 0.400 | 0.200 | 0.000 |

## What changed from the competition paper

| | Competition paper (2023) | This rebuild |
|---|---|---|
| Water on the roof | Individual drops sliding down with friction | A continuous sheet of water, which is how roofs drain in a downpour |
| Air drag | Linear (Stokes) drag, which only applies to tiny droplets | Quadratic drag calibrated to measured raindrop fall speeds |
| Surface tension | Treated as a downward force on each drop | No net force: the pressure acts evenly over the drop and cancels (checked in [`tests/test_physics.py`](tests/test_physics.py)) |
| AHP weights | Two cases didn't add up to 1, and one equation had a typo | Normalized eigenvector weights |

With the paper's linear drag coefficient, a raindrop 2 mm across would fall at about 127 m/s, while real drops that size fall at about 6.5 m/s. Even so, the rebuild reaches the same conclusion as our paper: the courtyard-house roof performs best of the four. The difference is that the rebuild explains why (its 30° eave tip is close to optimal).

## Running it

```bash
git clone https://github.com/YOUR-USERNAME/roof-cloudburst.git
cd roof-cloudburst
pip install -r requirements.txt
python run_experiments.py    # regenerates figures/ and results.md (takes about 20 seconds)
python -m pytest             # runs the test suite
```

The tests check the code against known physics: drops reach their measured terminal velocity, the no-drag case matches the projectile formula, the film matches the Nusselt and Manning solutions, and water is conserved down the roof.

## Project structure

```
roofsim/
├── physics.py     # terminal velocities and drop trajectories with drag
├── profiles.py    # roof cross-sections (straight, broken, concave, horseback)
├── film.py        # the sheet of water flowing down the roof
├── simulate.py    # throw distances and Monte Carlo landing points
└── ahp.py         # Model B weights
tests/             # pytest suite
run_experiments.py # produces every figure and results.md
```

## Team and my role

IMMC is a team competition, and the original paper was written by our team of 4 students. I was the team leader and the modeler, responsible for most parts of model A and model B, as well as the code.

<!-- Describe your part of the competition work, e.g. which models or sections you led. -->

## Limitations

- **Splashing and rebounds are not modeled.** Drops hitting the roof near the eave can splash outward, which would add a spread of small, short-range droplets.
- **Water may cling to the edge.** At low speeds, water can wrap around an eave edge instead of leaving cleanly (the "teapot effect"). Traditional drip tiles (滴水瓦), with their pointed lips, help it detach. The model assumes clean detachment.
- **The roof is a 2D cross-section.** Upturned corners (翼角) and flow along hips and valleys in plan view are not included, and tile channels are represented by a single concentration factor.
- **Overhang is a fixed input.** In practice, the eave overhang protects walls more than the throw distance does. A natural next step is modeling how far each roof style can extend its overhang.

## References

- Atlas, D., Srivastava, R. C., & Sekhon, R. S. (1973). Doppler radar characteristics of precipitation at vertical incidence. *Reviews of Geophysics*, 11(1), 1–35.
- Gunn, R., & Kinzer, G. D. (1949). The terminal velocity of fall for water droplets in stagnant air. *Journal of Meteorology*, 6(4), 243–248.
- Saaty, T. L. (1980). *The Analytic Hierarchy Process*. McGraw-Hill.
- IMMC 2024 Problem B, "The Roof in Cloudburst." International Mathematical Modeling Challenge.
