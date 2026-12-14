# Thermal model of a two-zone building (EVA project)

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/parand7/eva/HEAD)

**Author:** _your name_ (individual project)

Dynamic thermal model of a two-zone building, made with the method of
[Dynamic Models for Building Energy Management](https://github.com/cghiaus/dm4bem):
thermal circuit → differential algebraic equations → state-space representation → simulation.
The weather data are the typical meteorological year of Zurich-Fluntern (TMYx 2011-2025, climate.onebuilding.org).

![Plan of the two-zone building](figures/building_plan.svg)

## Notebook

All the work is in one notebook, [two_zone_building.ipynb](two_zone_building.ipynb):

| Part | Content | Assignment |
|---|---|---|
| 1 | building, hypotheses, thermal circuit, matrices A, G, C, b, f, y | 1. Model |
| 2 | steady state of the DAE system and of the state-space model, check with UA | 2. Steady state |
| 3 | eigenvalues, time step, settling time, Euler explicit and implicit | 3. Step response |
| 4 | Zurich winter and summer weeks, P-controller and dead-band controller | 4. Response to weather |

## Files

- `model.py` – geometry, materials and thermal circuit (`build_TC`) used by the notebook.
- `dm4bem.py` – functions of the course (state-space, weather data, solar radiation).
- `weather_data/` – EPW weather file of Zurich-Fluntern.
- `figures/` – plan, thermal circuit and result figures.
- `environment.yml` – packages needed to run the notebooks (also on MyBinder).

Run the notebook (Kernel → Restart Kernel and Run All Cells) on [MyBinder](https://mybinder.org/v2/gh/parand7/eva/HEAD) or locally with
`conda env create -f environment.yml`.
