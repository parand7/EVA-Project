# Thermal model of a two-zone building (EVA project)

[![Binder](https://mybinder.org/badge_logo.svg)](https://mybinder.org/v2/gh/parand7/eva/HEAD)

**Team:** _add the names of the team members here_

Dynamic thermal model of a two-zone building, made with the method of
[Dynamic Models for Building Energy Management](https://github.com/cghiaus/dm4bem):
thermal circuit → differential algebraic equations → state-space representation → simulation.
The weather data are the typical meteorological year of Zurich-Fluntern (TMYx 2011-2025, climate.onebuilding.org).

![Plan of the two-zone building](figures/building_plan.svg)

## Notebooks

| Notebook | Content | Assignment |
|---|---|---|
| [01_model.ipynb](01_model.ipynb) | building, hypotheses, thermal circuit, matrices A, G, C, b, f, y | 1. Model |
| [02_steady_state.ipynb](02_steady_state.ipynb) | steady state of the DAE system and of the state-space model, check with UA | 2. Steady state |
| [03_step_response.ipynb](03_step_response.ipynb) | eigenvalues, time step, settling time, Euler explicit and implicit | 3. Step response |
| [04_weather_simulation.ipynb](04_weather_simulation.ipynb) | Zurich winter and summer weeks, P-controller and dead-band controller | 4. Response to weather |

## Files

- `model.py` – geometry, materials and thermal circuit (`build_TC`) used by all notebooks.
- `dm4bem.py` – functions of the course (state-space, weather data, solar radiation).
- `weather_data/` – EPW weather file of Zurich-Fluntern.
- `figures/` – plan, thermal circuit and result figures.
- `environment.yml` – packages needed to run the notebooks (also on MyBinder).

Run the notebooks in order on [MyBinder](https://mybinder.org/v2/gh/parand7/eva/HEAD) or locally with
`conda env create -f environment.yml`.
