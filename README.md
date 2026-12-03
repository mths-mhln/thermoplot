# Thermoplot

Thermoplot is a Python package that automatically produces T-s and p-h diagram figure objects, populated with the thermodynamic information deemed relevant by the user: the saturation dome, the critical point and critical isoline, and isolines of vapour quality, pressure and enthalpy (T-s) or temperature and entropy (p-h). Since the output is a standard matplotlib figure object, it can be customised afterwards, allowing processes of interest to be overlaid on the generated background. The figure below shows a conceptual heat pump cycle of R1234ze(E), whose background T-s diagram was automatically generated and centred around the cycle using thermoplot.

![Conceptual heat pump cycle of R1234ze(E) on a T-s diagram generated with Thermoplot](examples/heat_pump_cycle.png)

## Dependencies

- Python 3.12 or newer
- CoolProp, matplotlib and numpy. The exact versions are recorded in `uv.lock`.
- NIST REFPROP. All thermodynamic properties are extracted from REFPROP through CoolProp, hence a REFPROP licence and installation are necessary.
- A LaTeX installation, only if `latex_formatting = True`.

## How to run

Thermoplot is set up with [uv](https://docs.astral.sh/uv/), which is installed once per system with `pip install uv`, or with the standalone installer from the [uv installation guide](https://docs.astral.sh/uv/getting-started/installation/). Clone the repository and create the virtual environment `.venv`, with the dependency versions recorded in `uv.lock` and thermoplot in editable mode:

```bash
git clone https://github.com/mths-mhln/thermoplot.git
cd thermoplot
uv sync
```

Activate the virtual environment once per terminal session, after which scripts are run with `python` as usual:

```bash
.venv\Scripts\activate          # Windows (PowerShell or cmd)
source .venv/Scripts/activate   # Windows (Git Bash)
source .venv/bin/activate       # macOS and Linux
python main.py
```

If PowerShell refuses to run the activation script, allow local scripts once with `Set-ExecutionPolicy -Scope CurrentUser RemoteSigned`.

`main.py` plots the T-s diagram of CO2 specified in `config/CO2.ini`. `examples/main.py` plots T-s and p-h diagrams of CO2 and R1234ze(E) (config files in `examples/config/`), with overwritten settings and with a line drawn on top, and is run from the `examples` folder.

## Using thermoplot in another project

Thermoplot is a regular Python package, hence it does not have to be copied into another project. Install it in the virtual environment of that project instead:

```bash
uv add "thermoplot @ git+https://github.com/mths-mhln/thermoplot"   # pinned to the current commit in uv.lock
uv add --editable path/to/thermoplot                                # local clone, while developing both projects
pip install git+https://github.com/mths-mhln/thermoplot             # without uv
```

With `uv`, the installed version is pinned in `uv.lock`, and `uv lock --upgrade-package thermoplot` updates it to the latest commit. The package exports `thermoplot`, `thermoplot_cached`, `configure_matplotlib` and `Config`. Pass a config file to `thermoplot`, which returns a matplotlib figure:

```python
import matplotlib.pyplot as plt
from thermoplot import thermoplot

fig = thermoplot(thermoplot_config_file_path="config/CO2.ini")
ax = fig.get_axes()[0]  # plot processes of interest on this axis, in SI units
plt.show()
```

Settings can be overwritten without adapting the config file, e.g. `thermoplot("config/CO2.ini", {"T_range": [250, 320]})`. `thermoplot_cached` takes the same arguments and stores the figure on disk (in the folder `thermoplot_cache` in the temporary directory of the system), such that a repeated call with the same config file and settings returns it without recomputing the isolines. Any change to the config file or to the thermoplot source code invalidates the stored figure.

## Input overview

The config file is an `.ini` file with a single section `[THERMOPLOT SETTINGS]`, see `config/CO2.ini`. All settings below must be specified, except the numbers of isolines, which are optional.

| Setting | Values | Description |
| --- | --- | --- |
| `diagram_type` | `TS` or `PH` | T-s or p-h diagram |
| `fluid_name` | e.g. `CO2`, `R1234ze(E)` | fluid name following the CoolProp naming convention |
| `S_range`, `T_range` | `[min, max]` | entropy [J/kg/K] and temperature [K] limits, for `TS` only |
| `P_range`, `H_range` | `[min, max]` | pressure [Pa] and enthalpy [J/kg] limits, for `PH` only |
| `show_isolines` | `True` or `False` | show the isolines |
| `show_critical_point` | `True` or `False` | not yet used, the critical point is always shown |
| `show_critical_isoline` | `True` or `False` | not yet used, the critical isoline is always shown |
| `show_spinodal` | `True` or `False` | show the liquid and vapour spinodals (dashed), and shade the metastable zones: superheated liquid (light blue) and supersaturated vapour (light red). These are labelled, so a legend can be added with `ax.legend()` |
| `n_pts` | integer, e.g. `400` | number of points per isoline |
| `n_quality_isolines` | integer, default `10` | number of vapour quality isolines, optional |
| `n_isobars`, `n_isenthalps` | integer, default `12` and `18` | number of isobars and isenthalps, optional and for `TS` only |
| `n_isotherms`, `n_isentropes` | integer, default `18` and `12` | number of isotherms and isentropes, optional and for `PH` only |
| `latex_formatting` | `True` or `False` | apply LaTeX formatting to the figure, which makes plot interaction slower |

## Future improvements

`future_improvements/isoline_label_placement/` contains an improved placement of the isoline labels, with more robust isolines and round iso-values. It is not yet part of the package, see the README in that folder.
