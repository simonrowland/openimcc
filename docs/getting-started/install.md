# Install

openimcc is a Python package. It is pre-release, so for now you install it
from a source checkout.

## Requirements

- Python >= 3.12.
- pip. It installs the core dependencies, NumPy and SciPy, for you.

## Install from a checkout

Clone the repository and install it in editable mode with the `[gas]` extra:

```bash
git clone https://github.com/simonrowland/openimcc
cd openimcc
python -m pip install -e ".[gas]"
# To run the empirical bench, also install:
python -m pip install -e ".[bench]"
```

The PyPI install becomes available at release. Until then, use the
commands above.

## Optional extras

- `[gas]` adds pandas, for vapour (gas-layer) calculations.
- `[bench]` adds PyYAML, for the `openimcc-bench` benchmark command.
- `[all]` installs both `[gas]` and `[bench]`.
- `[dev]` installs `[all]` plus the test tools.

The core install, with no extras, solves melt activities.

## Check that it works

Compute the silica activity of a basalt at 1800 K:

```python
from openimcc import evaluate

basalt = {
    "SiO2": 51.85068, "MgO": 4.78527, "FeO": 13.77307,
    "CaO": 9.02862, "Al2O3": 14.80572, "TiO2": 1.73824,
    "Na2O": 3.23108, "K2O": 0.78732,
}
melt = evaluate(basalt, 1800.0, basis_type="wt")
print(f"a(SiO2) = {melt.activity('SiO2'):.6g}")
```

Output:

```text
a(SiO2) = 0.315634
```

## Next steps

- [Usage](usage.md): the quickstart, the CLI and model profiles.
- [Gas layer](../guide/gas-layer.md): vapour channels, parent activities and
  their data sources.
- [Documentation index](../README.md): every guide and reference page.
