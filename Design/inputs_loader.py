"""Load the input parameters from the CSV files in Engine-parameters/.

Parameters shared between design and off-design live directly in
Engine-parameters/, design-only parameters in Engine-parameters/design/.
Each CSV has the columns: parameter, value, description.
Lines starting with '#' are treated as comments.
"""

from pathlib import Path
from types import SimpleNamespace

import pandas as pd

INPUTS_DIR = Path(__file__).resolve().parent.parent / 'Engine-parameters'

# Explicit lists: Engine-parameters/ also contains output CSVs (design_areas.csv,
# design_point.csv) that must not be read as inputs.
COMMON_FILES = [
    'gas_properties.csv',
    'efficiencies.csv',
    'fuel_properties.csv',
]
DESIGN_FILES = [
    'design/flight_conditions.csv',
    'design/mach_numbers.csv',
    'design/efficiencies.csv',
    'design/cycle_parameters.csv',
    'design/thrust_parameters.csv',
]


def _convert(value):
    """Convert a CSV value to bool, int, float or str."""
    if isinstance(value, str):
        text = value.strip()
        if text.lower() in ('true', 'false'):
            return text.lower() == 'true'
        try:
            return int(text)
        except ValueError:
            pass
        try:
            return float(text)
        except ValueError:
            return text
    # pandas parses mixed numeric columns as floats: restore integer values
    if isinstance(value, float) and value.is_integer():
        return int(value)
    return value


def _load_files(filenames):
    parameters = {}
    for filename in filenames:
        csv_path = INPUTS_DIR / filename
        df = pd.read_csv(csv_path, comment='#')
        for row in df.itertuples(index=False):
            name = str(row.parameter).strip()
            if pd.isna(row.value):
                raise ValueError(f'Missing value for parameter "{name}" in {filename}')
            if name in parameters:
                raise ValueError(f'Duplicate parameter "{name}" in {filename}')
            parameters[name] = _convert(row.value)
    return parameters


def load_common_inputs():
    """Parameters shared between the design and off-design scripts."""
    return SimpleNamespace(**_load_files(COMMON_FILES))


def load_design_inputs():
    """Common parameters plus the design-only ones, as a namespace."""
    return SimpleNamespace(**_load_files(COMMON_FILES + DESIGN_FILES))
