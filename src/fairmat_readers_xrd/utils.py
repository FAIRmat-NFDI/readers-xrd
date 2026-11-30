#
# Copyright The NOMAD Authors.
#
# This file is part of NOMAD. See https://nomad-lab.eu for further info.
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
import collections
from collections.abc import Sequence
from typing import TYPE_CHECKING, Any, cast

import numpy as np
import pint
from numpy.typing import ArrayLike

if TYPE_CHECKING:
    from structlog.stdlib import BoundLogger

ureg = pint.get_application_registry()
MAX_SUPPORTED_INTENSITY_DIMENSIONS = 2


def intensity_quantity(
    values: ArrayLike, unit: str | None = None, *, prefix: str | None = None
) -> pint.Quantity:
    """Decode counts or an explicit count rate without normalizing by time."""
    aliases = {
        'counts': 'count',
        'cts': 'count',
        'cps': 'count/s',
        'countspersecond': 'count/s',
        'countpersecond': 'count/s',
        'counts/s': 'count/s',
        'cts/s': 'count/s',
    }
    unit = aliases.get(str(unit).casefold().replace(' ', ''), unit)
    try:
        signal = np.asarray(values, dtype=float) * ureg(unit or 'dimensionless')
        if prefix and prefix.casefold() != 'none':
            signal *= ureg(prefix.lower() + 'count').to('count').magnitude
        if signal.is_compatible_with('dimensionless'):
            return signal.to('dimensionless')
        if signal.is_compatible_with('count/s'):
            return signal.to('count/s')
    except pint.errors.PintError as error:
        raise ValueError(f'Invalid XRD signal unit: {unit!r}.') from error
    raise ValueError(f'Unsupported XRD signal unit: {unit!r}.')


def to_pint_quantity(value: Any = None, unit: str = None) -> Any:
    """
    Attempts to generate a pint quantity.
    In case the value is a string, it is returned as is.
    If the value is a pint quantity, it is converted to the given unit.

    Args:
        value (Any): Value of the quantity.
        unit (str): Unit of the quantity.

    Returns:
        Any: Processed quantity with datatype depending on the value.
    """
    if isinstance(value, str) or value is None:
        return value
    if isinstance(value, ureg.Quantity):
        if unit is None:
            return value
        return value.to(unit)
    return value * ureg(unit)


def are_all_identical(
    arr_list: np.ndarray
    | Sequence[pint.Quantity]
    | Sequence[np.ndarray | complex | Sequence[complex]],
) -> bool:
    """
    Check if all the arrays in the list are identical. Also works if the arrays are
    pint.Quantity.

    Args:
        arr_list (list): A list of numpy arrays.

    Returns:
        bool: True if all the arrays are identical, False otherwise.
    """
    first_arr = arr_list[0]
    unit = getattr(first_arr, 'units', None)
    if isinstance(first_arr, ureg.Quantity):
        first_arr = first_arr.magnitude

    for arr in arr_list[1:]:
        arr_magnitude = (
            cast(pint.Quantity, arr).to(unit).magnitude if unit is not None else arr
        )
        # Permit only floating-point unit-conversion roundoff.
        if np.shape(first_arr) != np.shape(arr_magnitude) or not np.allclose(
            first_arr, arr_magnitude, rtol=8 * np.finfo(float).eps, atol=0
        ):
            return False
    return True


def detect_scan_type(scan_data: dict[str, Any]) -> str:
    """
    Based on the shape of data vectors, decide whether the scan_type is `line` (single
    line scan), `multiline` (multiple line scans), or `rsm` (reciprocal space mapping).
    For a 2D scan, if the conditions for `rsm` are not met, it is considered
    a `multiline` scan.

    Args:
        scan_data (dict): The X-ray diffraction data in a Python dictionary. Each key is
            a list of scan data as pint.Quantity arrays.

    Returns:
        str: The type of scan.
    """
    n_intensity_rows = len(scan_data['intensity'])
    if not n_intensity_rows:
        raise ValueError('XRD scan contains no intensity data.')
    # if intensity data is not a regular 2D array, it is not `rsm`
    for scan_intensity in scan_data['intensity'][1:]:
        if scan_intensity.shape != scan_data['intensity'][0].shape:
            return 'multiline'

    for key in ('2Theta', 'Omega', 'Chi', 'Phi', 'Theta', 'X', 'Y', 'Z'):
        values = scan_data.get(key)
        if values is not None and (
            len(values) != n_intensity_rows or any(value is None for value in values)
        ):
            raise ValueError(
                f'Expected one {key} position array per scan, with no missing entries.'
            )
    if n_intensity_rows == 1:
        return 'line'

    intensity_shape = (
        n_intensity_rows,
        *scan_data['intensity'][0].shape,
    )
    if len(intensity_shape) > MAX_SUPPORTED_INTENSITY_DIMENSIONS:
        raise AssertionError(
            'Scan type not detected. `intensity.ndim` must be 1 or 2. '
            f'Found: {len(intensity_shape)}'
        )

    if scan_data.get('2Theta') is None or not are_all_identical(scan_data['2Theta']):
        return 'multiline'
    # find axis that updates from one scan to other
    var_axis = []
    for key in ['Omega', 'Chi', 'Phi', 'Theta']:
        if scan_data.get(key) is None:
            continue
        data = scan_data[key]
        if not are_all_identical(data):
            var_axis.append(key)
    # if only one var_axis
    # and dimensions of 2theta, var_axis, and intensity are consistent, it is a rsm
    if len(var_axis) == 1:
        two_theta_shape = (len(scan_data['2Theta']), *scan_data['2Theta'][0].shape)
        var_axis_data = scan_data[var_axis[0]]
        # The outer 1D axis needs a single coordinate per intensity row.
        if intensity_shape == two_theta_shape and all(
            np.all(row == row[0]) for row in var_axis_data
        ):
            return 'rsm'
    return 'multiline'


def modify_scan_data(
    scan_data: dict[str, list[pint.Quantity] | None], scan_type: str
) -> dict[str, pint.Quantity | None]:
    """
    Modifies the scan data based on the scan type:

    If the scan type is `line`, the data is converted to 1D arrays.
    Intensities and counts retain every point, even when all values are identical.

    If the scan type is `rsm`, data is converted into 2D arrays in the unit of
    the first scan for each field. Intensities, counts, and counting times with
    multiple values per scan remain 2D. Use a 1D vector for axes with one
    position per scan. Use a single row when the coordinate rows are identical.

    Args:
        scan_data (dict): The X-ray diffraction data in a Python dictionary. Each value
            is a list of scan data as pint.Quantity arrays or None.
        scan_type (str): The type of scan.

    Returns:
        dict: scan_data containing modified values, with absent entries omitted.

    Raises:
        ValueError: If the scan type is unknown.
        NotImplementedError: If the scan type is `multiline`.
    """
    output: dict[str, pint.Quantity | None] = collections.defaultdict(lambda: None)

    if scan_type not in ['line', 'rsm', 'multiline']:
        raise ValueError(f'Invalid scan type: {scan_type}')

    if scan_type == 'line':
        for key, value in scan_data.items():
            if value is None:
                continue
            data = value[0].magnitude
            if key not in ('intensity', 'counts') and np.all(
                np.diff(data, axis=0) == 0
            ):
                # if elements are identical, pick the first one
                data = np.array([data[0]])
            output[key] = data * value[0].units
        return output

    elif scan_type == 'multiline':
        raise NotImplementedError(f'Scan type {scan_type} is not supported.')

    elif scan_type == 'rsm':
        for key, value in scan_data.items():
            if value is None:
                continue
            data = np.array([item.to(value[0].units).magnitude for item in value])
            if key in ('intensity', 'counts') or (
                key == 'countTime' and data.shape[1] > 1
            ):
                output[key] = data * value[0].units
                continue
            # if it is column vector, make it a row vector
            if data.shape[1] == 1 or (
                key in ('Omega', 'Chi', 'Phi', 'Theta') and np.all(data == data[:, :1])
            ):
                data = data[:, 0]
            # if rows (or elements of a row) are identical, pick the first one
            if are_all_identical(data):
                data = data[0].reshape(-1)
            output[key] = data * value[0].units
        return output


def counting_time(
    value: ArrayLike | None, unit: str | None, logger: 'BoundLogger | None' = None
) -> pint.Quantity | None:
    """
    Convert positive, finite counting times to seconds.

    Return None for missing or invalid input.
    """
    if value is None or unit is None:
        return None
    try:
        values = value.split() if isinstance(value, str) else value
        result = (np.atleast_1d(np.asarray(values, dtype=float)) * ureg(unit)).to('s')
        if (
            not result.size
            or not np.all(np.isfinite(result.magnitude))
            or np.any(result.magnitude <= 0)
        ):
            raise ValueError('Counting time must be positive and finite.')
        return result
    except (ValueError, TypeError, pint.errors.PintError) as error:
        if logger is not None:
            logger.warning(f'Ignoring invalid nominal counting time: {error}')
        return None


def rasx_counting_time(
    info: dict[str, Any], logger: 'BoundLogger | None' = None
) -> pint.Quantity | None:
    """STEP Speed is a duration; CONTINUOUS Step/Speed is a nominal point time."""
    try:
        mode = str(info.get('Mode', '')).upper()
        if mode == 'STEP':
            return counting_time(info.get('Speed'), info.get('SpeedUnit'), logger)
        if mode == 'CONTINUOUS':
            step = float(info['Step']) * ureg(info['PositionUnit'])
            speed = float(info['Speed']) * ureg(info['SpeedUnit'])
            if not np.isfinite(speed.magnitude) or speed.magnitude == 0:
                raise ValueError('Scan speed must be finite and nonzero.')
            seconds = abs(step / speed).to('s').magnitude
            return counting_time(seconds, 's', logger)
    except (KeyError, TypeError, ValueError, pint.errors.PintError) as error:
        if logger is not None:
            logger.warning(f'Ignoring invalid nominal RASX point time: {error}')
    return None


def complete_scan_times(
    values: list[pint.Quantity | None], logger: 'BoundLogger | None' = None
) -> list[pint.Quantity | None] | None:
    """Return times in scan order, or None if the list is empty or a time is missing."""
    if not values or any(value is None for value in values):
        if any(value is not None for value in values) and logger is not None:
            logger.warning(
                'Incomplete scan counting times; omitting counting-time metadata.'
            )
        return None
    return values
