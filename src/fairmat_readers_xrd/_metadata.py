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
"""Build metadata records and merge values reported by multiple scans."""

import hashlib
import re
from collections.abc import Mapping
from typing import TYPE_CHECKING, Any

import numpy as np
import pint

if TYPE_CHECKING:
    from structlog.stdlib import BoundLogger

ureg = pint.get_application_registry()


def _text(value: object) -> str | None:
    """Strip whitespace from text and return None for blank or non-string values."""
    return value.strip() if isinstance(value, str) and value.strip() else None


def _key(prefix: str, value: object) -> str:
    """Build a record key from a readable label and a hash of the original value."""
    label = re.sub(r'[^a-zA-Z0-9_]+', '_', str(value)).strip('_')[:40]
    digest = hashlib.sha256(str(value).encode()).hexdigest()[:10]
    return f'{prefix}_{label}_{digest}'


def _record(
    key: str, values: dict[str, Any], sources: Mapping[str, str | list[str]]
) -> dict[str, Any]:
    """
    Build a metadata record with its source paths.

    Args:
        key (str): Identifier used to group matching records.
        values (dict): Metadata fields and their values.
        sources (dict): Source path or list of paths for each retained field.

    Returns:
        dict: The record key, values other than None or blank text, and lists of paths.
    """
    values = {
        name: value
        for name, value in values.items()
        if value is not None and not (isinstance(value, str) and not value.strip())
    }
    return {
        'key': key,
        'values': values,
        'sources': {
            name: sources[name] if isinstance(sources[name], list) else [sources[name]]
            for name in values
        },
    }


def _same(left: Any, right: Any) -> bool:
    """Compare metadata values exactly after converting compatible quantities."""
    if left is None or right is None:
        return left is right
    if hasattr(left, 'units'):
        if not hasattr(right, 'units') or not left.is_compatible_with(right):
            return False
        return np.array_equal(left.magnitude, right.to(left.units).magnitude)
    return np.array_equal(left, right)


def _merge_records_by_key(
    records: list[dict[str, Any]], logger: 'BoundLogger | None' = None
) -> list[dict[str, Any]]:
    """Merge records by key and keep fields whose values agree across all records."""
    groups: dict[str, list[dict[str, Any]]] = {}
    for record in records:
        groups.setdefault(record['key'], []).append(record)
    output = []
    for key, entries in groups.items():
        values, sources = {}, {}
        names = set().union(*(entry['values'] for entry in entries))
        for name in sorted(names):
            candidates = [entry['values'].get(name) for entry in entries]
            if not all(_same(candidates[0], value) for value in candidates[1:]):
                if logger is not None:
                    logger.warning(
                        f'Omitting {key}/{name} because values differ or are missing.'
                    )
                continue
            values[name] = candidates[0]
            sources[name] = list(
                dict.fromkeys(
                    path for entry in entries for path in entry['sources'].get(name, [])
                )
            )
        if values:
            output.append({'key': key, 'values': values, 'sources': sources})
    return output


def _parse_metadata_quantity(
    text: str | float | None,
    unit: str | None,
    path: str,
    logger: 'BoundLogger | None',
    compatible_unit: str | None = None,
) -> pint.Quantity | None:
    """
    Read an optional metadata value as a finite Pint quantity.

    Args:
        text: Numeric value or its representation in the source file.
        unit (str): Unit reported in the source file.
        path (str): Source path to include in warnings.
        logger (BoundLogger or None): Logger for invalid values, if provided.
        compatible_unit (str, optional): Unit the value must be compatible with.

    Returns:
        pint.Quantity or None: The reported quantity, or None if it is missing
            or invalid.
    """
    if text is None or not unit:
        return None
    try:
        value = float(text) * ureg(unit)
        if not np.isfinite(value.magnitude):
            raise ValueError('Non-finite value')
        if compatible_unit and not value.is_compatible_with(compatible_unit):
            raise ValueError('Incompatible unit')
        return value
    except (ValueError, TypeError, pint.PintError):
        if logger is not None:
            logger.warning(f'Ignoring invalid optional metadata at {path}.')
        return None
