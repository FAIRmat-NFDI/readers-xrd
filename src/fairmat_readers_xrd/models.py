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
"""Pydantic models describing the output of every `read_*` function."""

import functools
from collections.abc import Callable
from typing import Any

import pint
from pydantic import BaseModel, ConfigDict, Field, model_validator

Quantity = pint.Quantity
_RSM_NDIM = 2


class XRDSource(BaseModel):
    """X-ray source information."""

    model_config = ConfigDict(arbitrary_types_allowed=True, extra='forbid')

    anode_material: str | None = None
    kAlpha1: Quantity | None = None
    kAlpha2: Quantity | None = None
    kBeta: Quantity | None = None
    ratioKAlpha2KAlpha1: Quantity | None = None
    voltage: Quantity | None = None
    current: Quantity | None = None


class XRDMetadata(BaseModel):
    """Metadata about the sample, the instrument and the scan."""

    model_config = ConfigDict(arbitrary_types_allowed=True, extra='forbid')

    sample_id: str | None = None
    measurement_type: str | None = None
    sample_mode: str | None = None
    instrument_id: str | None = None
    start_time: str | None = None
    end_time: str | None = None
    details: dict[str, Any] | None = Field(
        default=None,
        description=(
            'Metadata records grouped by category, such as sample, detector or users. '
            'Each record contains a key, values and sources (paths in the file).'
        ),
    )
    scan_mode: str | None = None
    scan_axis: str | None = None
    scan_type: str | None = None
    source: XRDSource | None = None


class XRDOutput(BaseModel):
    """
    Output of a `read_*` function. Intensity is required.

    RSM scans require a 2D intensity array and 1D axes for 2Theta and the
    outer scan coordinate, matching the columns and rows respectively.

    For other scans, 2Theta can be a one-element array, a vector matching the
    last dimension of the intensity array, or an array matching its full shape.
    It may be omitted if the reported scan axis is Omega and the Omega array
    matches the intensity shape.
    """

    model_config = ConfigDict(arbitrary_types_allowed=True, extra='forbid')

    two_theta: Quantity | None = Field(default=None, alias='2Theta')
    intensity: Quantity
    Omega: Quantity | None = None
    Chi: Quantity | None = None
    Phi: Quantity | None = None
    X: Quantity | None = None
    Y: Quantity | None = None
    Z: Quantity | None = None
    counts: Quantity | None = None
    countTime: Quantity | None = None
    beamAttenuationFactors: Quantity | None = None
    scanmotname: str | None = None
    metadata: XRDMetadata | None = None

    @model_validator(mode='after')
    def intensity_matches_two_theta(self) -> 'XRDOutput':
        shape = self.intensity.shape
        if not shape:
            raise ValueError('intensity must contain measurement points')
        if self.metadata is not None and self.metadata.scan_type == 'rsm':
            if len(shape) != _RSM_NDIM or not all(shape):
                raise ValueError('RSM intensity must be a nonempty 2D array.')
            if self.two_theta is None or self.two_theta.shape != (shape[1],):
                raise ValueError(f'RSM 2Theta must have shape ({shape[1]},).')
            if not any(
                axis is not None and axis.shape == (shape[0],)
                for axis in (self.Omega, self.Chi, self.Phi)
            ):
                raise ValueError(
                    f'RSM requires Omega, Chi or Phi of shape ({shape[0]},).'
                )
            return self
        if self.two_theta is None:
            if (
                self.Omega is None
                or self.metadata is None
                or self.metadata.scan_axis != 'Omega'
            ):
                raise ValueError('2Theta is required unless an Omega scan is reported')
            if self.Omega.shape != shape:
                raise ValueError(
                    'Without 2Theta, Omega and intensity must have the same shape.'
                )
        elif self.two_theta.shape not in (
            (1,),
            (shape[-1],),
            shape,
        ):
            raise ValueError(
                f'intensity has {shape[-1]} points along 2Theta, '
                f'but 2Theta has shape {self.two_theta.shape}'
            )
        return self


def validate_output(reader: Callable) -> Callable:
    """
    Decorator for `read_*` functions: checks their output against `XRDOutput`.

    The output is returned unchanged.

    Raises:
        pydantic.ValidationError: If the output does not fit the model.
    """

    @functools.wraps(reader)
    def wrapper(*args, **kwargs) -> dict[str, Any]:
        output = reader(*args, **kwargs)
        XRDOutput.model_validate(output)
        return output

    return wrapper
