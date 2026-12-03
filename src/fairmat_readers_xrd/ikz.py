"""
Code adapted from io.py file available in Dr. Carsten Richter's codebase at
https://github.com/carichte/IKZ/blob/master/IKZ/xray/io.py

"""

import collections
import sys
import time
import xml.etree.ElementTree as ET
import zipfile
from os import PathLike
from typing import IO, TYPE_CHECKING, Any

import numpy as np
import pint
import xmltodict

if TYPE_CHECKING:
    from structlog.stdlib import (
        BoundLogger,
    )

from fairmat_readers_xrd._metadata import (
    _key,
    _merge_records_by_key,
    _parse_metadata_quantity,
    _record,
    _text,
)
from fairmat_readers_xrd.utils import intensity_quantity, to_pint_quantity


def try_scalar(val):
    try:
        return int(val)
    except (ValueError, TypeError):
        pass
    try:
        return float(val)
    except (ValueError, TypeError):
        pass
    return val


def parse_rasx_metadata(
    xml: str | PathLike[str] | IO[bytes] | IO[str],
) -> dict[str, Any]:
    mdata = dict()
    # xml.seek(0)
    tree = ET.parse(xml)
    measurement = tree.getroot()

    for group in [
        'GeneralInformation',
        'ScanInformation',
        'SampleInformation',
        'RSMInformation',
    ]:
        groupobj = measurement.find(group)
        if groupobj is None:
            continue
        mdata[group] = dict((info.tag, try_scalar(info.text)) for info in groupobj)

    hwdict = mdata['HardwareConfig'] = dict()
    hwconf = measurement.find('HWConfigurations')

    optics = hwdict['optics'] = dict()
    for category in hwconf.find('Categories'):
        optics[category.attrib['Name']] = category.attrib['SelectedUnit']
    optics['Monochromator'] = [child.text for child in hwconf.find('Optics')]
    hwdict['optics_settings'] = {
        child.tag: child.text for child in hwconf.find('Optics')
    }
    hwdict['Detector'] = optics['Detector']

    distances = hwdict['distances'] = []

    ## python >= 3.7:
    # Distance = collections.namedtuple(
    #     "Distance", ("To", "From", "Unit", "Value"), defaults=4*[None]
    # )
    ## python < 3.7:
    Distance = collections.namedtuple('Distance', ('To', 'From', 'Unit', 'Value'))
    Distance.__new__.__defaults__ = (None,) * len(Distance._fields)

    for distance in hwconf.find('Distances'):
        attrib = distance.attrib.copy()
        attrib['Value'] = try_scalar(attrib['Value'])
        distances.append(Distance(**attrib))

    hwdict['xraygenerator'] = dict(
        (info.tag, try_scalar(info.text)) for info in hwconf.find('XrayGenerator')
    )

    header = mdata['RASHeader'] = dict()
    axtitle = dict()
    for info in measurement.find('RASHeader'):
        pair = list(info)
        key = pair[0].text
        if 'MEAS_COND_AXIS_NAME' in key:
            num = int(key.rsplit('-', 1)[1])
            axtitle[num] = pair[1].text
        else:
            header[key] = pair[1].text

    ## python >= 3.7:
    # Axis = collections.namedtuple("Axis",
    #                              (
    #                                  "Name", "Unit", "Offset",
    #                                  "Position", "Description"
    #                              ),
    #                              defaults=5*[None])
    ## python < 3.7:
    Axis = collections.namedtuple(
        'Axis',
        (
            'Name',
            'Unit',
            'Offset',
            'Position',
            'EndPosition',
            'Description',
            'State',
            'Resolution',
            'Speed',
            'SpeedUnit',
            'SpeedResolution',
            'OscillationWidth',
        ),
    )
    Axis.__new__.__defaults__ = (None,) * len(Axis._fields)

    axes = mdata['Axes'] = collections.OrderedDict()
    for i, axis in enumerate(measurement.find('Axes')):
        attrib = axis.attrib.copy()
        attrib['Description'] = axtitle[i]
        for key in ('Offset', 'Position'):
            attrib[key] = try_scalar(attrib.get(key))
        attrib = dict([_i for _i in attrib.items() if _i[0] in Axis._fields])
        if len(attrib) < len(axis.attrib):
            missing = set(axis.attrib).difference(set(attrib))
            for key in missing:
                print(f'Warning: unknown axis attribute: {key}')
        axes[axis.attrib['Name']] = Axis(**attrib)

    return mdata


class RASXfile:
    def __init__(
        self, path: str | PathLike[str] | IO[bytes], verbose: bool = True
    ) -> None:
        with zipfile.ZipFile(path) as fh:
            # get the path for Profile<num>.txt
            profiles = [f.filename for f in fh.filelist if 'Profile' in f.filename]
            numscans = len(profiles)
            data = []
            meta = []
            self.metadata_paths = []
            for i in range(numscans):
                if verbose:
                    if not i:
                        print('Loading profiles...')
                    sys.stdout.write(f'\r{i + 1:5d}/{numscans}')
                profile = profiles[i]
                metafile = profile.replace('Profile', 'MesurementConditions')
                metafile = metafile[:-4] + '.xml'
                # print(fname)
                with fh.open(profile) as f:
                    ## python >= 3.7:
                    f.seek(3)  # skip the 3 non-ascii symbols at the start
                    data.append(np.loadtxt(f, ndmin=2))
                    ## the ugly way to stay python < 3.7 compatible:
                    # _content = BytesIO(f.read()[3:])
                    # data.append(np.loadtxt(_content))
                with fh.open(metafile) as xml:
                    meta.append(parse_rasx_metadata(xml))
                    self.metadata_paths.append(metafile)

            ## loading images if available
            images = [f.filename for f in fh.filelist if 'Image' in f.filename]
            numimg = len(images)

            imgdata = []
            for i in range(numimg):
                if verbose:
                    if not i:
                        print('Loading frames...')
                    sys.stdout.write(f'\r{i + 1:5d}/{numimg}')
                imgpath = images[i]
                metafile = imgpath.replace('Image', 'MesurementConditions')
                metafile = metafile[:-4] + '.xml'
                # print(fname)

                with fh.open(metafile) as xml:
                    meta.append(parse_rasx_metadata(xml))
                    self.metadata_paths.append(metafile)
                optics = meta[-1]['HardwareConfig']['optics']
                det_shape: tuple[int, ...]
                if optics['Detector'] == 'HyPix3000(H)':
                    det_shape = 385, 775
                elif optics['Detector'] == 'HyPix3000(V)':
                    det_shape = 775, 385
                else:
                    det_shape = (-1,)
                with fh.open(imgpath) as f:
                    imgarr = np.fromstring(f.read(), dtype=np.uint32)
                    imgarr.resize(det_shape)
                    imgdata.append(imgarr)

            if verbose:
                print()

        self.data = data
        self.images = imgdata
        self.meta = meta
        self.positions = collections.defaultdict(list)
        self.units = collections.defaultdict(str)
        ## retrieving information about axis
        for mdata in meta:
            for axis in mdata['Axes'].values():
                self.positions[axis.Name].append(axis.Position)
                self.units[axis.Name] = axis.Unit
        for axis in self.positions:
            if len(set(self.positions[axis])) == 1:
                self.positions[axis] = self.positions[axis][0]
            else:
                self.positions[axis] = np.array(self.positions[axis])

    def get_RSM(self):
        data = np.array(self.data)
        pos, intensity, _ = data.transpose(2, 0, 1).squeeze()
        output = dict(Intensity=intensity)
        mot = self.meta[0]['ScanInformation']['AxisName']
        output[mot] = pos
        for axis in ['Omega', 'Chi', 'Phi', 'TwoTheta', 'TwoThetaChi']:
            if axis in output:
                continue
            axdata = self.positions[axis]
            if np.ndim(axdata):
                # duplicate values to match dimensions of intensity
                # useful when num_scans > 1
                axdata = axdata[:, None] * np.ones_like(intensity)
            output[axis] = axdata

        return output

    def get_scan_data(
        self, logger: 'BoundLogger | None' = None
    ) -> dict[str, list[pint.Quantity | None]]:
        """
        Collect intensity, two_theta, and axis positions. If units are not available for
        two_theta or axis positions, they will default to 'deg'.

        Args:
            logger (BoundLogger): A structlog logger.

        Returns:
            Dict[str, Any]: Each element contains a list of scan data as ureg.Quantity
                arrays.
        """
        output: dict[str, list[pint.Quantity | None]] = collections.defaultdict(list)
        aliases = {
            'TwoTheta': '2Theta',
            '2Theta': '2Theta',
            'TwoThetaOmega': '2Theta',
            'TwoThetaTheta': '2Theta',
            'Omega': 'Omega',
            'Chi': 'Chi',
            'Phi': 'Phi',
        }
        coordinates = []
        for profile, metadata in zip(self.data, self.meta):
            info = metadata['ScanInformation']
            name = info.get('AxisName')
            if name not in aliases:
                raise ValueError(f'Unsupported RASX scan axis: {name!r}.')
            axes = {
                ('2Theta' if axis.Name == 'TwoTheta' else axis.Name): to_pint_quantity(
                    np.array([axis.Position]), axis.Unit
                )
                for axis in metadata['Axes'].values()
                if axis.Name in ('TwoTheta', 'Omega', 'Chi', 'Phi', 'X', 'Y')
                and axis.Position is not None
            }
            axes[aliases[name]] = to_pint_quantity(
                profile[:, 0], info.get('PositionUnit', 'deg')
            )
            coordinates.append(axes)
            output['intensity'].append(
                intensity_quantity(profile[:, 1], info.get('IntensityUnit'))
            )
        for name in set().union(*(row.keys() for row in coordinates)):
            output[name] = [row.get(name) for row in coordinates]
        return output

    def get_scan_info(self):
        """
        Collects the scan information from self.meta if available.

        Returns:
            Dict[str, Any]: contains information about the scan
        """
        return self.meta[0].get('ScanInformation', {})

    def get_source_info(self) -> dict[str, Any]:
        """
        Collects meta information of the X-ray source along with associated units.

        Returns:
            Dict[str, Any]: The dictionary contains 'TargetName' as reported and
                numeric source values as Pint quantities. Missing values are
                omitted, and numeric zero values are retained.
        """
        output = {}
        source = self.meta[0]['HardwareConfig']['xraygenerator']

        if source.get('TargetName') is not None:
            output['TargetName'] = source['TargetName']
        if source.get('Voltage') is not None:
            output['Voltage'] = to_pint_quantity(
                source['Voltage'],
                source.get('VoltageUnit', 'kV'),
            )
        if source.get('Current') is not None:
            output['Current'] = to_pint_quantity(
                source['Current'],
                source.get('CurrentUnit', 'mA'),
            )
        for wavelength in ['WavelengthKalpha1', 'WavelengthKalpha2', 'WavelengthKbeta']:
            if source.get(wavelength) is not None:
                output[wavelength] = to_pint_quantity(
                    source[wavelength],
                    source.get(wavelength + 'Unit', 'angstrom'),
                )

        return output

    def get_metadata_details(
        self, logger: 'BoundLogger | None' = None
    ) -> dict[str, list[dict[str, Any]]]:
        """
        Extract metadata from the measurement conditions of RASX profiles.

        Fixed axis positions are included when all profiles report them with
        compatible units. The positions follow the original profile order.

        Args:
            logger (BoundLogger, optional): Logger for invalid or conflicting metadata.

        Returns:
            dict: Metadata records grouped by category, with source paths for
                each retained field.
        """
        details: dict[str, list[dict[str, Any]]] = {
            'users': [],
            'notes': [],
            'instrument_notes': [],
            'detector': [],
            'sample': [],
            'positioners': [],
        }
        profiles = self.meta[: len(self.data)]
        for index, meta in enumerate(profiles):
            base = self.metadata_paths[index]
            general = meta.get('GeneralInformation', {})
            operator = _text(general.get('Operator'))
            if operator:
                details['users'].append(
                    _record(
                        _key('user', operator),
                        {'name': operator},
                        {'name': f'{base}/GeneralInformation/Operator'},
                    )
                )
            for name in (
                'Comment',
                'Memo',
                'UserGroup',
                'SystemName',
                'Type',
                'Version',
            ):
                value = general.get(name)
                if value is not None and str(value).strip():
                    text = (
                        str(value)
                        if name in ('Comment', 'Memo')
                        else f'{name}: {value}'
                    )
                    details['notes'].append(
                        _record(
                            _key('rasx_note', f'{name}:{text}'),
                            {'text': text},
                            {'text': f'{base}/GeneralInformation/{name}'},
                        )
                    )
            details['sample'].append(
                _record(
                    'sample',
                    {'sample_name': _text(general.get('SampleName'))},
                    {'sample_name': f'{base}/GeneralInformation/SampleName'},
                )
            )
            hardware = meta.get('HardwareConfig', {})
            details['detector'].append(
                _record(
                    'primary_detector',
                    {'description': _text(hardware.get('Detector'))},
                    {
                        'description': (
                            f'{base}/HWConfigurations/Categories/Detector/@SelectedUnit'
                        )
                    },
                )
            )
            for name, value in hardware.get('optics_settings', {}).items():
                if _text(value):
                    text = f'Optics {name}: {value.strip()}'
                    details['instrument_notes'].append(
                        _record(
                            _key('rasx_optics', f'{name}:{value}'),
                            {'text': text},
                            {'text': f'{base}/HWConfigurations/Optics/{name}'},
                        )
                    )
        # Keep fixed positions for the axes below when every profile reports
        # a position in compatible angular or length units.
        axes = {
            'ThetaS',
            'ThetaD',
            'TwoTheta',
            'Omega',
            'Chi',
            'Phi',
            'Z',
            'Zs',
            'Zr',
            'Ts',
            'Alpha',
            'Beta',
            'Rx',
            'Ry',
        }
        for name in sorted(axes):
            entries = [meta.get('Axes', {}).get(name) for meta in profiles]
            if not entries or any(
                axis is None or axis.State != 'Fixed' for axis in entries
            ):
                continue
            values = [
                _parse_metadata_quantity(
                    axis.Position,
                    axis.Unit,
                    f'{self.metadata_paths[index]}/Axes/{name}/@Position',
                    logger,
                )
                for index, axis in enumerate(entries)
            ]
            if any(
                value is None
                or not (
                    value.is_compatible_with('radian')
                    or value.is_compatible_with('meter')
                )
                for value in values
            ):
                continue
            unit = values[0].units
            if not all(value.is_compatible_with(unit) for value in values):
                continue
            details['positioners'].append(
                _record(
                    _key('rasx_axis', name),
                    {
                        'name': name,
                        'description': 'Fixed axis positions in RASX profile order.',
                        'value': np.array(
                            [value.to(unit).magnitude for value in values]
                        )
                        * unit,
                    },
                    {
                        'name': (
                            f'{self.metadata_paths[0]}/Axes/Axis[@Name="{name}"]/@Name'
                        ),
                        'description': (
                            f'{self.metadata_paths[0]}/Axes/Axis[@Name="{name}"]/@State'
                        ),
                        'value': [
                            f'{self.metadata_paths[i]}/Axes/'
                            f'Axis[@Name="{name}"]/@Position'
                            for i in range(len(entries))
                        ],
                    },
                )
            )
        return {
            family: _merge_records_by_key(records, logger)
            for family, records in details.items()
        }

    def get_starttime(self, idx=0, to_seconds=True):
        starttime = self.meta[idx]['ScanInformation']['StartTime']
        parsed_time = time.strptime(starttime, '%Y-%m-%dT%H:%M:%SZ')
        if to_seconds:
            return time.mktime(parsed_time)
        else:
            return parsed_time


def _as_list(
    value: dict[str, Any] | list[dict[str, Any]] | None,
) -> list[dict[str, Any]]:
    """Wrap a single XML entry in a list and use an empty list for missing entries."""
    return value if isinstance(value, list) else [value] if value else []


class BRMLfile:
    def __init__(
        self,
        path: str | PathLike[str] | IO[bytes],
        exp_nbr: int = 0,
        encoding: str | None = 'utf-8',
        verbose: bool = True,
    ) -> None:
        self.path = path
        with zipfile.ZipFile(path, 'r') as fh:
            experiment = f'Experiment{exp_nbr}'
            datacontainer = f'{experiment}/DataContainer.xml'

            with fh.open(datacontainer, 'r') as xml:
                data = xmltodict.parse(xml.read(), encoding=encoding)
            rawlist = data['DataContainer']['RawDataReferenceList']['string']
            # rawlist contains the reference to all raw files
            # (multiple in case of RSM)
            if not isinstance(rawlist, list):
                rawlist = [rawlist]

            self.data = collections.defaultdict(list)
            self.motors = collections.defaultdict(list)
            self.fixed_information = []
            self.signal_units = collections.defaultdict(list)
            for i, rawpath in enumerate(rawlist):
                if verbose:
                    if not i:
                        print(f'Loading frame {i}', end='')
                    else:
                        print(f', {i}', end='')
                with fh.open(rawpath, 'r') as xml:
                    # entering RawData<int>.xml
                    data = xmltodict.parse(xml.read(), encoding=encoding)
                self.fixed_information.append(
                    {'path': rawpath, 'value': data['RawData']['FixedInformation']}
                )
                dataroute = data['RawData']['DataRoutes']['DataRoute']
                scaninfo = dataroute['ScanInformation']
                nsteps = int(scaninfo['MeasurementPoints'])
                if nsteps == 1:
                    rawdata = np.array(dataroute['Datum'].split(','))
                elif nsteps > 1:
                    rawdata = np.array([d.split(',') for d in dataroute['Datum']])

                rawdata = rawdata.astype(float).T
                rdv = dataroute['DataViews']['RawDataView']
                if not isinstance(rdv, list):
                    rdv = [rdv]
                recorded_axes = {}
                for view in rdv:
                    viewtype = view['@xsi:type']
                    vstart = int(view['@Start'])
                    vlen = int(view['@Length'])
                    if viewtype == 'FixedRawDataView':
                        vname = view['@LogicName']
                        self.data[vname].append(rawdata[vstart : (vstart + vlen)])
                        self.signal_units[vname].append(view.get('Unit', {}))
                    elif viewtype == 'RecordedRawDataView':
                        vname = view['Recording']['@LogicName']
                        self.data[vname].append(rawdata[vstart : (vstart + vlen)])
                        self.signal_units[vname].append(
                            view['Recording'].get('Unit', {})
                        )
                    elif (
                        viewtype == 'VaryingRawDataView'
                        and view['Varying'].get('@LogicName') == 'ScanAxes'
                        and nsteps > 1
                    ):
                        fields = view['Varying']['FieldDefinitions']
                        if not isinstance(fields, list):
                            fields = [fields]
                        for index, field in enumerate(fields):
                            recorded_axes[field['@FieldName']] = {
                                'Value': rawdata[vstart + index],
                                'Unit': field['Restriction']['@Unit'],
                            }

                self.data['ScanName'].append(scaninfo['@ScanName'])
                self.data['TimePerStep'].append(scaninfo.get('TimePerStep'))
                self.data['TimePerStepEffective'].append(
                    scaninfo.get('TimePerStepEffective')
                )
                self.data['ScanMode'].append(scaninfo.get('ScanMode'))
                self.data['start_time'].append(data['RawData'].get('TimeStampStarted'))
                self.data['end_time'].append(data['RawData'].get('TimeStampFinished'))

                scanaxes = scaninfo['ScanAxes']['ScanAxisInfo']
                if not isinstance(scanaxes, list):
                    scanaxes = [scanaxes]
                for axis in scanaxes:
                    aname = axis['@AxisName']
                    if aname in recorded_axes:
                        adata = recorded_axes[aname]
                    else:
                        aunit = axis['Unit']['@Base']
                        aref = float(axis['Reference'])
                        astart = float(axis['Start']) + aref
                        astop = float(axis['Stop']) + aref
                        astep = float(axis['Increment'])
                        nint = int(round(abs(astop - astart) / astep))
                        adata = {}  # not originally part of Carsten's code
                        if nsteps == 1:
                            # true for rsm scans tested so far
                            adata['Value'] = np.linspace(astart, astop, nint)
                        if nsteps > 1:
                            # true for 1d scans tested so far
                            adata['Value'] = np.linspace(astart, astop, nsteps)
                        adata['Unit'] = aunit.lower()
                    self.data[aname].extend([None] * (i + 1 - len(self.data[aname])))
                    self.data[aname][i] = adata

                drives = data['RawData']['FixedInformation']['Drives']['InfoData']
                if not isinstance(drives, list):
                    drives = [drives]
                for axis in drives:
                    aname = axis['@LogicName']
                    apos = float(axis['Position']['@Value'])
                    aunit = axis['Position']['@Unit']
                    adata = {}  # not originally part of Carsten's code
                    adata['Value'] = apos
                    adata['Unit'] = aunit.lower()
                    self.motors[aname].extend(
                        [None] * (i + 1 - len(self.motors[aname]))
                    )
                    self.motors[aname][i] = adata

            # (block starts) not originally part of Carsten's code
            try:
                self.mounted_optics_info = data['RawData']['FixedInformation'][
                    'Instrument'
                ]['PrimaryTracks']['TrackInfoData']['MountedOptics']['InfoData']
            except (KeyError, TypeError):
                self.mounted_optics_info = []
            # (block end) not originally part of Carsten's code

    def get_scan_data(
        self, logger: 'BoundLogger | None' = None
    ) -> dict[str, list[pint.Quantity | None] | None]:
        """
        Collect intensity, two_theta, and axis positions. If units are not available for
        two_theta or axis positions, they will default to 'deg'.

        Args:
            logger (BoundLogger): A structlog logger.

        Returns:
            Dict[str, Any]: Each element contains a list of scan data as ureg.Quantity
                arrays.
        """
        output = collections.defaultdict(list)

        counter_key = []
        for key in self.data.keys():
            if 'counter' in key.lower():
                counter_key.append(key)
        if len(counter_key) > 1:
            raise ValueError('More than one intensity counters found.')

        signal_units = self.signal_units[counter_key[0]]
        for index, scan_intensity in enumerate(self.data[counter_key[0]]):
            reshaped_intensity = scan_intensity.reshape(-1)
            units = signal_units[index]
            output['intensity'].append(
                intensity_quantity(
                    reshaped_intensity, units.get('@Base'), prefix=units.get('@Prefix')
                )
            )
        # Prefer recorded/scanned positions per block, not for the whole file.
        for axis in ['TwoTheta', 'Theta', 'Chi', 'Phi']:
            scanned, fixed = self.data.get(axis, []), self.motors.get(axis, [])
            positions = []
            for index in range(len(output['intensity'])):
                position = scanned[index] if index < len(scanned) else None
                if position is None and index < len(fixed):
                    position = fixed[index]
                positions.append(
                    to_pint_quantity(
                        np.atleast_1d(position['Value']), position.get('Unit', 'deg')
                    )
                    if position is not None
                    else None
                )
            key = '2Theta' if axis == 'TwoTheta' else axis
            output[key] = positions if any(p is not None for p in positions) else None

        return output

    def get_scan_info(self) -> dict[str, Any]:
        """
        Collects the scan information from self.data if available.

        Returns:
            Dict[str, Any]: contains information about the scan
        """
        output = collections.defaultdict(list)
        for key in ['ScanName', 'ScanMode', 'start_time']:
            if (values := self.data.get(key)) is not None:
                output[key] = values[0]
        if self.data.get('end_time'):
            output['end_time'] = self.data['end_time'][-1]

        return output

    def get_source_info(self) -> dict[str, str | pint.Quantity]:
        """
        Collects meta information of the X-ray source along with associated units.

        Returns:
            Dict[str, Any]: The dictionary contains 'TubeMaterial' as reported
                and numeric source values as Pint quantities. Missing values
                are omitted. The dictionary is empty if no source information
                is available.
        """
        output: dict[str, str | pint.Quantity] = {}

        source = {}
        for component in self.mounted_optics_info:
            if component['@xsi:type'] == 'TubeMountInfoData':
                source = component.get('Tube', {})
        if not source:
            return output

        if source.get('TubeMaterial'):
            output['TubeMaterial'] = source['TubeMaterial']
        if source.get('Generator', {}).get('Voltage'):
            val = source['Generator']['Voltage'].get('@Value')
            if val is not None:
                val = float(val)
                output['Voltage'] = to_pint_quantity(
                    val,
                    source['Generator']['Voltage'].get('@Unit', 'kV'),
                )
        if source.get('Generator', {}).get('Current'):
            val = source['Generator']['Current'].get('@Value')
            if val is not None:
                val = float(val)
                output['Current'] = to_pint_quantity(
                    val,
                    source['Generator']['Current'].get('@Unit', 'mA'),
                )
        for wavelength in [
            'WaveLengthAlpha1',
            'WaveLengthAlpha2',
            'WaveLengthBeta',
            'WaveLengthRatio',
        ]:
            if source.get(wavelength):
                val = source[wavelength].get('@Value')
                if val is not None:
                    val = float(val)
                    output[wavelength] = to_pint_quantity(
                        val,
                        source[wavelength].get('@Unit', 'angstrom'),
                    )

        return output

    def get_metadata_details(
        self, logger: 'BoundLogger | None' = None
    ) -> dict[str, list[dict[str, Any]]]:
        """
        Extract fixed drive positions and instrument metadata from BRML.

        Drive positions are included when every scan provides values with
        compatible units. The positions follow the order of the RawData files.

        Args:
            logger (BoundLogger, optional): Logger for invalid or conflicting metadata.

        Returns:
            dict: Metadata records grouped by category, with source paths for
                each retained field.
        """
        details: dict[str, list[dict[str, Any]]] = {'positioners': [], 'detector': []}
        for name, entries in self.motors.items():
            if len(entries) != len(self.data['ScanName']) or any(
                entry is None for entry in entries
            ):
                continue
            positions = [
                _parse_metadata_quantity(
                    entry.get('Value'),
                    entry.get('Unit'),
                    f'Drives/{name}/Position',
                    logger,
                )
                for entry in entries
            ]
            if any(
                value is None
                or not (
                    value.is_compatible_with('radian')
                    or value.is_compatible_with('meter')
                )
                for value in positions
            ):
                continue
            unit = positions[0].units
            if not all(value.is_compatible_with(unit) for value in positions):
                continue
            details['positioners'].append(
                _record(
                    _key('brml_motor', name),
                    {
                        'name': name,
                        'description': (
                            'Fixed drive positions recorded in RawData block order.'
                        ),
                        'value': np.array(
                            [value.to(unit).magnitude for value in positions]
                        )
                        * unit,
                    },
                    {
                        'name': (
                            f'FixedInformation/Drives/'
                            f'InfoData[@LogicName="{name}"]/@LogicName'
                        ),
                        'description': 'FixedInformation/Drives',
                        'value': [
                            f'{item["path"]}/FixedInformation/Drives/'
                            f'InfoData[@LogicName="{name}"]/Position/@Value'
                            for item in self.fixed_information
                        ],
                    },
                )
            )
        for item in self.fixed_information:
            detector_count = len(details['detector'])
            for side in ('PrimaryTracks', 'SecondaryTracks'):
                tracks = item['value'].get('Instrument', {}).get(side, {})
                for track in _as_list(tracks.get('TrackInfoData')):
                    for index, node in enumerate(
                        _as_list(track.get('MountedOptics', {}).get('InfoData'))
                    ):
                        base = (
                            f'{item["path"]}/FixedInformation/Instrument/{side}/'
                            'TrackInfoData'
                            f'[@LogicName="{track.get("@LogicName", "")}"]/'
                            f'MountedOptics/InfoData[{index + 1}]'
                        )
                        key = _key(
                            f'brml_{side}',
                            node.get('BeringInfo', {}).get('@ObjectPath')
                            or (
                                f'{track.get("@LogicName", "")}/'
                                f'{node.get("@LogicName", index)}'
                            ),
                        )
                        name = _text(node.get('@VisibleName'))
                        kind = node.get('@xsi:type', '')
                        class_path = node.get('BeringInfo', {}).get('@ClassPath', '')
                        values: dict[str, Any] = {'name': name}
                        sources = {'name': f'{base}/@VisibleName'}
                        tube = node.get('Tube', {})
                        serial = _text(tube.get('SerialNumber', {}).get('@Value'))
                        if serial:
                            details.setdefault('source_fabrication', []).append(
                                _record(
                                    'tube_fabrication',
                                    {'serial_number': serial},
                                    {
                                        'serial_number': (
                                            f'{base}/Tube/SerialNumber/@Value'
                                        )
                                    },
                                )
                            )
                        if '/Optic/Detector/' in class_path:
                            details['detector'].append(
                                _record(
                                    'primary_detector',
                                    {'description': name},
                                    {'description': f'{base}/@VisibleName'},
                                )
                            )
                            continue
                        if kind in (
                            'FixedSlitInfoDataExt',
                            'VarSlitInfoData',
                            'DetectorSlitInfoData',
                        ):
                            field = 'SlitWidth' if 'SlitWidth' in node else 'Height'
                            size = node.get(field, {})
                            values['size'] = _parse_metadata_quantity(
                                size.get('@Value'),
                                size.get('@Unit'),
                                f'{base}/{field}',
                                logger,
                                'meter',
                            )
                            sources['size'] = f'{base}/{field}/@Value'
                            values['description'] = (
                                f'Slit in {side}. Opening field: {field}.'
                            )
                            sources['description'] = base
                            family = 'apertures'
                        elif kind == 'GoebelMirrorInfoData':
                            family = 'mirrors'
                        else:
                            # Product names do not establish crystal
                            # material or geometry.
                            text = (
                                f'Mounted optic {side}/'
                                f'{node.get("@LogicName", index)}: '
                                f'{name or kind}; source type {kind}.'
                            )
                            details.setdefault('instrument_notes', []).append(
                                _record(key, {'text': text}, {'text': base})
                            )
                            continue
                        details.setdefault(family, []).append(
                            _record(key, values, sources)
                        )
            if len(details['detector']) == detector_count:
                details['detector'].append(
                    _record(
                        'primary_detector',
                        {'description': None},
                        {},
                    )
                )
        return {
            family: _merge_records_by_key(records, logger)
            for family, records in details.items()
        }
