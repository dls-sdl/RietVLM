"""Save and verify reusable GSAS-II instrument profiles."""
import hashlib
import json
import math
import os
from pathlib import Path
from tempfile import TemporaryDirectory
from uuid import uuid4


def profile_directory():
    base = Path(os.environ.get('LOCALAPPDATA') or Path.home() / 'AppData' / 'Local')
    return base / 'GSASII_Manual_CIF' / 'instrument_presets'


def sha256(path):
    return hashlib.sha256(Path(path).read_bytes()).hexdigest()


def inspect_instrument(path):
    from engine import G2

    path = Path(path)
    if path.suffix.lower() != '.instprm':
        raise ValueError('请选择 GSAS-II .instprm 文件')
    try:
        # The XY/XYE reader selects bank 1 during histogram import.
        with path.open() as stream:
            lines = stream.readlines()
        G2.LoadG2fil()
        bank, (params, _) = G2.G2fil.ReadInstprm(lines, 1, {})
    except (OSError, IndexError, TypeError, ValueError) as exc:
        raise ValueError('无法读取 GSAS-II 仪器文件，请检查文件格式和 Bank 1') from exc
    values = {name: entry[1] for name, entry in params.items()}
    if values.get('Type') != 'PXC':
        raise ValueError('当前精修仅支持 PXC 恒波长粉末 X 射线仪器文件')
    # The existing refinement workflow uses Bragg-Brentano sample corrections.
    geometry = None
    in_selected_bank = True
    for line in lines:
        if line.startswith('#Bank '):
            in_selected_bank = line.partition(':')[0].split()[-1] == str(bank)
        if not in_selected_bank or line.startswith('#'):
            continue
        for field in line.split(';'):
            name, _, value = field.strip().partition(':')
            if name == 'Diff-type':
                geometry = value.strip()
                break
        if geometry:
            break
    if geometry and geometry.replace(' ', '') != 'Bragg-Brentano':
        raise ValueError('当前精修仅支持 Bragg-Brentano 几何，请选择相应仪器文件')
    wavelengths = ('Lam1', 'Lam2', 'I(L2)/I(L1)') if 'Lam1' in values else ('Lam',)
    required = (*wavelengths, 'Zero', 'Polariz.', 'Azimuth', 'U', 'V', 'W', 'X', 'Y', 'Z', 'SH/L')
    if any(not isinstance(values.get(key), (int, float)) or not math.isfinite(values[key])
           for key in required):
        raise ValueError('仪器文件缺少有效的波长、零点或峰形参数')
    if any(values[key] <= 0 for key in wavelengths if key.startswith('Lam')):
        raise ValueError('仪器波长必须为正数')
    if values.get('I(L2)/I(L1)', 0) < 0:
        raise ValueError('Kα 双线强度比不能为负数')
    return {'bank': bank, 'wavelengths': {key: values[key] for key in wavelengths}}


def save_preset(directory, source, name, conditions):
    directory = Path(directory)
    source = Path(source)
    name = name.strip()
    if not name:
        raise ValueError('请输入仪器预设名称')
    if source.suffix.lower() != '.instprm':
        raise ValueError('请选择 GSAS-II .instprm 文件')
    directory.mkdir(parents=True, exist_ok=True)
    identifier = uuid4().hex
    with TemporaryDirectory(dir=directory) as temporary:
        staged = Path(temporary) / 'preset'
        staged.mkdir()
        instrument = staged / 'instrument.instprm'
        instrument.write_bytes(source.read_bytes())
        metadata = {'id': identifier, 'name': name, 'conditions': conditions.strip(),
                    'source_file': source.name, 'sha256': sha256(instrument),
                    **inspect_instrument(instrument)}
        (staged / 'preset.json').write_text(json.dumps(metadata, ensure_ascii=False, indent=2), encoding='utf-8')
        staged.rename(directory / identifier)
    return identifier


def list_presets(directory):
    presets = {}
    for path in sorted(Path(directory).glob('*/preset.json')):
        try:
            metadata = json.loads(path.read_text(encoding='utf-8'))
            if metadata['id'] == path.parent.name and isinstance(metadata['name'], str):
                presets[metadata['id']] = metadata
        except (OSError, ValueError, KeyError, TypeError):
            continue
    return presets


def wavelength_warning(profile, measured):
    if not measured:
        return ''
    first = profile.get('Lam1', profile.get('Lam'))
    expected = measured.get('Lam1', measured.get('Lam'))
    second = profile.get('Lam2') if profile.get('I(L2)/I(L1)', 0) > 0 else None
    measured_second = measured.get('Lam2')
    # Allow rounding of lab Cu K-alpha wavelengths, but flag a different source
    # or a single/doublet discrepancy for operator review.
    if (abs(first - expected) > .001 or (second is None) != (measured_second is None)
            or (second is not None and abs(second - measured_second) > .001)):
        return '仪器文件波长与衍射谱记录不同，请核对仪器、光源和扫描条件'
    return ''

