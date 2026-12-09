"""Numbering contract for the CIF snapshots in a refinement job."""
import re


MAX_PHASES = 8


def ordered_cifs(folder):
    indexed = []
    for path in folder.iterdir():
        match = re.fullmatch(r'phase([0-9]+)\.cif', path.name, re.IGNORECASE)
        if match and path.is_file():
            indexed.append((int(match[1]), path))
    indexed.sort(key=lambda item: item[0])
    if not 1 <= len(indexed) <= MAX_PHASES:
        raise ValueError(f'请提供 1–{MAX_PHASES} 个物相 CIF')
    if [index for index, _ in indexed] != list(range(1, len(indexed) + 1)):
        raise ValueError('物相 CIF 需从 phase1.cif 开始连续编号')
    return [path for _, path in indexed]
