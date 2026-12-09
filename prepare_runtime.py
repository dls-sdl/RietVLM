"""Initialize a private Windows runtime at its extracted location."""
import os
from pathlib import Path
import subprocess
import sys


def prepare():
    root=Path(__file__).resolve().parent
    runtime=root/'runtime'
    if Path(sys.executable).resolve().parent!=runtime:
        raise RuntimeError('启动器必须使用包内 Python。')
    if sys.version_info[:3]!=(3,13,16):
        raise RuntimeError('包内 Python 版本不匹配，请重新解压完整包。')

    stamp=runtime/'.rietvlm-prepared'
    location=os.path.normcase(str(runtime))
    if stamp.is_file():
        if stamp.read_text(encoding='utf-8')!=location:
            raise RuntimeError('完整版的解压路径已改变，请在目标目录重新解压原始 ZIP。')
        return
    patch=runtime/'Scripts'/'conda-unpack-script.py'
    if not patch.is_file():
        raise FileNotFoundError('找不到运行时初始化脚本，请重新解压完整包。')
    subprocess.run([sys.executable,'-E','-s',str(patch)],check=True)

    sys.path.insert(0,str(root/'vendor'/'GSAS-II'))
    import numpy
    import CifFile
    import pybaselines
    import spglib
    import xmltodict
    from GSASII import GSASIIscriptable
    from GSASII import GSASIIpath
    GSASIIscriptable.LoadG2fil()
    if (numpy.__version__!='2.2.6' or spglib.__version__!='2.7.0' or
            not CifFile.__file__ or not pybaselines.__file__ or
            not GSASIIpath.BinaryPathLoaded or GSASIIpath.BinaryPathFailed):
        raise RuntimeError('包内 NumPy 或 GSAS-II 数值组件校验失败。')
    temporary=stamp.with_suffix('.tmp')
    temporary.write_text(location,encoding='utf-8')
    temporary.replace(stamp)


if __name__=='__main__':
    sys.stdout.reconfigure(encoding='utf-8')
    sys.stderr.reconfigure(encoding='utf-8')
    try:
        prepare()
    except Exception as exc:
        print(f'{type(exc).__name__}: {exc}',file=sys.stderr)
        sys.exit(1)
