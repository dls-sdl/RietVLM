"""Assemble a clean Windows x64 release from a locked Conda prefix."""
from argparse import ArgumentParser
import hashlib
import json
import os
from pathlib import Path
import shutil
from subprocess import run
from tempfile import TemporaryDirectory
from zipfile import ZIP_DEFLATED, ZipFile

import conda_pack


APP_ROOT=Path(__file__).resolve().parents[1]
GSAS_COMMIT='7dd14c083ab55bb89cc10326d87a5de4c31acd5a'
NATIVE_COMMIT='9d6852c7ed04b32c3034cfb77acfe2d8708cbf79'


def copy_release_tree(source,destination):
    shutil.copytree(source,destination,ignore=shutil.ignore_patterns('__pycache__','*.pyc'))


def main():
    parser=ArgumentParser(description=__doc__)
    for name in ('runtime','gsas_repo','native_binaries','package_cache','stage','output'):
        parser.add_argument('--'+name.replace('_','-'),type=Path,required=True)
    args=parser.parse_args()
    stage=args.stage.resolve()
    if stage.exists() or args.output.exists():
        parser.error('stage and output must be new paths')
    runtime=args.runtime.resolve()
    metadata=[json.loads(file.read_text(encoding='utf-8')) for file in sorted((runtime/'conda-meta').glob('*.json'))]
    expected=(APP_ROOT/'packaging'/'runtime-win-x64.lock').read_text(encoding='utf-8').splitlines()[1:]
    found={record['url']+'#'+record['md5'] for record in metadata}
    if found!=set(expected):
        parser.error('the supplied Conda prefix does not match the runtime lock')
    if NATIVE_COMMIT not in (args.native_binaries/'GSASIIversion.txt').read_text():
        parser.error('the GSAS-II native build does not match the specified source revision')

    stage.mkdir(parents=True)
    for src in APP_ROOT.iterdir():
        if src.is_file() and (src.suffix in {'.py','.txt','.md','.cs'} or src.name=='.gitignore'):
            shutil.copy2(src,stage/src.name)
    for name in ('examples','_embedded_html','packaging'):
        copy_release_tree(APP_ROOT/name,stage/name)

    tool=Path(os.environ['WINDIR'])/'Microsoft.NET'/'Framework64'/'v4.0.30319'/'csc.exe'
    run([str(tool),'/nologo','/target:winexe','/codepage:65001','/r:System.Windows.Forms.dll',
         '/out:RietVLM.exe','Launcher.cs'],cwd=stage,check=True)
    with TemporaryDirectory(dir=stage.parent) as temp:
        packed=Path(temp)/'runtime.zip'
        conda_pack.pack(prefix=str(runtime),output=str(packed),format='zip',verbose=False)
        with ZipFile(packed) as archive:
            if 'Scripts/conda-unpack-script.py' not in archive.namelist():
                raise RuntimeError('Conda runtime is missing its relocation script')
            archive.extractall(stage/'runtime')

    engine=stage/'vendor'/'GSAS-II'
    engine.mkdir(parents=True)
    third_party=stage/'third_party'
    third_party.mkdir()
    engine_archive=third_party/'GSAS-II-library-source.zip'
    native_archive=third_party/'GSAS-II-native-source.zip'
    for revision,archive in ((GSAS_COMMIT,engine_archive),(NATIVE_COMMIT,native_archive)):
        run(['git','-C',str(args.gsas_repo),'archive','--format=zip','-o',str(archive),revision],check=True)
    with ZipFile(engine_archive) as archive:
        archive.extractall(engine)
    native=engine/'GSASII-bin'/'win_64_p3.13_n2.2'
    copy_release_tree(args.native_binaries,native)
    shutil.copy2(engine/'LICENSE',third_party/'GSAS-II-LICENSE.txt')
    pack_info=Path(conda_pack.__file__).resolve().parent.parent/'conda_pack-0.9.2.dist-info'/'licenses'
    if pack_info.is_dir():
        copy_release_tree(pack_info,third_party/'conda-pack')
    for record in metadata:
        package=record['name']+'-'+record['version']+'-'+record['build']
        info=args.package_cache/package/'info'
        for name in ('licenses','recipe'):
            if (info/name).is_dir():
                license_root=third_party/'runtime'/record['name']
                copy_release_tree(info/name,license_root/name)
    manifest={'gsasii_commit':GSAS_COMMIT,'gsasii_native_commit':NATIVE_COMMIT,
              'gsasii_native_files':{path.name:hashlib.sha256(path.read_bytes()).hexdigest()
                                    for path in native.iterdir() if path.is_file()},
              'conda_packages':[{key:record.get(key) for key in ('name','version','build','subdir','license','sha256','url')}
                                for record in metadata]}
    (third_party/'manifest.json').write_text(json.dumps(manifest,indent=2)+'\n',encoding='utf-8')
    (third_party/'NOTICE.txt').write_text(
        'This product includes software produced by UChicago Argonne, LLC\n'
        'under Contract No. DE-AC02-06CH11357 with the Department of Energy.\n\n'
        'GSAS-II licenses and corresponding revisions are included here.\n'
        'Conda packages, reference URLs and checksums are listed in manifest.json.\n'
        'TkinterWeb notices are in _embedded_html/*.dist-info.\n',
        encoding='utf-8')
    args.output.parent.mkdir(parents=True,exist_ok=True)
    with ZipFile(args.output,'x',compression=ZIP_DEFLATED,compresslevel=4) as release:
        for path in stage.rglob('*'):
            if path.is_file():
                release.write(path,path.relative_to(stage).as_posix())


if __name__=='__main__':
    main()
