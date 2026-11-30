# -*- coding: utf-8 -*-

from pathlib import Path
import shutil


class Module:
    def __init__(self, path, module_name='mesa_pd'):
        """Propery of a data strcuture

        Parameters
        ----------
        path : str
           path to the root waLBerla folder
        module_name : str
           name of the generated module
        """

        path = Path(path).resolve()
        module_root = path / 'lib' / module_name
        self.context = {
            'path': path,
            'name': module_name,
            'module_root': module_root,
            # public headers; translation units go to 'src_path'
            'module_path': module_root / 'include' / module_name,
            'src_path': module_root / 'src',
            'test_path': module_root / 'tests',
            'enableOpenMP': False
        }

        self.components = []

    def add(self, component):
        self.components.append(component)
        return component

    def enable_openmp(self, enabled):
        self.context['enableOpenMP'] = enabled

    def rename(self):
        codegen_path = self.context['module_root'] / 'codegen'
        for filename in (f for f in self.context['module_root'].glob('**/*')
                         if f.is_file() and codegen_path not in f.parents):
            filedata = None
            # print(f'renaming module name: {filename}')
            with open(filename, encoding="utf-8") as fin:
                filedata = fin.read()

            filedata = filedata.replace('mesa_pd', self.context['name'])

            with open(filename, 'w', encoding="utf-8") as fout:
                fout.write(filedata)

    def generate(self, folder_check=True):
        print(f"This operation will overwrite the content of: {self.context['module_root']}")
        if (folder_check):
            answer = input("Continue? (y to confirm)")
            if (answer != "y"):
                return

        mesa_pd_folder = Path(__file__).resolve().parents[2]
        if (mesa_pd_folder != self.context['module_root']):
            if not self.context['module_root'].exists():
                self.context['module_root'].mkdir(parents=True)
            shutil.rmtree(self.context['module_root'])
            shutil.copytree(mesa_pd_folder, self.context['module_root'],
                            ignore=lambda d, _: ['codegen'] if Path(d) == mesa_pd_folder else [])
            (self.context['module_root'] / 'include' / 'mesa_pd').rename(self.context['module_path'])

        for d in self.components:
            d.generate(self.context)

        self.rename()
