"""lab-skills SCRIPT [ARGS ...]: run one analysis script, e.g. lab-skills gel_quant config.yaml"""
import os
import runpy
import sys

from . import SCRIPTS, script_path


def main():
    name = sys.argv[1].replace('-', '_') if len(sys.argv) > 1 else ''
    if name not in SCRIPTS:
        sys.exit(f'usage: lab-skills SCRIPT [ARGS ...]\nscripts: {", ".join(SCRIPTS)}')
    path = script_path(name)
    sys.argv = [path] + sys.argv[2:]
    sys.path.insert(0, os.path.dirname(path))       # as python3 path/to/script.py would do
    runpy.run_path(path, run_name='__main__')


def main_batch_qc():
    path = script_path('batch_qc_summary')
    sys.argv = [path] + sys.argv[1:]
    sys.path.insert(0, os.path.dirname(path))
    runpy.run_path(path, run_name='__main__')


if __name__ == '__main__':
    main()
