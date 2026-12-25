"""lab-skills SCRIPT [ARGS ...]: run one analysis script, e.g. lab-skills gel_quant config.yaml"""
import os
import runpy
import sys

from . import SCRIPTS, script_path


def main():
    usage = f'usage: lab-skills SCRIPT [ARGS ...]\nscripts: {", ".join(SCRIPTS)}'
    if len(sys.argv) <= 1:
        print(usage, file=sys.stderr)
        sys.exit(2)
    raw_arg = sys.argv[1]
    if raw_arg in ('-h', '--help'):
        print(usage)
        sys.exit(0)
    if raw_arg.startswith('-'):
        print(f'error: unknown option {raw_arg!r}\n{usage}', file=sys.stderr)
        sys.exit(2)
    name = raw_arg.replace('-', '_')
    if name not in SCRIPTS:
        print(f'error: unknown script {raw_arg!r}\n{usage}', file=sys.stderr)
        sys.exit(2)
    path = script_path(name)
    sys.argv = [path] + sys.argv[2:]
    sys.path.insert(0, os.path.dirname(path))       # as python3 path/to/script.py would do
    runpy.run_path(path, run_name='__main__')


def main_batch_qc():
    path = script_path('batch_qc_summary')
    sys.argv = [path] + sys.argv[1:]
    sys.path.insert(0, os.path.dirname(path))
    runpy.run_path(path, run_name='__main__')


def main_repro_manifest():
    path = script_path('repro_manifest')
    sys.argv = [path] + sys.argv[1:]
    sys.path.insert(0, os.path.dirname(path))
    runpy.run_path(path, run_name='__main__')


def main_export_handoff():
    path = script_path('export_handoff')
    sys.argv = [path] + sys.argv[1:]
    sys.path.insert(0, os.path.dirname(path))
    runpy.run_path(path, run_name='__main__')


if __name__ == '__main__':
    main()
