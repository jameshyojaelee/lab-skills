"""lab-skills as a package. The analysis lives in skills/ and _shared/; this makes both importable.

    from lab_skills import labstyle, gel_quant
    gel_quant.run('config.yaml')
"""
import importlib
import os
import sys

__version__ = '0.1.0'

_HERE = os.path.dirname(os.path.realpath(__file__))
# installed: skills/ and _shared/ sit inside the package; checkout: next to it
ROOT = _HERE if os.path.isdir(os.path.join(_HERE, '_shared')) else os.path.dirname(_HERE)
SCRIPTS = {      # module -> skill folder
    'gel_quant': 'gel-quant', 'qpcr_quant': 'qpcr-quant', 'tapestation_qc': 'tapestation-qc',
    'library_quant': 'library-quant', 'cq_qc': 'library-quant',
    'cell_count': 'cell-count', 'cell_count_timecourse': 'cell-count', 'image_recount': 'cell-count',
}
SHARED = ('labstyle', 'osi_run')


def script_path(name):
    return os.path.join(ROOT, 'skills', SCRIPTS[name], 'scripts', name + '.py')


def __getattr__(name):
    if name not in SCRIPTS and name not in SHARED:
        raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
    folder = os.path.dirname(script_path(name)) if name in SCRIPTS else os.path.join(ROOT, '_shared')
    if folder not in sys.path:
        sys.path.append(folder)
    return importlib.import_module(name)
