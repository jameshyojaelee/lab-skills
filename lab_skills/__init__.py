"""lab-skills as a package. The analysis lives in skills/ and _shared/; this makes both importable.

    from lab_skills import labstyle, gel_quant, batch_qc_summary
    gel_quant.run('config.yaml')
"""
import importlib
import os
import sys

__version__ = '0.1.0'

_HERE = os.path.dirname(os.path.realpath(__file__))
# installed: skills/ and _shared/ sit inside the package; checkout: next to it
ROOT = _HERE if os.path.isdir(os.path.join(_HERE, '_shared')) else os.path.dirname(_HERE)
SCRIPTS = {      # module -> skill folder (None = shared CLI script in _shared/)
    'gel_quant': 'gel-quant', 'qpcr_quant': 'qpcr-quant', 'tapestation_qc': 'tapestation-qc',
    'library_quant': 'library-quant', 'cq_qc': 'library-quant',
    'cell_count': 'cell-count', 'cell_count_timecourse': 'cell-count', 'image_recount': 'cell-count',
    'batch_qc_summary': None, 'repro_manifest': None, 'export_handoff': None,
}
_SHARED_ALIASES = {'export_handoff': 'osi_handoff'}
SHARED = ('labstyle', 'osi_run', 'batch_qc_summary', 'repro_manifest', 'osi_handoff')


def script_path(name):
    skill = SCRIPTS[name]
    if skill is None:
        mod = _SHARED_ALIASES.get(name, name)
        return os.path.join(ROOT, '_shared', mod + '.py')
    return os.path.join(ROOT, 'skills', skill, 'scripts', name + '.py')


def __getattr__(name):
    if name not in SCRIPTS and name not in SHARED:
        raise AttributeError(f'module {__name__!r} has no attribute {name!r}')
    folder = os.path.dirname(script_path(name)) if name in SCRIPTS else os.path.join(ROOT, '_shared')
    if folder not in sys.path:
        sys.path.append(folder)
    return importlib.import_module(_SHARED_ALIASES.get(name, name))
