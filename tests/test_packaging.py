"""Scripts run from the checkout, through a symlinked skill folder and by package name; the link script fills the
right folders. Every link test uses a temporary HOME."""
import os, subprocess, sys

import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
import lab_skills

SKILLS = sorted(os.listdir(os.path.join(ROOT, 'skills')))


def test_package_and_scripts_share_one_module():
    from lab_skills import gel_quant, labstyle
    assert gel_quant.labstyle is labstyle is sys.modules['labstyle']
    assert all(os.path.isfile(lab_skills.script_path(n)) for n in lab_skills.SCRIPTS)
    with pytest.raises(AttributeError):
        lab_skills.no_such_script


def test_scripts_run_directly_and_through_a_symlink(tmp_path):
    (tmp_path / 'skills').symlink_to(os.path.join(ROOT, 'skills'))
    env = {k: v for k, v in os.environ.items() if k != 'PYTHONPATH'}
    cmds = [[os.path.join(ROOT, 'skills', 'gel-quant', 'scripts', 'gel_quant.py')],
            [str(tmp_path / 'skills' / 'cell-count' / 'scripts' / 'image_recount.py')]]
    runs = [subprocess.Popen([sys.executable, *c, '--help'], cwd=tmp_path, env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
            for c in cmds]
    for p in runs:
        out, err = p.communicate(timeout=120)
        assert p.returncode == 0 and out.startswith('usage:'), err


def test_command_line_error_is_one_json_line(tmp_path):
    (tmp_path / 'photos').mkdir(); (tmp_path / 'photos' / 'a.tif').write_bytes(b'')
    p = subprocess.run([sys.executable, '-m', 'lab_skills', 'cell_count', str(tmp_path / 'photos')], cwd=tmp_path, text=True,
                       capture_output=True, env={**os.environ, 'PYTHONPATH': ROOT})
    assert p.returncode == 1 and p.stderr.startswith('{"code": "EXPECTED_COUNTESS_CSV_NOT_IMAGES", "executed": false')
    assert len(p.stderr.splitlines()) == 1


def link(home, *args, **env):
    p = subprocess.run(['/bin/bash', os.path.join(ROOT, 'scripts', 'link_skills.sh'), *args], text=True, capture_output=True,
                       env={'HOME': str(home), 'PATH': os.environ['PATH'], **env})
    assert p.returncode == 0, p.stderr
    found = {}
    for folder, dirs, files in os.walk(home):
        links = sorted(n for n in dirs + files if os.path.islink(os.path.join(folder, n)))
        if links:
            assert all(os.path.realpath(os.path.join(folder, n)) == os.path.join(os.path.realpath(ROOT), 'skills', n) for n in links)
            found[os.path.relpath(folder, home)] = links
    return found, p.stdout


BASE = {'.claude/skills', '.codex/skills', '.agents/skills'}


def test_link_defaults_skip_clients_that_are_not_installed(tmp_path):
    found, out = link(tmp_path)
    assert set(found) == BASE and all(v == SKILLS for v in found.values())
    assert all(f'skip {c}' in out for c in ('Cursor', 'Gemini CLI', 'Antigravity', 'VS Code'))
    assert sorted(os.listdir(tmp_path)) == ['.agents', '.claude', '.codex']


@pytest.mark.parametrize('installed,extra', [
    (['.cursor'], {'.cursor/skills'}), (['.vscode'], {'.copilot/skills'}), (['.copilot'], {'.copilot/skills'}),
    (['.gemini'], {'.gemini/skills'}), (['.gemini/config'], {'.gemini/skills', '.gemini/config/skills'}),
    (['.gemini/antigravity/skills'], {'.gemini/skills', '.gemini/config/skills', '.gemini/antigravity/skills'})])
def test_link_installed_clients(tmp_path, installed, extra):
    for d in installed:
        (tmp_path / d).mkdir(parents=True)
    assert set(link(tmp_path)[0]) == BASE | extra
    assert set(link(tmp_path)[0]) == BASE | extra       # a second run changes nothing


def test_link_claude_config_dir_and_real_folders(tmp_path):
    mine = tmp_path / 'work claude' / 'skills' / 'gel-quant'
    mine.mkdir(parents=True); (mine / 'keep.txt').write_text('mine')
    found, out = link(tmp_path, CLAUDE_CONFIG_DIR=str(tmp_path / 'work claude'))
    assert set(found) == (BASE - {'.claude/skills'}) | {'work claude/skills'} and not (tmp_path / '.claude').exists()
    assert (mine / 'keep.txt').read_text() == 'mine' and 'a real folder exists' in out
    assert found['work claude/skills'] == [s for s in SKILLS if s != 'gel-quant']


def test_link_named_folder_only(tmp_path):
    assert set(link(tmp_path, str(tmp_path / 'x'))[0]) == {'x'}
