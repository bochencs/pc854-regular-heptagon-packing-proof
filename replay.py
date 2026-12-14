import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parent
SOURCE, = (ROOT / 'release').glob('LeeMarshall*') if not (ROOT / 'release/src').exists() else [ROOT / 'release']
RUNS = SOURCE / 'runs'
FIELDS = 'processed infeasible first second dual chart split stuck open'.split()
TARGET = 1.5326754446782214
MU = '[-1.1684855e-12, -1.1684853e-12]'


def read_log(path):
    return json.loads(path.read_text().splitlines()[-1])


def reference(mode, tag, region):
    path = RUNS / f'sweep_{mode}_a1/k{tag}.log'
    assert read_log(path)['region'] == region
    paths = [path]
    if 'resumed from checkpoint' in path.read_text():
        replacement = RUNS / f'sweep_{mode}_rp1/k{tag}.log'
        paths = [replacement if replacement.exists() else RUNS / f'replay_a1/{mode}_k{tag}.log']
    if mode == 'main' and tag == '38':
        paths += [RUNS / 'sweep_main_a1r/k38_resume.log']
        paths += [RUNS / f'sweep_main_a1s/k38s{index}_resume.log' for index in range(6)]
    rows = []
    for index, log in enumerate(paths):
        text = log.read_text().replace('\\', '/')
        row = read_log(log)
        assert row['region'] == region and row['target'] == TARGET and not row['stuck']
        assert row['done'] == (row['open'] == 0) == (len(paths) == 1 or index >= 2)
        assert ('env HEPT_RESUME' in text) == (index > 0)
        assert 'env HEPT_DUAL2 = 1' in text and 'env HEPT_MU = ' + MU in text
        assert ('env HEPT_CHARTS =' in text) == (mode == 'main')
        assert ('env HEPT_OBT4 =' in text) == (mode == 'obt')
        for line in text.splitlines():
            if line.startswith('sha256 '):
                name, digest = line[7:].rsplit(' ', 1)
                if Path(name).name == 'resume.npy':
                    file = RUNS / ('sweep_main_a1/open_38.npy' if index == 1 else f'sweep_main_a1s/open_38s{index-2}.npy')
                else:
                    file = SOURCE / '/'.join(name.split('/')[-2:])
                assert hashlib.sha256(file.read_bytes()).hexdigest() == digest, file
        assert row['processed'] == sum(row.get(field, 0) for field in FIELDS[1:-1])
        rows.append(row)
    totals = {field: sum(row.get(field, 0) for row in rows) for field in FIELDS[:-1]}
    assert totals['processed'] == 2 * totals['split'] + 1, (mode, tag, totals)
    return dict(totals, done=True, open=0)


def jobs():
    for mode in ['main', 'obt']:
        for index in range(45):
            split = mode == 'main' and index == 39
            for part in range(10 if split else 1):
                tag = str(index) + (chr(97 + part) if split else '')
                start = (20 * index + 2 * part) / 1000 if index else -1e-12
                end = (20 * index + 2 * part + (2 if split else 20)) / 1000 if index < 44 else 0.8975979010266552
                lower = [1.8019377358048, 0, 1.2] if mode == 'main' else [2.548, 0, 0.8]
                region = dict(lo=lower + [start, -1e-12, -1e-12], hi=[4., 2., 3.5, end] + [0.8975979010266552]*2)
                yield mode, tag, region, reference(mode, tag, region)
