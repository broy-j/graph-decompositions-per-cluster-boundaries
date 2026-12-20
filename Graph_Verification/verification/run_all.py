"""Run the eight finite checks using Python 3.11+ and the standard library."""
import json
from pathlib import Path
import subprocess
import sys

ROOT = Path(__file__).resolve().parent
TIMERS = {'started_utc', 'finished_utc', 'wall_seconds', 'elapsed_seconds'}

def main():
    expected = json.loads((ROOT / 'expected.json').read_text(encoding='utf-8'))
    if len(expected) != 8 or set(expected) != {p.stem for p in ROOT.glob('verify_*.py')}:
        raise SystemExit('Check that all eight verification scripts are present.')
    for name, baseline in expected.items():
        print('Running', name, flush=True)
        output = subprocess.check_output([sys.executable, '-I', str(ROOT / (name + '.py'))], text=True)
        result = {k: v for k, v in json.loads(output).items() if k not in TIMERS}
        if result != baseline:
            raise SystemExit(f'{name} disagrees with expected.json\n{output}')
        print('PASS', name, flush=True)
    print('All eight finite checks passed.')

if __name__ == '__main__':
    main()
