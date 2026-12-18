"""Verify the census, rational certificate, sharpness, finite corrections, equality support and cross-checks."""
from fractions import Fraction
from hashlib import sha256
from pathlib import Path
import json
import os
import subprocess
import sys

import numpy as np


def verify_shared_words(root):
    """Tie the equality probabilities to the actual representatives used in recognition."""
    law = json.loads((root / 'equality' / 'law.json').read_text())
    positive = {i: Fraction(m, law['den']) for i, m in
                zip(law['indices'], law['balanced_masses'], strict=True) if m}
    words = json.loads((root / 'recognition' / 'partitions22.json').read_text())
    assert set(positive) == {int(i) for i in words}
    hosts = np.fromfile(root / 'certificate' / 'hosts.u64', '<u8').reshape(-1, 2)
    for i, mass in positive.items():
        row = words[str(i)]
        assert Fraction(row['mass']) == mass
        representative = int(hosts[i, 0]) | (int(hosts[i, 1]) << 64)
        assert representative == int(row['signature'], 16)
    print('PASS equality and recognition use the same 22 weighted words.', flush=True)


def main():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled.')
    root = Path(__file__).resolve().parent
    manifest = json.loads((root / 'SHA256.json').read_text())
    for name, digest in manifest.items():
        assert sha256((root / name).read_bytes()).hexdigest() == digest, name
    env = dict(os.environ, OPENBLAS_NUM_THREADS='1')
    python = [sys.executable, '-u']
    subprocess.run([*python, 'verify_all_sharp.py'], cwd=root / 'certificate', env=env, check=True)
    for folder, args, reference in [
            (root, ['equality_support.py', str(root / 'certificate')], 'equality/support_receipt.txt'),
            (root / 'equality', ['verify_equality.py', str(root / 'certificate')], 'equality/receipt.json'),
            (root / 'recognition', ['check_local9.py'], 'recognition/verified.txt')]:
        replay = subprocess.run([*python, *args], cwd=folder, env=env, check=True,
                                stdout=subprocess.PIPE, text=True).stdout
        print(replay, end='', flush=True)
        saved = (root / reference).read_text()
        if reference.endswith('.json'):
            assert json.loads(replay) == json.loads(saved), reference
        else:
            assert replay.strip() == saved.strip(), reference
    verify_shared_words(root)
    from check_reconstruction import verify as verify_reconstruction
    verify_reconstruction(root)

    # Pool each kernel on the equality law, then repeat the calculation
    # directly on independent side and cross bits for seven labelled points.
    from collision_limit_checker import coefficient as from_eight_law
    from collision_independent import coefficient as from_seven_model
    collision = from_eight_law(root)
    assert collision == from_seven_model(root)
    saved_collision = json.loads((root / 'collision_receipt.json').read_text())
    assert [str(value) for value in collision] == saved_collision
    total = sum(collision)
    ceiling = -((-total.numerator * 10**6) // total.denominator)
    assert ceiling == 752427
    print(f'PASS both exact first-collision computations: {float(total):.15f}, '
          f'millionth ceiling {ceiling}.', flush=True)
    print('PASS all journal supplement checks.', flush=True)


if __name__ == '__main__':
    main()
