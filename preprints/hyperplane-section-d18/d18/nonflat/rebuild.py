"""Check the parent directions and every field of the saved member."""
from math import gcd
from pathlib import Path
import re

import numpy as np

from family import controls18
from generate import build


def direction(row):
    divisor = gcd(*row)
    return tuple(int(value) // divisor for value in row)


def coefficient(token, root):
    if token == '0':
        return 0
    match = re.fullmatch(r'(-?)(?:(\d+)\*)?sqrt\(' + str(root) + r'\)', token)
    if not match:
        raise ValueError('unexpected parent coordinate: ' + token)
    return (-1 if match[1] else 1) * int(match[2] or 1)


directory = Path(__file__).resolve().parent
parent = []
for line in (directory.parent / 'data/D18-8358-six-design.txt').read_text().splitlines():
    if line.startswith('extra '):
        fields = line[6:].split(',')
        if len(fields) != 18:
            raise ValueError('incorrect parent width')
        parent.append(direction([*map(int, fields[:16]), coefficient(fields[16], 2),
                                 coefficient(fields[17], 6)]))
old, _, _ = controls18()
if len(parent) != 8358 or len(set(parent)) != 8358 or set(parent) != set(map(direction, old)):
    raise ValueError('six-family directions do not match')
expected = build()
with np.load(directory / 'D18_nonflat_8358_exact.npz', allow_pickle=False) as archive:
    if set(archive.files) != set(expected) or any(
        not np.array_equal(archive[key], value) for key, value in expected.items()
    ):
        raise ValueError('saved member does not match the construction')
print('PASS: all 8358 parent directions and every field of the saved member match')
