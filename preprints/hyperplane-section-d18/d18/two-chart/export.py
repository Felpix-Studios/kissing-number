"""Print the physical two-chart rays in the shared C++ checker's format."""
import gzip
from pathlib import Path

from check import parse


def coordinate(integer, radical):
    if radical == 0:
        return str(integer)
    if integer != 0:
        raise ValueError('unexpected mixed tail coordinate')
    return f'{radical}*sqrt(3)'


with gzip.open(Path(__file__).with_name('points.txt.gz'), 'rb') as stream:
    points = parse(stream)
print('dimension 18\npoints 8358')
for row in points:
    first, second, radical_first, integer_second = map(int, row[-4:])
    tail = [coordinate(first, radical_first), coordinate(3 * integer_second, second)]
    print('extra ' + ','.join([*map(str, row[:16]), *tail]))
