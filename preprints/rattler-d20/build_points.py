"""Rebuild the exact coordinate file on stdout (Python 3.10 or later)."""

from itertools import combinations, product
from sys import stdout


def span(basis):
    words = [0]
    for generator in basis:
        words += [word ^ generator for word in words]
    return sorted(words)


def coordinates():
    basis = [715235, 359267, 176675, 87683, 42195, 24059, 8559, 7973]
    code = span(basis)
    isolated = span(basis + [3986])
    leaders = [0, 996, 1393, 1993]
    head = sorted(word ^ leader for leader in leaders for word in isolated)
    assert len(set(code)) == 256 and len(set(head)) == 2048
    assert all((word & mask).bit_count() % 2 == 0 for word in head for mask in basis)
    distances = [[min((word ^ first ^ second).bit_count() for word in isolated
                      if word ^ first ^ second) for second in leaders] for first in leaders]
    assert distances == [[7, 6, 6, 6], [6, 7, 5, 5], [6, 5, 7, 5], [6, 5, 5, 7]]
    octads = [word for word in code if word.bit_count() == 8]
    assert len(octads) == 130 and min(word.bit_count() for word in code if word) == 8
    for first, second in combinations(range(20), 2):
        for left, right in product((-2, 2), repeat=2):
            row = [0] * 20
            row[first], row[second] = left, right
            yield 8, row
    for octad in octads:
        support = [index for index in range(20) if octad >> index & 1]
        for mask in range(256):
            if mask.bit_count() % 2:
                row = [0] * 20
                for bit, index in enumerate(support):
                    row[index] = 1 - 2 * (mask >> bit & 1)
                yield 8, row
    for word in head:
        yield 20, [1 - 2 * (word >> index & 1) for index in range(20)]


if __name__ == '__main__':
    print('# Kissing configuration in dimension 20: 19448 points.')
    print('# Each row is q x_1 ... x_20; the unit point is x/sqrt(q).')
    for norm, point in coordinates():
        print(norm, *point, file=stdout)
