"""Rebuild the two-chart certificate from the fixed sign and shoulder laws."""
from collections import Counter
import gzip
import itertools
import json
from pathlib import Path

import numpy as np

def require(condition, message):
    if not condition:
        raise ValueError(message)


def mask(indices):
    return sum(1 << index for index in indices)


def bits(word, length=16):
    return [index for index in range(length) if word >> index & 1]


def parity(word):
    return word.bit_count() % 2


def affine(slope, offset, length):
    return mask(index for index in range(length) if parity(index & slope) ^ offset)


def geometry():
    octads = {affine(slope, offset, 16) for slope in range(1, 16) for offset in range(2)}
    index = lambda base, side: (base // 2) * 4 + 2 * side + base % 2
    blocks = {mask(index(base, side) for base in pair for side in range(2))
              for pair in itertools.combinations(range(8), 2)}
    for four in itertools.combinations(range(8), 4):
        if four[0] ^ four[1] ^ four[2] ^ four[3]:
            continue
        for pattern in range(16):
            if parity(pattern):
                blocks.add(mask(index(base, pattern >> offset & 1) for offset, base in enumerate(four)))
    return octads, sorted(blocks)


def validate_supports(octads, blocks):
    triples = Counter(triple for block in blocks for triple in itertools.combinations(bits(block), 3))
    require(len(blocks) == 140 and len(triples) == 560 and set(triples.values()) == {1}, 'not a quadruple system')
    free = {support for positions in itertools.combinations(range(16), 8) for support in [mask(positions)]
            if all(block & support != block for block in blocks)}
    require(free == {affine(slope, offset, 16) for slope in range(16) if slope & 2 for offset in range(2)}, 'free octads')
    through = [[block for block in blocks if block >> heavy & 1] for heavy in range(16)]
    heavy_points = {}
    for positions in itertools.combinations(range(16), 9):
        support = mask(positions)
        for heavy in positions:
            if not any(block & support == block for block in through[heavy]):
                require(support not in heavy_points, 'two heavy indices')
                heavy_points[support] = heavy
    require(set(heavy_points) == {octad | (1 << extra) for octad in octads for extra in bits(65535 ^ octad)}, 'nine-coordinate supports')
    require(len(free) == 16 and len(heavy_points) == 240, 'support totals')
    return free, heavy_points


def make_code(rule, punctured):
    code = set()
    for label, word in enumerate(punctured):
        for first in range(256):
            if parity(first) == (rule >> label & 1):
                code.add(mask(2 * base + side for base in range(8) for side in range(2)
                              if (first ^ (word if side else 0)) >> base & 1))
    return code


def shoulder_pool(code, reference, heavy_points):
    candidates, slots = [], []
    for support, heavy in sorted(heavy_points.items()):
        present = {word & support for word in code}
        old = {word & support for word in reference}
        require(old <= present, 'reference does not dominate')
        positions = bits(support)
        for pattern in range(512):
            sign_mask = mask(positions[offset] for offset in bits(pattern, 9))
            if sign_mask in present:
                continue
            head = np.zeros(16, dtype=np.int8)
            head[positions] = 1
            head[bits(sign_mask)] = -1
            head[heavy] *= 2
            candidates.append(head)
            slots.append(2 * heavy + (head[heavy] < 0))
    return np.asarray(candidates), np.asarray(slots)


HEX = np.array([(2, 0), (1, 1), (-1, 1), (-2, 0), (-1, -1), (1, -1)], dtype=np.int16)


def assemble(blocks, code, layers):
    rows = []
    for pos, sign in itertools.product(range(16), (-24, 24)):
        row = [0] * 18
        row[pos] = sign
        rows.append(row)
    for block in blocks:
        for pattern in range(16):
            row = [0] * 18
            for offset, pos in enumerate(bits(block)):
                row[pos] = 12 * (1 - 2 * (pattern >> offset & 1))
            rows.append(row)
    rows.extend([6 * (1 - 2 * (word >> pos & 1)) for pos in range(16)] + [0, 0] for word in sorted(code))
    rows.extend([0] * 16 + list(12 * direction) for direction in HEX)
    rows.extend(list(8 * signs) + list(4 * HEX[layer]) for layer, signs_list in enumerate(layers) for signs in signs_list)
    return np.array(rows, dtype=np.int16)


def mark(law, slope):
    return (law % 4) ^ slope ^ (slope >> 1 if law < 4 else (slope << 1 & 3))


def inventory(background=0):
    octads, blocks = geometry()
    _, heavies = validate_supports(octads, blocks)
    punctured = [affine(label % 8, label // 8, 8) for label in range(16)]
    reference = make_code(65535 * background, punctured)
    switched = make_code((65535 * background) ^ 1, punctured)
    candidates, slots = shoulder_pool(switched, reference, heavies)
    return candidates, slots


def local_prices(candidates):
    result = np.empty((8, 4, 2, 2, len(candidates)), dtype=np.int8)
    for slope, intercept in itertools.product(range(4), range(2)):
        support = 2 * slope + intercept
        first = [4 * base + 2 * (parity(slope & base) ^ intercept) for base in range(4)]
        left, right = candidates[:, first], candidates[:, np.array(first) + 1]
        for marked, opposite in itertools.product(range(4), range(2)):
            relative = np.array([1-2*((base == marked) ^ opposite) for base in range(4)], dtype=np.int8)
            coefficients = left + relative * right
            absolute = np.abs(coefficients)
            peak = absolute.sum(axis=1, dtype=np.int8)
            loss = 2 * absolute.min(axis=1)
            best = (coefficients < 0).sum(axis=1, dtype=np.int8) % 2
            for orientation in range(2):
                result[support, marked, opposite, orientation] = peak - loss * (best != orientation)
    return result


def bounds(prices, law):
    groups = np.stack([prices[support, mark(law, support // 2)] for support in range(8)])
    return groups.min(axis=2).max(axis=(0, 1)), groups.max(axis=(0, 1, 2))


def splits(candidates, slots, maxima, colour_pair, partition):
    weights = np.array([1 << index for index in range(16)], dtype=np.int32)
    light_masks = (np.abs(candidates) == 1) @ weights
    variables = []
    for light in (partition, 65535 ^ partition):
        for even in range(0, 16, 2):
            if light >> even & 1:
                continue
            eligible = ((slots == 2 * even) & (light_masks == light) &
                        (maxima[colour_pair[0]] <= 4) & (maxima[colour_pair[1]] <= 4))
            heads = candidates[eligible].copy()
            heads[:, even] = 0
            require(len(heads) == 32, 'not a full pair-cell')
            gram = heads @ heads.T
            unseen = set(range(len(heads)))
            while unseen:
                bits = {min(unseen): 0}
                fringe = list(bits)
                while fringe:
                    here = fringe.pop()
                    for there in np.flatnonzero(gram[here] == 4):
                        there = int(there)
                        if there in bits:
                            require(bits[there] != bits[here], 'odd two-error sign cycle')
                        else:
                            bits[there] = 1 - bits[here]
                            fringe.append(there)
                unseen -= bits.keys()
                options = []
                for flip in range(2):
                    rows = []
                    for index, side in bits.items():
                        for sign in (-2, 2):
                            row = heads[index].copy()
                            row[even + (side ^ flip)] = sign
                            rows.append(row)
                    options.append(np.array(rows))
                variables.append(options)
    return variables


def assemble_banks():
    candidates, slots = inventory()
    prices = local_prices(candidates)
    maxima = np.stack([bounds(prices, law)[1] for law in range(4)])
    partitions = {1: 0xff00, 2: 0xf0f0, 3: 0x0ff0}
    vertices = [0, 1, 3, 0]
    banksets = []
    for left, right in zip(vertices, vertices[1:]):
        banksets.append(splits(candidates, slots, maxima, (left, right), partitions[left ^ right]))
    return banksets


TRANSLATES = [0, 1, 3, 0, 1, 3]


def chart(layer, second, linear=0, constant=None, translate=None):
    translate = TRANSLATES[layer] if translate is None else translate
    constant = (layer // 3) if constant is None else constant
    words = []
    for slope, intercept in itertools.product(range(4), range(2)):
        if not second:
            marked = mark(translate, slope)
            orientation = parity(slope & mark(0, slope)) ^ parity(linear & slope) ^ constant
        else:
            marked = mark(4 + translate, slope) ^ linear
            orientation = 1 ^ constant ^ parity(slope & translate) ^ intercept
        for opposite, first in itertools.product(range(2), range(16)):
            if parity(first) != orientation:
                continue
            word = np.zeros(16, dtype=np.int8)
            for base, side in itertools.product(range(4), range(2)):
                graph = parity(base & slope) ^ intercept
                pos = 4 * base + ((2 * side + (graph ^ side)) if second else 2 * graph + side)
                exponent = (first >> base & 1) ^ (side & ((base == marked) ^ opposite))
                word[pos] = 1 - 2 * exponent
            words.append(word)
    return np.array(words)


def price_extra(banksets, layer, words):
    thresholds = [4, 6, 7, 7, 6, 4]
    variables = []
    for bank in range(6):
        for choices in banksets[bank % 3]:
            variables.append(np.stack([(words @ choice.T).max(axis=1) > thresholds[(bank-layer) % 6]
                                       for choice in choices]))
    blocked = np.array(variables)
    admissible = ~np.any(blocked[:,0] & blocked[:,1], axis=0)
    return blocked, admissible


SHOULDER_TAILS = np.array([(6, 2), (0, 4), (-6, 2), (-6, -2), (0, -4), (6, -2)], dtype=np.int16)


def generate(specification, linear):
    keys = ('sector_translates', 'sector_linear_terms', 'sector_constants', 'shoulder_component_masks')
    require(type(specification) is dict and set(specification) == set(keys), 'witness keys')
    for key, limit in zip(keys, (4, 4, 2, 65536), strict=True):
        field = specification[key]
        require(type(field) is list and len(field) == 6 and all(type(value) is int and 0 <= value < limit for value in field), 'witness field')
    require(specification[keys[0]] == TRANSLATES, 'shoulder basis cycle')
    banks = assemble_banks()
    first, extra, shoulders = [], [], []
    bits = np.array([[number >> index & 1 for index in range(16)] for number in specification[keys[3]]]).ravel()
    for layer in range(6):
        args = specification[keys[1]][layer], specification[keys[2]][layer], specification[keys[0]][layer]
        first.append(chart(layer, False, *args))
        words = chart(layer, True, *args)
        if linear:
            restrictions, _ = price_extra(banks, layer, words)
            words = words[~restrictions[np.arange(96), bits].any(0)]
            extra.append(np.column_stack((8 * words, np.tile(4 * HEX[layer], (len(words), 1)), np.zeros((len(words), 2), int))))
        rows = np.concatenate([choice[bits[layer * 16 + index]] for index, choice in enumerate(banks[layer % 3])])
        shoulders.append(np.column_stack((6 * rows, np.zeros((len(rows), 2), int), np.tile(SHOULDER_TAILS[layer], (len(rows), 1)))))
    _, blocks = geometry()
    punctured = [affine(label % 8, label // 8, 8) for label in range(16)]
    old = assemble(blocks, make_code(0 if linear else 1, punctured), first)
    rational = np.column_stack((old, np.zeros((len(old), 2), dtype=int)))
    return np.vstack([rational, *shoulders, *extra]).astype(np.int16)


if __name__ == '__main__':
    from check import parse

    directory = Path(__file__).resolve().parent
    parameters = json.loads((directory / 'witness.json').read_text())
    rebuilt = generate(parameters, True)
    with gzip.open(directory / 'points.txt.gz', 'rb') as stream:
        require(np.array_equal(rebuilt, parse(stream)), 'coordinate mismatch')
    print('PASS: all 8358 two-chart rows reproduced in certificate order')
