import argparse
import gzip
import io
import json
import re
from pathlib import Path

import numpy as np


def require(flag, message):
    if not flag:
        raise ValueError(message)


def parse(stream):
    rows = []
    token = re.compile(rb'(?:0|-?[1-9][0-9]?)\Z')
    for line in stream:
        require(len(line) <= 90 and len(rows) < 8358, 'unexpected file size or count')
        fields = line.split()
        require(len(fields) == 20 and all(token.fullmatch(field) for field in fields), 'invalid width or integer')
        coordinates = tuple(int(field) for field in fields)
        require(all(-24 <= number <= 24 for number in coordinates), 'out of range')
        rows.append(coordinates)
    require(len(rows) == 8358, 'incorrect point count')
    require(len(set(rows)) == 8358, 'duplicate point')
    return np.array(rows, dtype=np.int32)


def modular_rank(matrix):
    reduced = matrix.copy() % 13
    rank = 0
    for col in range(18):
        possible = np.flatnonzero(reduced[rank:,col])
        if not len(possible):
            continue
        pivot = rank+int(possible[0])
        reduced[[rank,pivot]] = reduced[[pivot,rank]]
        basis = reduced[rank]*pow(int(reduced[rank,col]),-1,13)%13
        reduced[rank+1:] = (reduced[rank+1:]-reduced[rank+1:,col,None]*basis)%13
        rank += 1
    return rank


def check(rows):
    real = np.column_stack((rows[:,:17], 3*rows[:,19]))
    radical = np.column_stack((np.zeros((len(rows),16),dtype=np.int32),rows[:,18],rows[:,17]))
    require(np.all((real**2+3*radical**2).sum(1) == 576) and np.all((real*radical).sum(1) == 0), 'nonunit after normalization')
    require(modular_rank(real+4*radical) == 18, 'rank below eighteen')
    pairs = contacts = opposites = 0
    cuts = (0,4320,4326,5094,8166,8358)
    census = np.zeros((5,5), dtype=np.int64)
    for start in range(0,8358,96):
        stop = min(start+96,8358)
        rational = real[start:stop]@real[:stop].T + 3*radical[start:stop,-2:]@radical[:stop,-2:].T
        irrational = real[start:stop,-2:]@radical[:stop,-2:].T + radical[start:stop,-2:]@real[:stop,-2:].T
        room = 288-rational
        safe = np.where(irrational>0,(room>=0)&(room**2>=3*irrational**2),
                        np.where(irrational==0,room>=0,(room>=0)|(room**2<=3*irrational**2)))
        lower = np.arange(stop)[None,:] < np.arange(start,stop)[:,None]
        require(np.all(safe[lower]), 'forbidden distinct pair')
        pairs += int(lower.sum())
        touching = (room==0)&(irrational==0)&lower
        contacts += int(touching.sum())
        for block, (left, right) in enumerate(zip(cuts, cuts[1:])):
            begin, end = max(left,start), min(right,stop)
            if begin < end:
                for other in range(block+1):
                    census[block,other] += touching[begin-start:end-start,cuts[other]:cuts[other+1]].sum()
        opposites += int(((rational==-576)&(irrational==0)&lower).sum())
    require((pairs,contacts,opposites) == (34923903,1625478,3699), 'unexpected exact census')
    require(census[np.tril_indices(5)].tolist() == [604800,0,6,184320,0,9216,
            414720,0,24576,331776,46080,0,3072,6144,768], 'unexpected block contact counts')
    return dict(status='EXACT_WITNESS_PASS',count=8358,dimension=18,rank=18,pairs=pairs,contacts=contacts,
                antipodal_pairs=opposites,squared_norm=576,maximum_distinct_product=288)


def controls(rows, raw):
    first, remainder = raw.split(b'\n',1)
    for broken in (raw+first+b'\n', remainder, b'0.25 '+first.partition(b' ')[2]+b'\n'+remainder,
                   b'25 '+first.partition(b' ')[2]+b'\n'+remainder, first+b' 0\n'+remainder,
                   remainder.split(b'\n',1)[0]+b'\n'+remainder):
        try:
            parse(io.BytesIO(broken))
        except ValueError:
            continue
        raise ValueError('bad file accepted')
    for failure in ('norm','pair'):
        broken = rows.copy()
        if failure == 'norm':
            broken[-1,0] += 1
        else:
            broken[-1] = broken[-2]
            broken[-1,np.flatnonzero(broken[-1,:16])[0]] *= -1
        try:
            check(broken)
        except ValueError as error:
            expected = 'nonunit after normalization' if failure == 'norm' else 'forbidden distinct pair'
            require(str(error) == expected, 'negative control failed at wrong assertion')
            continue
        raise ValueError('bad points accepted')
    return 8


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('path', nargs='?', type=Path, default=Path(__file__).with_name('points.txt.gz'))
    parser.add_argument('--controls', action='store_true')
    options = parser.parse_args()
    with gzip.open(options.path,'rb') as input_file:
        data = input_file.read(800001)
    require(len(data) <= 800000, 'oversized input')
    points = parse(io.BytesIO(data))
    receipt = check(points)
    if options.controls:
        receipt['negative_controls'] = controls(points,data)
    print(json.dumps(receipt))
