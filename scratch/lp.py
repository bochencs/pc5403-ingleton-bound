import itertools
import json
import math
import time
import warnings
from fractions import Fraction
from functools import lru_cache
from pathlib import Path

import numpy as np
from scipy.optimize import linprog, OptimizeWarning
from scipy.sparse import coo_matrix

CHANG = [(10, 5), (12, 35), (2, 117), (2, 372)]
ING = {1:-1, 2:-1, 3:1, 5:1, 6:1, 7:-1, 9:1, 10:1, 11:-1, 12:-1}
GROUP = list(itertools.product(range(2), (0, 1)))


def bits(mask):
    return [index for index in range(mask.bit_length()) if mask >> index & 1]


def perm(mask, group):
    return (mask & ~15) | sum(1 << (index ^ group[index // 2]) for index in bits(mask & 15))


def subsets(mask):
    part = mask
    while part:
        yield part
        part = (part - 1) & mask
    yield 0


@lru_cache(None)
def shannon(count):
    full = (1 << count) - 1
    units = [1 << index for index in range(count)]
    rows = [(('entropy', unit, full ^ unit), (full, 0, full ^ unit, 0)) for unit in units]
    for left, right in itertools.combinations(units, 2):
        for base in subsets(full ^ left ^ right):
            rows.append((('mutual', left, right, base), (left | base, right | base, left | right | base, base)))
    return rows


def copy_rows(program):
    count = 4
    rows = []
    for step, (source, given) in enumerate(program):
        old = (1 << count) - 1
        if not source or source & given or (source | given) > old:
            raise ValueError(program)
        size = 1 << source.bit_count()
        fresh = (size - 1) << count
        rows.append((('independence', step), (fresh | given, old, fresh | old, given)))
        parts = [sum(1 << bits(source)[index] for index in bits(part)) for part in range(size)]
        for right, left in itertools.combinations(range(size), 2):
            for base in subsets(given):
                rows.append((('exchange', step, left, right, base),
                             (parts[left] | (right << count) | base, 0, parts[right] | (left << count) | base, 0)))
        count += source.bit_count()
    return count, rows


def solve(programs, fixed=None, limit=120):
    start = time.monotonic()
    original = [min(perm(mask, group) for group in GROUP) for mask in range(16)]
    width = 16
    inequalities, equalities = [], []
    for block, program in enumerate(programs):
        count, copies = copy_rows(program)
        mapping = original + list(range(width, width + (1 << count) - 16))
        width += len(mapping) - 16
        for rows, dest in [(copies, equalities), (shannon(count), inequalities)]:
            dest.extend((block, term, tuple(map(mapping.__getitem__, masks))) for term, masks in rows)

    def matrix(rows):
        columns = np.array([row[2] for row in rows], dtype=np.int32).ravel()
        return coo_matrix((np.tile([1., 1., -1., -1.], len(rows)),
                           (np.repeat(np.arange(len(rows)), 4), columns)), (len(rows), width)).tocsr()

    objective = np.zeros(width)
    for mask, value in ING.items():
        objective[original[mask]] += value
    bounds = [(None, None)] * width
    bounds[0] = (0, 0)
    bounds[15] = (1, 1)
    if fixed is not None:
        for mask in range(16):
            bounds[original[mask]] = (fixed[mask], fixed[mask])
        objective[:] = 0
    with warnings.catch_warnings():
        warnings.simplefilter('ignore', OptimizeWarning)
        result = linprog(objective, -matrix(inequalities), np.zeros(len(inequalities)),
                         matrix(equalities), np.zeros(len(equalities)), bounds=bounds,
                         method='highs', options={'threads':1, 'time_limit':limit})
    if not result.success:
        print(result.message, programs, flush=True)
        return None
    bound = Fraction(-result.fun).limit_denominator(10**6)
    point = result.x[original]
    print(programs, bound, np.round(point * bound.denominator, 5), round(time.monotonic()-start, 3), flush=True)
    active = [[] for program in programs]
    for rows, dual in [(inequalities, -result.ineqlin.marginals), (equalities, result.eqlin.marginals)]:
        for index in np.flatnonzero(abs(dual) > 1e-9):
            block, term, masks = rows[index]
            active[block].append((term, Fraction(float(dual[index])).limit_denominator(10**6)))
    return bound, point, active


def export(programs, result, folder):
    bound, point, active = result
    scale = math.lcm(*(weight.denominator for rows in active for term, weight in rows))
    blocks = []
    for program, rows in zip(programs, active):
        if not rows:
            continue
        for group in GROUP:
            copies = [dict(source=[perm(1 << index, group).bit_length()-1 for index in bits(source)],
                           given=perm(given, group)) for source, given in program]
            terms = []
            for (kind, *args), weight in rows:
                if kind in ('entropy', 'mutual'):
                    args = [perm(mask, group) for mask in args]
                elif kind == 'exchange':
                    args[-1] = perm(args[-1], group)
                terms.append([kind, int(weight * scale), *args])
            blocks.append(dict(copies=copies, terms=terms))
    Path(folder).mkdir(exist_ok=True)
    Path(folder, 'certificate.json').write_text(json.dumps(dict(blocks=blocks), separators=(',', ':')) + '\n')
    print('scale', 4*scale, 'terms', sum(len(block['terms']) for block in blocks))


if __name__ == '__main__':
    export([CHANG], solve([CHANG]), 'scratch/baseline')
