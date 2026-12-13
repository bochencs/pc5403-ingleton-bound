"""Check the strict Ingleton bound using only integer entropy coefficients."""

import argparse
import hashlib
import json
import os
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction
from pathlib import Path


def require(condition, message):
    if not condition:
        raise ValueError(message)


def unique(pairs):
    result = dict(pairs)
    require(len(result) == len(pairs), 'duplicate key')
    return result


def integer(token):
    require(len(token.lstrip('-')) <= 128, 'oversized integer')
    return int(token)


def reject(token):
    raise ValueError('not an integer: ' + token[:32])


def fields(obj, *keys):
    require(type(obj) is dict and set(obj) == set(keys), 'unexpected fields')
    return [obj[key] for key in keys]


def mask(value, universe):
    require(type(value) is int and value >= 0 and value | universe == universe, 'invalid mask')
    return value


def program(copies):
    require(type(copies) is list, 'expected copy list')
    count = 4
    steps = []
    for copy in copies:
        source, given = fields(copy, 'source', 'given')
        require(type(source) is list and 0 < len(source) <= 32-count, 'invalid source size')
        old = (1 << count)-1
        used = mask(given, old)
        pairs = []
        for index, variable in enumerate(source):
            require(type(variable) is int and 0 <= variable < count, 'unknown variable')
            unit = 1 << variable
            require(not used & unit, 'source overlap')
            used |= unit
            pairs.append((unit, 1 << (count+index)))
        steps.append((old, given, pairs))
        count += len(source)
    return steps, (1 << count)-1


def information(vector, weight, left, right, base):
    vector[left | base] += weight
    vector[right | base] += weight
    vector[base] -= weight
    vector[left | right | base] -= weight


def expand(terms, steps, universe):
    vector = Counter()
    for term in terms:
        require(type(term) is list and len(term) >= 3, 'invalid term')
        kind, weight, *args = term
        require(type(weight) is int, 'noninteger multiplier')
        if kind in ('entropy', 'mutual'):
            require(weight >= 0, 'negative Shannon weight')
            for value in args:
                mask(value, universe)
            if kind == 'entropy':
                target, base = args
                require(target and not target & base, 'invalid entropy')
                vector[target | base] += weight
                vector[base] -= weight
            else:
                left, right, base = args
                require(left and right and not (left & right or (left | right) & base), 'invalid mutual')
                information(vector, weight, left, right, base)
        else:
            index, *params = args
            require(type(index) is int and 0 <= index < len(steps), 'invalid step')
            old, given, pairs = steps[index]
            if kind == 'independence':
                require(not params, 'extra independence arguments')
                information(vector, weight, sum(fresh for source, fresh in pairs), old ^ given, given)
            else:
                require(kind == 'exchange', 'unknown term')
                left, right, base = params
                positions = (1 << len(pairs))-1
                mask(left, positions)
                mask(right, positions)
                before = after = mask(base, given)
                for position, (source, fresh) in enumerate(pairs):
                    if left >> position & 1:
                        before |= source
                        after |= fresh
                    if right >> position & 1:
                        before |= fresh
                        after |= source
                vector[before] += weight
                vector[after] -= weight
    require(all(not value or key < 16 for key, value in vector.items()), 'uncancelled auxiliary')
    vector.pop(0, None)
    return vector


def verify(raw):
    require(len(raw) <= 4*1024*1024, 'oversized certificate')
    obj = json.loads(raw.decode('utf-8'), object_pairs_hook=unique, parse_int=integer,
                     parse_float=reject, parse_constant=reject)
    blocks, = fields(obj, 'blocks')
    require(type(blocks) is list and 1 <= len(blocks) <= 64, 'invalid blocks')
    total = Counter()
    number = 0
    for block in blocks:
        copies, terms = fields(block, 'copies', 'terms')
        require(type(terms) is list, 'expected term list')
        number += len(terms)
        require(number <= 50000, 'too many terms')
        total.update(expand(terms, *program(copies)))
    scale, cost = total[3], total[15]
    require(scale > 0 and cost >= 0, 'invalid scale or cost')
    target = Counter({15: cost})
    information(target, scale, 1, 2, 4)
    information(target, scale, 1, 2, 8)
    information(target, scale, 4, 8, 0)
    information(target, -scale, 1, 2, 0)
    require(all(total[key] == target[key] for key in range(1,16)), 'wrong identity')
    require(1212*cost < 185*scale and 124*cost < 19*scale, 'not a strict improvement')
    print(f'{len(blocks)} blocks, {number} terms, s={scale}, c={cost}')
    return Fraction(cost, scale)


EXPECTED_SHA256 = 'c3f6d18f0d3cebf988127a242d82c504624e66fbb603d1827a81b4dfd42de657'


def main():
    default_dir = Path(__file__).resolve().parent/'submission'
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('directory', nargs='?', type=Path, default=default_dir)
    parser.add_argument('--checker', type=Path)
    options = parser.parse_args()
    path = options.directory/'certificate.json'
    require(not path.is_symlink() and path.is_file(), 'expected regular certificate')
    with path.open('rb') as stream:
        raw = stream.read(4*1024*1024+1)
    digest = hashlib.sha256(raw).hexdigest()
    if options.directory.resolve() == default_dir.resolve():
        require(digest == EXPECTED_SHA256, 'unexpected certificate SHA-256')
    bound = verify(raw)
    print(f'M <= {bound} < 185/1212 < 19/124\nSHA-256: {digest}')
    if options.checker:
        with tempfile.TemporaryDirectory() as logs:
            env = dict(os.environ, PC_SUBMISSION=str(options.directory.resolve()), PC_VERIFIER_LOGS=logs)
            subprocess.run([sys.executable, '-I', '-B', str(options.checker)], env=env, check=True)
            verdict = json.loads((Path(logs)/'check_output.txt').read_text().splitlines()[-1])
            require(verdict['valid'] is True and verdict['milestone'] == 'L3' and
                    verdict['exact_objective'] == str(bound), 'checker disagreement')


if __name__ == '__main__':
    try:
        main()
    except (ValueError, OSError, KeyError, subprocess.CalledProcessError) as error:
        sys.exit(f'Verification failed: {error}')
