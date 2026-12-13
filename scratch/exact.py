from lp import *
from collections import defaultdict
from flint import fmpq
from heapq import heappop, heappush


def recover(rows, mapping):
    system = defaultdict(dict)
    for index, row in enumerate(rows):
        for mask, value in row.items():
            column = int(mapping[mask])
            if column not in (0,15):
                system[column][index] = system[column].get(index,0) + fmpq(int(value.numerator),int(value.denominator))
    for mask,value in ING.items():
        column = int(mapping[mask])
        system[column][-1] = system[column].get(-1,0) - value
    equations = {}
    incident = defaultdict(set)
    queue = []
    for column, equation in system.items():
        row = {key:value for key,value in equation.items() if value}
        if row:
            equations[column] = row
            heappush(queue,(len(row),column))
            for key in row:
                incident[key].add(column)
    pivots = []
    while queue:
        size,column = heappop(queue)
        if column not in equations or len(equations[column])!=size:
            continue
        row = equations.pop(column)
        if not row:
            continue
        for key in row:
            incident[key].remove(column)
        if row.keys()=={-1}:
            raise ValueError('inconsistent dual support')
        pivot = min((key for key in row if key!=-1),key=lambda key:len(incident[key]))
        factor = fmpq(1)/row.pop(pivot)
        row = {key:-value*factor for key,value in row.items()}
        pivots.append((pivot,row))
        for other in incident.pop(pivot):
            equation = equations[other]
            multiplier = equation.pop(pivot)
            for key,value in row.items():
                updated = equation.get(key,0)+multiplier*value
                if updated:
                    equation[key] = updated
                    incident[key].add(other)
                else:
                    del equation[key]
                    incident[key].remove(other)
            heappush(queue,(len(equation),other))
    answer = {-1:fmpq(1)}
    for pivot,row in reversed(pivots):
        answer[pivot] = sum((answer.get(key,0)*value for key,value in row.items()), fmpq(0))
    return [Fraction(str(answer.get(index,0))) for index in range(len(rows))]


def write(program, count, terms, coefficients, dual, mapping, proofs, folder):
    active = [index for index,value in enumerate(dual) if abs(value)>1e-9]
    weights = recover([coefficients[index] for index in active],mapping)
    steps = program.copy()
    width = 1 << count
    allocated = {}
    rows = defaultdict(Fraction)
    for index,weight in zip(active,weights):
        if not weight:
            continue
        term = terms[index]
        if term[0]!='cut':
            rows[term]+=weight
            continue
        _,source,given,old,number = term
        key = source,given
        if key not in allocated:
            allocated[key] = len(steps),1<<count
            count+=source.bit_count()
            steps.append(key)
        step,fresh = allocated[key]
        for (kind,*args),factor in proofs[number]:
            if kind in ('exchange','independence'):
                args[0] = step
                if kind=='independence' and old!=fresh-1:
                    rows['mutual',fresh*((1<<source.bit_count())-1),(fresh-1)^old,old]-=weight*factor
            else:
                args = [(mask%width) | (fresh*(mask//width)) for mask in args]
            rows[(kind,*args)]+=weight*factor
    print('steps',steps,flush=True)
    export([steps],(None,None,[[(term,value) for term,value in rows.items() if value]]),folder)
