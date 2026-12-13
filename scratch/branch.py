"""Replay the nested A, A, C extensions and project the final T copy."""

from fractions import Fraction

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import csr_matrix

from cuts import Master
from lp import CHANG, copy_rows, shannon, bits
from exact import write
from separate import oracle

BOUND = Fraction(61, 400)


def rebalance(master, program, folder):
    master.solver.ensureRowwise()
    matrix = master.solver.getLp()
    data = matrix.a_matrix_
    rows = csr_matrix((data.value_, data.index_, data.start_),
                      shape=(len(master.terms), len(master.mapping)))
    tight = np.flatnonzero(np.array(master.solver.getSolution().row_value) < 1e-7)
    target = np.array(matrix.col_cost_) * BOUND.denominator
    target[15] = BOUND.numerator
    bounds = [(None, None) if master.terms[index][0] in ('exchange', 'independence')
              else (0, None) for index in tight]
    expense = np.array([0 if low is None else 1 for low, high in bounds])
    result = linprog(expense, A_eq=rows[tight, 1:].T, b_eq=target[1:], bounds=bounds,
                     method='highs-ds', options={'dual_feasibility_tolerance': 1e-9,
                                                 'primal_feasibility_tolerance': 1e-9})
    if not result.success:
        raise RuntimeError(result.message)
    active = np.zeros(len(master.terms))
    active[tight] = result.x
    write(program, master.count, master.terms, master.records, active, master.mapping,
          master.proofs, folder)


def extend(master, program, source, given, margin):
    fresh = 1 << master.count
    program.append((source,given))
    master.count, copies = copy_rows(program)
    master.mapping = np.r_[master.mapping,np.arange(fresh,fresh*2,dtype=np.int32)]
    master.solver.addVars(fresh,np.full(fresh,-np.inf),np.full(fresh,np.inf))
    master.add([(term,masks) for term,masks in copies if term[1]==len(program)-1],True)
    rows = []
    if margin != fresh-1:
        rows.append((('mutual',fresh,(fresh-1)^margin,margin),(fresh|margin,fresh-1,2*fresh-1,margin)))
    translation = [0]
    for index in bits(margin|fresh):
        translation += [mask|(1<<index) for mask in translation]
    for (kind,*args),masks in shannon((margin|fresh).bit_count()):
        if any(translation[mask]&fresh for mask in masks):
            rows.append(((kind,*(translation[mask] for mask in args)),tuple(translation[mask] for mask in masks)))
    master.add(rows)


def separate(master, point):
    cuts = []
    for source, given in [(4,963), (64,783), (4,707), (64,527)]:
        for extra in (0,1024,3072,7168):
            if extra == 7168 and given < 783:
                continue
            result = oracle(point,source,given|extra,975|extra)
            if result:
                gap,row,proof = result
                cuts.append((('cut',source,given|extra,975|extra,len(master.proofs)),row))
                master.proofs.append(proof)
    if cuts:
        master.add(cuts)
    return len(cuts)


def run():
    program = CHANG.copy()
    master = Master()
    margin = 975
    for source, given in [(1,838), (1,1862), (4,4035)]:
        master.optimize()
        extend(master,program,source,given,margin)
        margin |= 1 << (master.count-1)
    for iteration in range(25):
        point, estimate, dual = master.optimize()
        print(iteration,estimate,flush=True)
        if estimate == BOUND:
            rebalance(master, program, 'scratch/nested')
            return
        if not separate(master,point):
            break
    raise RuntimeError('target not reached')


if __name__ == '__main__':
    run()
