"""Replay the projected single-copy cut search on the ten-variable master."""

import argparse
from collections import Counter
from fractions import Fraction
from pathlib import Path

import highspy
import numpy as np

from exact import write
from lp import CHANG, GROUP, ING, copy_rows, perm, shannon
from separate import discover


SHORTLIST = [(64,831), (128,831), (16,975), (4,995), (8,995), (64,783), (128,783),
             (4,963), (8,963), (512,345), (256,601), (64,787), (4,803), (64,803),
             (1,150), (4,771), (64,771)]
ADDITIONAL = [(4,467), (4,483), (4,723), (4,739), (1,854), (4,857), (4,211),
              (4,409), (32,409), (4,665), (2,681), (4,793), (1,838), (16,838),
              (128,838), (4,849), (1,850), (4,275), (512,291), (16,326), (4,531),
              (256,547), (16,582), (2,649), (16,774), (4,785), (256,22), (512,22),
              (512,259), (16,262), (128,266), (8,386), (2,392), (256,515), (16,518),
              (128,522), (8,642), (2,648)]


class Master:
    def __init__(self, program=CHANG):
        self.terms = []
        self.records = []
        self.proofs = []
        self.count, copies = copy_rows(program)
        width = 1 << self.count
        self.mapping = np.arange(width, dtype=np.int32)
        for mask in range(16):
            self.mapping[mask] = min(perm(mask, group) for group in GROUP)
        self.solver = highspy.Highs()
        self.solver.setOptionValue('threads', 1)
        self.solver.setOptionValue('output_flag', False)
        self.solver.setOptionValue('presolve', 'off')
        self.solver.addVars(width, np.full(width, -np.inf), np.full(width, np.inf))
        self.solver.changeColBounds(0, 0, 0)
        self.solver.changeColBounds(15, 1, 1)
        for mask in set(self.mapping[:16]):
            cost = sum(value for key, value in ING.items() if self.mapping[key] == mask)
            self.solver.changeColCost(mask, cost)
        self.add(copies, True)
        self.add(shannon(self.count))

    def add(self, rows, equality=False):
        columns, signs, offsets = [], [], []
        for term, masks in rows:
            offsets.append(len(columns))
            self.terms.append(term)
            raw = Counter()
            if isinstance(masks, dict):
                raw.update(masks)
            else:
                for mask, sign in zip(masks, (1, 1, -1, -1)):
                    raw[mask] += sign
            self.records.append(raw)
            coefficients = Counter()
            for mask, sign in raw.items():
                coefficients[self.mapping[mask]] += sign
            for index, value in coefficients.items():
                if value:
                    columns.append(index)
                    signs.append(float(value))
        size = len(offsets)
        status = self.solver.addRows(size, np.zeros(size), np.full(size, 0 if equality else np.inf),
                                     len(columns), offsets, columns, signs)
        if status != highspy.HighsStatus.kOk:
            raise RuntimeError(status)

    def optimize(self):
        self.solver.run()
        if self.solver.getModelStatus() != highspy.HighsModelStatus.kOptimal:
            raise RuntimeError(self.solver.getModelStatus())
        solution = self.solver.getSolution()
        point = np.array(solution.col_value)[self.mapping]
        estimate = Fraction(-self.solver.getObjectiveValue()).limit_denominator(10**6)
        return point, estimate, solution.row_dual

    def separate(self, point):
        for extra in (None, SHORTLIST, ADDITIONAL):
            for size in ((7, 8) if extra is None else (7, 8, 9)):
                cuts = []
                for key, (gap, row, proof) in discover(point, size, extra):
                    cuts.append((('cut', *key, len(self.proofs)), row))
                    self.proofs.append(proof)
                if cuts:
                    self.add(cuts)
                    return True
        return False


def search(rounds, folder):
    master = Master()
    for iteration in range(rounds+1):
        point, estimate, dual = master.optimize()
        print(iteration, estimate, len(master.proofs), flush=True)
        if iteration == rounds or not master.separate(point):
            write(CHANG, master.count, master.terms, master.records, dual, master.mapping,
                  master.proofs, folder)
            np.save(Path(folder)/'point.npy', point)
            break


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--rounds', type=int, default=23)
    parser.add_argument('--folder', default='scratch/replay')
    arguments = parser.parse_args()
    search(arguments.rounds, arguments.folder)
