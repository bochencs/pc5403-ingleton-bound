"""Separate three single-copy projections over the same eight-variable margin."""

from pathlib import Path
import numpy as np

from cuts import Master
from exact import write
from lp import CHANG
from separate import oracle


def run():
    master = Master()
    margin = 975
    for iteration in range(100):
        point, estimate, dual = master.optimize()
        print(iteration, estimate, flush=True)
        cuts = []
        for source, given in [(1, 838), (4, 963), (64, 783)]:
            result = oracle(point, source, given, margin)
            if result:
                gap, row, proof = result
                cuts.append((('cut', source, given, margin, len(master.proofs)), row))
                master.proofs.append(proof)
        if not cuts:
            folder = Path('scratch/focused')
            write(CHANG, master.count, master.terms, master.records, dual, master.mapping,
                  master.proofs, folder)
            np.save(folder/'point.npy', point)
            return
        master.add(cuts)
    raise RuntimeError('round limit reached')


if __name__ == '__main__':
    run()
