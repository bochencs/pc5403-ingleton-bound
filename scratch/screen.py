from lp import *
import highspy


def screen(point):
    full = len(point)-1
    units = [1 << index for index in bits(full)]
    closure = np.array([sum(unit for unit in units if abs(value-point[mask|unit])<1e-7)
                        for mask,value in enumerate(point)])
    closed, mapping = np.unique(closure, return_inverse=True)
    size = len(closed)
    solver = highspy.Highs()
    solver.setOptionValue('threads',1)
    solver.setOptionValue('output_flag',False)
    solver.setOptionValue('presolve','off')
    solver.addVars(size,point[closed],point[closed]+max(point))
    rows = set()
    for base in closed:
        neighbors = sorted(set(closure[base|unit] for unit in units)-{base})
        for other in neighbors:
            rows.add((mapping[base],mapping[other],-1,-1,point[base]-point[other]))
            rows.add((mapping[other],mapping[base],-1,-1,0))
        for left,right in itertools.combinations(neighbors,2):
            joined = closure[left|right]
            if joined not in (left,right):
                rows.add((mapping[left],mapping[base],mapping[right],mapping[joined],0))
    columns,values,starts,lower = [],[],[],[]
    for left,base,right,joined,minimum in rows:
        starts.append(len(columns))
        columns.extend([left,base])
        values.extend([1,-1])
        if right>=0:
            columns.extend([right,joined])
            values.extend([1,-1])
        lower.append(minimum)
    solver.addRows(len(rows),lower,np.full(len(rows),np.inf),len(columns),starts,columns,values)
    print(size,len(rows),flush=True)
    start = time.monotonic()
    trials = 0
    failures = []
    for given in sorted(closed,key=lambda mask:-int(mask).bit_count()):
        if int(given).bit_count()<2:
            continue
        for source in units:
            if source & given:
                continue
            low = point[closed].copy()
            high = low + point[source]
            inside = (closed & given)==closed
            low[inside] = high[inside] = point[closed[inside]|source]
            low[-1] = high[-1] = point[-1]+point[given|source]-point[given]
            solver.changeColsBounds(size,np.arange(size,dtype=np.int32),low,high)
            solver.run()
            trials += 1
            if solver.getModelStatus()!=highspy.HighsModelStatus.kOptimal:
                failures.append((source,int(given)))
    print(trials,len(failures),time.monotonic()-start,failures[:100],flush=True)
    return failures


if __name__=='__main__':
    import sys
    screen(np.load(sys.argv[1]))
