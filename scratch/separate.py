from lp import *
from collections import Counter


@lru_cache(None)
def extension(count, given_size):
    fresh = 1 << count
    given = (1 << given_size)-1
    source = 1 << given_size
    copies = [('exchange',0,1,0,base) for base in subsets(given)]
    rows = [(term,masks) for term,masks in shannon(count+1) if any(mask & fresh for mask in masks)]
    columns = np.array([masks for term,masks in rows]).ravel()
    matrix = coo_matrix((np.tile([1.,1.,-1.,-1.],len(rows)),
                         (np.repeat(np.arange(len(rows)),4),columns)),
                        shape=(len(rows),fresh*2)).tocsr()
    objective = np.zeros(fresh)
    objective[given] = 1
    objective[-1] = -1
    return rows, copies, coo_matrix(matrix[:,:fresh]).tocsr(), -coo_matrix(matrix[:,fresh:]).tocsr(),objective


def oracle(point,source,given,old):
    units = [1<<index for index in bits(given)]+[source]+[1<<index for index in bits(old^source^given)]
    count = len(units)
    fresh = 1 << count
    translation = [0]
    for unit in units:
        translation += [mask|unit for mask in translation]
    values = point[translation]
    rows, copies, known, unknown, objective = extension(count,given.bit_count())
    bounds = [(None,None)]*fresh
    width = 1 << given.bit_count()
    for base in range(width):
        bounds[base] = (values[base|width],values[base|width])
    with warnings.catch_warnings():
        warnings.simplefilter('ignore',OptimizeWarning)
        result = linprog(objective,unknown,known@values,bounds=bounds,method='highs',options={'threads':1})
    if not result.success:
        raise RuntimeError(result.message)
    gap = result.fun + values[-1] - point[given]
    if gap<1e-7:
        return None
    proof = [(('independence',0),Fraction(-1))]
    total = Counter({given:Fraction(1),old:Fraction(-1)})
    for index in np.flatnonzero(abs(result.ineqlin.marginals)>1e-8):
        (kind,*params),masks = rows[index]
        weight = Fraction(float(-result.ineqlin.marginals[index])).limit_denominator(100000)
        proof.append(((kind,*(translation[mask%fresh] | (len(point) if mask&fresh else 0) for mask in params)),weight))
        for mask,sign in zip(masks,(1,1,-1,-1)):
            if mask<fresh:
                total[translation[mask]] += sign*weight
    for base,dual in enumerate((result.lower.marginals+result.upper.marginals)[:width]):
        if abs(dual)>1e-8:
            weight = Fraction(float(-dual)).limit_denominator(100000)
            proof.append((('exchange',0,1,0,translation[base]),weight))
            total[translation[base]|source] += weight
    return gap, dict((mask,value) for mask,value in total.items() if value), proof


def discover(point, size, jobs=None):
    full = len(point)-1
    if jobs is None:
        jobs = [(2,885),(2,437),(2,629),(2,693),(2,821),(2,181),(8,181),(1,186),(4,186),
                (256,186),(512,186),(4,211),(64,271),(512,406),(2,409),(4,409),(32,409),
                (4,451),(64,527),(256,527),(4,601),(8,662),(256,662),(2,665),(4,665),
                (2,681),(4,707),(256,707),(4,787),(64,787),(1,790),(32,790),(128,790),
                (2,793),(4,793),(2,837),(1,838),(8,838),(16,838),(32,838),(128,838),
                (4,849),(1,850),(4,850),(2,852),(2,865),(16,902),(2,905),(4,905),(64,905),
                (4,913),(4,914),(256,150),(512,150),(4,275),(64,275),(512,275),(1,326),
                (16,326),(128,326),(4,338),(4,402),(32,402),(512,402),(2,404),(512,404),
                (4,531),(64,531),(256,531),(4,547),(64,547)]
    for source,given in jobs:
        base = source | given
        if base>full or base.bit_count()>size:
            continue
        for extra in itertools.combinations(bits(full^base),size-base.bit_count()):
            old = base + sum(1<<index for index in extra)
            cut = oracle(point,source,given,old)
            if cut:
                yield (source,given,old),cut
                break


if __name__=='__main__':
    import sys
    point = np.load(sys.argv[2])
    for key,(gap,total,proof) in discover(point,int(sys.argv[1])):
        print(key,gap,len(proof),sum(point[mask]*float(value) for mask,value in total.items()),flush=True)
