from pathlib import Path
from math import sqrt
from itertools import permutations, combinations, product
import json

p = Path(__file__).resolve().parents[1]


def encode(d):
    return json.dumps(d, indent=2, sort_keys=True, allow_nan=False)+'\n'


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def apply(matrix, x):
    a, b, d = matrix
    return (a*x[0]+b*x[1], b*x[0]+d*x[1])


def det(matrix):
    a, b, d = matrix
    return a*d-b*b


def gram(g):
    return tuple(int(i == j)+sum(z[i]*z[j] for z in g)
                 for i, j in ((0, 0), (0, 1), (1, 1)))


def jet(x):
    g = x[1:]
    mom = x[0][1], -x[0][0]
    c = gram(g)
    y = apply(c, mom)
    h = sqrt(det(c)+dot(y, mom))
    v = tuple(z/h for z in y)
    r = tuple(z-v[i]*v[j] for z, (i, j) in zip(c, ((0, 0), (0, 1), (1, 1))))
    d = sqrt(det(r))
    lam = r[2]/d, -r[1]/d, r[0]/d
    flux = [-dot(mom, a) for a in g]
    stress = [dot(g[i], apply(lam, g[j]))+(1-d)*(i == j)
              for i, j in product(range(3), repeat=2)]
    test = (.7, -.2, -1.1)
    left = dot(mom, apply(test, v))-sum(dot(apply(lam, a), apply(test, a)) for a in g)
    right = (lam[0]-d)*test[0]+2*lam[1]*test[1]+(lam[2]-d)*test[2]
    error = [abs(h*h-det(gram(x))), abs(left-right), abs(det(lam)-1)]
    return [h-1]+flux+stress, max(error)


def average(rows):
    vals = [0.]*13
    err = count = 0
    for row in rows:
        v, e = jet(row)
        err = max(err, e)
        count += 1
        for i, element in enumerate(v):
            vals[i] += element
    return [x/count for x in vals]+[err]


def mixture():
    for i, j in combinations(range(4), 2):
        for sign in (-1, 1):
            x = [(0., 0.)]*4
            x[i], x[j] = (1.25, 0.), (0., sign*1.25)
            yield x


def compute_data():
    x = [(.7, -.1), (.3, .2), (-.4, .9), (.1, .6)]
    return dict(general=average(permutations(x)),
                identical=average(permutations([(.5, 0.)]*4)),
                balanced=average(permutations([(.5, 0.)]*2+[(-.5, 0.)]*2)),
                mixture=average(mixture()),
                sphere=[sum(2-6*float(i == j) for j in range(3))/3 for i in range(3)])

replay_data = compute_data
