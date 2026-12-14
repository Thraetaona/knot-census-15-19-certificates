"""Integer column identities by Hermite normal form with PARI."""
from cypari import pari
from lattice import apply, linear


def order(cols):
    return sorted({i for c in cols for i in c})


def matrix(cols):
    indexes = order(cols)
    assert indexes and cols
    x = [c.get(i, 0) for i in indexes for c in cols]
    return pari.matrix(len(indexes), len(cols), x)


def extract(h, ids):
    assert h.nrows() == len(ids)
    out = []
    for c in range(h.ncols()):
        values = h[c].python()
        out.append({i: int(x) for i, x in zip(ids, values,
                                             strict=True) if x})
    return out


def short(cols):
    # Use small representatives for positive certificates.
    # The verifier only needs the displayed equations.
    keep = [{i: 1} for i in cols if not cols[i]]
    ids = sorted(i for i in cols if cols[i])
    if ids:
        m = matrix([cols[i] for i in ids])
        h = m.matkerint()
        if h.ncols() == 0:
            return keep
        for v in extract(h, ids):
            assert v and not apply(v, cols)
            keep.append(v)
    return keep


def kernel(cols):
    # For HNF with transform U, M U = [0,H], det U = +/-1.
    # Column coordinates of the leading zeros span ker_Z(M).
    # Splitting off zero columns first reduces the size of U.
    free = [{i: 1} for i in cols if not cols[i]]
    ids = sorted(i for i in cols if cols[i])
    if not ids:
        return free
    m = matrix([cols[i] for i in ids])
    h, u = m.mathnf(1)
    count = len(ids) - h.ncols()
    assert u.ncols() == u.nrows() == len(ids)
    for j in range(count):
        w = {i: int(x) for i, x in zip(ids, u[j].python(),
                                       strict=True) if x}
        assert w and not apply(w, cols)
        free.append(w)
    return free


def annihilator(ids, columns):
    mat = {i: {} for i in ids}
    for j, x in enumerate(columns):
        for k, v in x.items():
            mat[k][j] = v
    return kernel(mat)


class Image:
    def __init__(self, columns):
        self.cols = [c for c in columns if c]
        self.pivots = {}
        if self.cols:
            m = matrix(self.cols)
            h = m.mathnf()
            for col in extract(h, order(self.cols)):
                k = max(col)
                assert k not in self.pivots
                self.pivots[k] = col
            assert all(self.contains(c) for c in self.cols)

    def contains(self, vec):
        while vec:
            i = max(vec)
            if i not in self.pivots:
                return False
            c = self.pivots[i]
            q, r = divmod(vec[i], c[i])
            if r:
                return False
            vec = linear(1, vec, -q, c)
        return True


def init():
    pari.allocatemem(16 << 20, 224 << 20, silent=True)
