"""Check the integral formulas of pfaffian-lattices.tex §§1, 6 and 7.

Models use oriented ADE trees with marked orthogonal vertices. This tests
the lattice algebra, not the geometric identification of a vanishing basis.
Run python3 scripts/pfaffian_lattices.py, with SymPy and NumPy installed.
"""
from collections import Counter
import sympy as sp
from simple_pfaffians import cases, invariants


def block(tag):
    length, kind, _ = tag
    n, q = invariants(tag)
    form = sp.zeros(n)
    link = sp.zeros(n, 1)
    if kind == "A":
        edges = [(j, j + 1) for j in range(n - 1)]
        marked = [(j, 1) for j in range(0, n, 2)]
    elif kind == "D":
        edges = [(j, j + 1) for j in range(n - 2)] + [(n - 3, n - 1)]
        if length == 2:
            marked = [(n - 2, 1), (n - 1, -1)]
        else:
            marked = [(j, 1) for j in range(0, n - 1, 2)]
    else:
        assert kind == "E" and n == 7
        edges = [(j, j + 1) for j in range(5)] + [(2, 6)]
        marked = [(3, 1), (5, 1), (6, -1)]
    for i, j in edges:
        form[i, j], form[j, i] = 1, -1
    for i, coeff in marked:
        link[i] = coeff
    assert len(marked) == length
    assert form.rank() == 2*q and (form*link).is_zero_matrix
    assert all(form[i, j] == 0 for i, _ in marked for j, _ in marked)
    order = [i for i, _ in marked] + [j for j in range(n) if link[j] == 0]
    return form.extract(order, order), link.extract(order, [0])


def compose(form, generators):
    """Multiply Picard-Lefschetz generators, keeping the relative operator."""
    n = form.rows
    variation, absolute = sp.zeros(n), sp.eye(n)
    for j in range(generators.cols):
        vanishing = generators[:, j]
        local = vanishing * vanishing.T
        transport = sp.eye(n) + local*form
        variation = transport*variation + local
        absolute = transport*absolute
    assert absolute == sp.eye(n) + variation*form
    assert absolute.T*form*absolute == form
    return variation, absolute


def check(tags):
    blocks = [block(tag) for tag in tags]
    form = sp.diag(*(b[0] for b in blocks))
    links = sp.diag(*(b[1] for b in blocks))
    lengths = sp.Matrix([t[0] for t in tags])
    n = form.rows
    total = links*sp.ones(len(tags), 1)
    assert total[0] == 1 and sum(lengths) == 5
    V, T = compose(form, sp.eye(n))
    assert V.det() == 1 and links.T*V.inv()*links == sp.diag(*lengths)
    # Drop the first generator and impose the primitive relation.
    proj = sp.eye(n)[1:, :]
    proj[:, 0] = -total[1:, :]
    reduced = form[1:, 1:]
    assert proj.T*reduced*proj == form and (proj*total).is_zero_matrix
    W, U = compose(reduced, proj)
    assert W == proj*V*proj.T and U*proj == proj*T
    assert W.det() == 5 and reduced.rank() == form.rank()
    values = links.T*proj.T*W.inv()*proj*links
    assert 5*values == 5*sp.diag(*lengths) - lengths*lengths.T
    # Verify the diagonal values and the unique null direction.
    if len(tags) > 1:
        assert values.rank() == len(tags)-1
        observed = sorted(int(5*values[i, i]) for i in range(len(tags)))
        assert observed == sorted(int(t*(5-t)) for t in lengths)
    return int(form.rank())//2


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Do not disable assertions.")
    samples = list(cases(6)) + [((2, "D", 7), (2, "D", 19), (1, "A", 1))]
    ranks = Counter(check(tags) for tags in samples)
    assert len(samples) == 54 and (ranks[0], ranks[1], ranks[2]) == (1, 2, 7)
    print("54 integral models, quotient variation determinant 5 in every case.")
    print("Rank 0, 2, 4 counts:", ranks[0], ranks[1], ranks[2])
