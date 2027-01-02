"""Exact repair price of the specified unforced fit-Y witness.

Run from the supplement root, with Python assertions enabled.
    python3 theory/local4.py [lp_fit1d.tar.gz] [experiment/give]

The optional directory must contain fitproof.py and fit.drop. This check
needs no full support file, modular rank, or solver output other than J.
The absolute width uses the separately certified rational rank 44,548.
"""
import io
import json
from pathlib import Path
import sys
import tarfile

from sympy import Matrix, ZZ
from sympy.polys.matrices import DomainMatrix
from scipy.io import mmread

archive = Path(sys.argv[1]) if len(sys.argv) > 1 else Path('reviewer/inputs/lp_fit1d.tar.gz')
directory = Path(sys.argv[2]) if len(sys.argv) > 2 else Path('experiment/give')
sys.path.insert(0, str(directory.resolve()))
from fitproof import bits, source, reduced


def support_of_restricted_kernel(slots, rows, possible):
    """Support of the local rational kernel after known zeros are removed."""
    indices = [j for j, v in enumerate(slots) if v in possible]
    ids = {1 << j: i for i, j in enumerate(indices)}
    mask = sum(ids)
    tests = {r & mask for r in rows} - {0}
    matrix = {i: {ids[b]: 1 for b in bits(t)} for i, t in enumerate(tests)}
    a = DomainMatrix(matrix, (len(tests), len(indices)), ZZ)
    # For a ZZ matrix these fraction-free null vectors span the kernel over QQ.
    basis = a.nullspace().to_sparse().to_dod()
    return {slots[indices[j]] for row in basis.values() for j in row}


def score(projected):
    count = 0
    for slots, rows in G:
        mask = sum(1 << j for j, v in enumerate(slots) if v in projected)
        count += len({r & mask for r in rows} - {0})
    untouched = sum(not b.intersection(projected) for b in B)
    return len(projected), untouched, count, H - len(projected) - untouched + count


H, B, G = source(archive)
possible = reduced(H, B, G)
drop = json.loads((directory / 'fit.drop').read_text())
assert all(type(v) == int for v in drop) and len(set(drop)) == len(drop)
assert set(drop) <= possible
J = possible - set(drop)
assert score(J) == (109133, 51, 40453, 44953)

# In fitproof.source, endpoints are in original order, omitting those with
# no slot. Signatures at each endpoint are ordered by their bit masks.
with tarfile.open(archive, 'r:gz') as tf:
    raw = tf.extractfile('lp_fit1d/lp_fit1d.mtx').read()
a = mmread(io.BytesIO(raw)).T.tocsr()
a.sum_duplicates()
a.eliminate_zeros()
masks = [sum(1 << int(j) for j in r.indices) for r in a]
active = [i for i, m in enumerate(masks)
          if any(i != j and (m & n).bit_count() >= 2 for j, n in enumerate(masks))]
ix = (570, 571)
x, y = (active[t] for t in ix)
assert len(active) == len(G) and (x, y) == (593, 594)
assert masks[x] == masks[y]
whole = masks[x]
assert sum((whole & n) == whole for n in masks) >= 3
slots, rows = G[ix[0]]
other, same_rows = G[ix[1]]
assert len(slots) == len(other) == 60 and rows == same_rows
twins = set(slots + other)
D = [j for j, v in enumerate(slots) if v not in J]
assert D == [j for j, v in enumerate(other) if v not in J] and len(D) == 12

# Every non-full signature has a common third partner. Its two twin slots
# are in the same component with the same sign, if that component has a
# balance. The full signature has a triangle by the containment test above.
# Therefore any local kernel vector extends by its negative on the twin
# and zeros elsewhere. Every nonzero local coordinate is genuinely live.
for b in B:
    if b & twins:
        assert len(b & twins) == 2
        assert all((u in b) == (v in b) for u, v in zip(slots, other))
A = Matrix([[int((r >> i) & 1) for i in range(60)] for r in sorted(rows) if r])
N = Matrix.hstack(*A.nullspace())
dim = N[D, :].rank()
live = [i for i in D if any(N[i, :])]
miss = {L[i] for L in (slots, other) for i in live}
assert (N.cols, dim, len(live)) == (26, 4, 10)
print('Matrix columns (one-based)', x+1, y+1)
print('Local tests, slots, nullity, omitted, live omitted, projected rank',
      A.rows, A.cols, N.cols, len(D), len(live), dim)

# Each singleton test difference and each singleton balance eliminated by
# reduced() forces its slot to vanish in every global null vector. The same
# reasoning extends to a local column vanishing throughout a restricted
# rational kernel. Prove zero on all other omitted slots and on external
# members of the ten balances. No assumption about global support is used.
balances = [b for b in B if b & miss]
assert len(balances) == 10 and all(len(b & miss) == 2 for b in balances)
external = set.union(*balances) - twins
todo = ((possible - J) | external) - twins
todo &= possible
print('External balance slots, unresolved non-twin slots', len(external), len(todo))
while todo:
    old = len(possible)
    for L, R in G:
        if not todo.isdisjoint(L):
            zeros = (set(L) & possible) - support_of_restricted_kernel(L, R, possible)
            possible -= zeros
            todo -= zeros
    for b in B:
        rem = b & possible
        if len(rem) == 1:
            possible -= rem
            todo -= rem
    assert old > len(possible) and miss <= possible
    print('Unresolved after local and balance elimination', len(todo))
assert not (external & possible)
assert not ((possible - J) - twins)

# On the omitted coordinates every global null vector is therefore a
# pair (u,-u) on twins, zero elsewhere. The extension argument realizes
# every u in the stated four-dimensional image, giving both bounds.
print('Missed support, rank of outside projection, L(J)-R', len(miss), dim, dim)
print('Using independently certified R=44548, L(J)', 44548 + dim)
values = [score(J), score(J | miss), score(J | twins)]
for label, row in zip(('J', 'J union support', 'J union twins'), values):
    print(label, 'selected, untouched, traces, cost', *row)
assert values[1:] == [(109153, 41, 40469, 44959), (109157, 40, 40469, 44956)]
