"""Generate exact dimension-specific Gram dependencies of the 95 flat contact seeds."""
from argparse import ArgumentParser
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path
import json

FIXTURE_SHA = "00b5bba4d379c3a64fc60fa60e3528d7d152a87a9becd8da695a5a1613f252f5"
LEGS = tuple(range(4))
PERMUTATIONS = tuple(permutations(LEGS))
INTERNAL_VECTOR_NAMES = ("e1", "e2", "e3", "e4", "p1", "p2", "p3")
Z = tuple(combinations(LEGS, 2))
Y = tuple((i, j) for i in LEGS for j in tuple(k for k in LEGS if k != i)[:2])
VARIABLES = [f"z{i+1}{j+1}" for i, j in Z] + [f"y{i+1}{j+1}" for i, j in Y] + ["S", "T"]
WEIGHTS = [(tuple(int(i == j or i == k) for i in LEGS), 0) for j, k in Z]
WEIGHTS += [(tuple(int(i == j) for i in LEGS), 1) for j, _ in Y]
WEIGHTS += [((0, 0, 0, 0), 2)] * 2
UNIT = (0,) * 16


def variable(j):
    return {tuple(int(i == j) for i in range(16)): 1}


def add_to(target, source, scale=1):
    for e, v in source.items():
        value = target.get(e, 0) + scale * v
        if value:
            target[e] = value
        elif e in target:
            del target[e]


def multiply(a, b):
    result = {}
    for e, v in a.items():
        for f, w in b.items():
            key = tuple(i+j for i, j in zip(e, f))
            result[key] = result.get(key, 0) + v*w
    return {key: value for key, value in result.items() if value}


def polarization_momentum(i, j):
    if i == j:
        return {}
    if (i, j) in Y:
        return variable(6+Y.index((i, j)))
    result = {}
    for k, (a, _) in enumerate(Y):
        if a == i:
            add_to(result, variable(6+k), -1)
    return result


def momentum(i, j):
    if i == j:
        return {}
    channel = tuple(sorted((i, j)))
    if channel in {(0, 1), (2, 3)}:
        return variable(14)
    if channel in {(0, 2), (1, 3)}:
        return variable(15)
    result = {}
    add_to(result, variable(14), -1)
    add_to(result, variable(15), -1)
    return result


def gram(i, j):
    if i > j:
        return gram(j, i)
    if j < 4:
        return {} if i == j else variable(Z.index((i, j)))
    if i < 4:
        return polarization_momentum(i, j-4)
    return momentum(i-4, j-4)


def action(p):
    return [variable(Z.index(tuple(sorted((p[i], p[j]))))) for i, j in Z] + [
        polarization_momentum(p[i], p[j]) for i, j in Y
    ] + [momentum(p[0], p[1]), momentum(p[0], p[2])]


IMAGES = tuple(action(p) for p in PERMUTATIONS)


@lru_cache(maxsize=16000)
def bose_monomial(exponent):
    orbit = {}
    for images in IMAGES:
        part = {UNIT: 1}
        for i, power in enumerate(exponent):
            for _ in range(power):
                part = multiply(part, images[i])
        add_to(orbit, part)
    return orbit


def bose(poly):
    out = {}
    for exponent, coefficient in poly.items():
        add_to(out, bose_monomial(exponent), coefficient)
    return out


def minor(row, col):
    out = {}
    for ordering in permutations(range(len(col))):
        parity = sum(i > j for a, i in enumerate(ordering) for j in ordering[a+1:]) % 2
        term = {UNIT: 1}
        for i, j_index in zip(row, ordering):
            term = multiply(term, gram(i, col[j_index]))
            if not term:
                break
        add_to(out, term, (-1)**parity)
    return out


@lru_cache(maxsize=None)
def monomials(pol_degrees, max_derivative, slot=0):
    """All monomials of the remaining polarization degrees and at most the derivative cap."""
    if slot == 16:
        return () if any(pol_degrees) else ((),)
    polarization, derivative = WEIGHTS[slot]
    maximum = min(
        [pol_degrees[i] for i, deg in enumerate(polarization) if deg]
        + ([max_derivative//derivative] if derivative else []),
    )
    return tuple(
        (exponent,) + suffix
        for exponent in range(maximum+1)
        for suffix in monomials(
            tuple(d-exponent*deg for d, deg in zip(pol_degrees, polarization)),
            max_derivative-exponent*derivative, slot+1,
        )
    )


def total_degree(exponent):
    return sum(exponent[k]*WEIGHTS[k][1] for k in range(16))


def exact_reduce(poly, basis):
    remaining = {e: Fraction(v) for e, v in poly.items()}
    coordinates = {}
    while remaining:
        pivot = max(remaining)
        if pivot not in basis:
            break
        coefficient = remaining[pivot]
        row, representation = basis[pivot]
        add_to(remaining, row, -coefficient)
        add_to(coordinates, representation, coefficient)
    return remaining, coordinates


def basis_from_fixture(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == FIXTURE_SHA
    fixture = json.loads(raw)
    assert fixture["variables"] == VARIABLES
    pivots = {}
    polynomials = {}
    degrees = {}
    counts = Counter()
    for desc in fixture["basis"]:
        name = desc["id"]
        poly = {tuple(e): c for e, c in desc["polynomial"]}
        inferred = {total_degree(e) for e in poly}
        assert inferred == {desc["derivative_degree"]}
        normalized = {e: Fraction(c, desc["orbit_divisor"])
                      for e, c in bose_monomial(tuple(desc["seed"])).items()}
        assert normalized == poly, name
        row, previous = exact_reduce(poly, pivots)
        assert row, name
        pivot = max(row)
        divisor = row[pivot]
        coords = {name: Fraction(1)}
        add_to(coords, previous, -1)
        pivots[pivot] = ({e: coeff/divisor for e, coeff in row.items()},
                         {k: coeff/divisor for k, coeff in coords.items()})
        polynomials[name] = poly
        degrees[name] = desc["derivative_degree"]
        counts[desc["derivative_degree"]] += 1
    assert counts == {0: 2, 2: 8, 4: 29, 6: 56}
    every_seed = monomials((2, 2, 2, 2), 6)
    assert len(every_seed) == fixture["seed_count"] == 1518
    for seed in every_seed:
        assert not exact_reduce(bose_monomial(seed), pivots)[0]
    print(f"exact abstract basis span, degrees 0,2,4,6: {sorted(counts.items())}; seeds 1518", flush=True)
    return pivots, polynomials, degrees


def extend_modular(poly, basis, prime):
    row = {e: v % prime for e, v in poly.items() if v % prime}
    while row:
        pivot = max(row)
        if pivot not in basis:
            scale = pow(row[pivot], -1, prime)
            basis[pivot] = {e: (v*scale) % prime for e, v in row.items()}
            return True
        scale = row[pivot]
        for e, v in basis[pivot].items():
            value = (row.get(e, 0)-scale*v) % prime
            if value:
                row[e] = value
            elif e in row:
                del row[e]
    return False


def relations(dimension, pivots, fixture_polys, fixture_degrees, prime):
    vector_sets = tuple(combinations(range(7), dimension+1))
    counts = Counter()
    accepted = Counter()
    modular_basis = {}
    records = []
    for row, col in combinations_with_replacement(vector_sets, 2):
        momentum_count = sum(i >= 4 for i in row+col)
        if momentum_count > 6:
            continue
        pol_counts = tuple(row.count(i)+col.count(i) for i in LEGS)
        residual = tuple(2-c for c in pol_counts)
        polynomial = minor(row, col)
        if not polynomial:
            continue
        for multiplier in monomials(residual, 6-momentum_count):
            degree = momentum_count + total_degree(multiplier)
            multiplied = multiply(polynomial, {multiplier: 1})
            symmetric = bose(multiplied)
            counts[degree] += 1
            if not extend_modular(symmetric, modular_basis, prime):
                continue
            accepted[degree] += 1
            remaining, coords = exact_reduce(symmetric, pivots)
            assert not remaining, (dimension, row, col, multiplier, remaining)
            assert all(fixture_degrees[k] == degree for k in coords)
            check = {}
            for name, coefficient in coords.items():
                add_to(check, fixture_polys[name], coefficient)
            assert check == symmetric
            records.append({
                "degree": degree,
                "minor_rows": [INTERNAL_VECTOR_NAMES[i] for i in row],
                "minor_columns": [INTERNAL_VECTOR_NAMES[i] for i in col],
                "multiplier": dict(zip(VARIABLES, multiplier)),
                "bose_contact_coefficients": {k: str(v) for k, v in sorted(coords.items())},
            })
    ordered = dict(sorted(accepted.items()))
    # Separate exact rank test on all selected rows in the 95 contact coordinates.
    # This uses rational arithmetic and leftmost pivots, unlike the monomial
    # reduction over the prime field that selected the candidates.
    contact_pivots = {}
    for record in records:
        row = {name: Fraction(v) for name, v in record["bose_contact_coefficients"].items()}
        for pivot, old in sorted(contact_pivots.items()):
            if pivot in row:
                add_to(row, old, -row[pivot])
        assert row, "selected relation failed exact contact-coordinate rank check"
        pivot = min(row)
        scale = row[pivot]
        contact_pivots[pivot] = {name: v/scale for name, v in row.items()}
    assert len(contact_pivots) == sum(accepted.values())
    print(f"d={dimension}: tested by degree {sorted(counts.items())}; "
          f"independent by degree {list(ordered.items())}; total {sum(accepted.values())}; "
          f"upper rank {95-sum(accepted.values())}; exact rank in C coordinates passed", flush=True)
    return {"dimension": dimension, "candidates": dict(sorted(counts.items())),
            "independent": ordered, "upper_bound": 95-sum(accepted.values()),
            "relations": records}


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--basis", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True)
    args = parser.parse_args()
    basis, polys, degrees = basis_from_fixture(args.basis)
    prime = 1000003
    results = [relations(d, basis, polys, degrees, prime) for d in (3,)]
    assert [r["upper_bound"] for r in results] == [20]
    assert results[0]["independent"] == {0: 1, 2: 3, 4: 22, 6: 49}
    with args.output.open("x", encoding="utf-8") as handle:
        json.dump({"fixture_sha256": FIXTURE_SHA, "prime": prime, "groups": results},
                  handle, indent=2)
        handle.write(chr(10))
