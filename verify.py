#!/usr/bin/env python3
"""Exact checks for the equal-degree and section-module arguments (Python >= 3.8).

Run python3 verify.py. Characteristic 0 means rational arithmetic.
The finite checks do not prove generic division, Chow localization, or EGH.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, product
from math import prod
from platform import python_implementation, python_version
from random import Random

__version__ = '2.1.0'
SCALAR_SEED = 202612
SECTION_SEED = 11235


def accumulate(target, source, scale, prime=0):
    for column, value in source.items():
        value = target.get(column, 0) + scale * value
        if prime:
            value %= prime
        if value:
            target[column] = value
        else:
            target.pop(column, None)


class Span:
    """Sparse forward echelon form, with exact, normalized leading entries."""

    def __init__(self, prime=0):
        self.prime = prime
        self.rows = {}

    def __len__(self):
        return len(self.rows)

    def add(self, vector):
        prime = self.prime
        row = {}
        accumulate(row, vector, 1, prime)
        while row:
            pivot = min(row)
            lead = row[pivot]
            if pivot in self.rows:
                accumulate(row, self.rows[pivot], -lead, prime)
                continue
            if lead != 1:
                inverse = pow(lead, -1, prime) if prime else (
                    -1 if lead == -1 else Fraction(1) / lead)
                normalized = {}
                accumulate(normalized, row, inverse, prime)
                row = normalized
            self.rows[pivot] = row
            return True
        return False


def increment(word, axis, amount=1):
    return word[:axis] + (word[axis] + amount,) + word[axis + 1:]


@lru_cache(None)
def monomials(width, degree):
    if degree < 0:
        return ()
    if width == 1:
        return ((degree,),)
    return tuple((head,) + tail for head in range(degree, -1, -1)
                 for tail in monomials(width - 1, degree - head))


@lru_cache(None)
def box(degrees):
    layers = [[] for _ in range(sum(degrees) - len(degrees) + 2)]
    for word in product(*(range(bound) for bound in degrees)):
        layers[sum(word)].append(word)
    return tuple(tuple(reversed(layer)) for layer in layers)


@lru_cache(None)
def shadows(degrees, degree):
    layer, following = box(degrees)[degree:degree + 2]
    positions = {word: index for index, word in enumerate(following)}
    sizes = [0]
    masks = []
    union = 0
    for word in layer:
        mask = sum(1 << positions[increment(word, axis)]
                   for axis, bound in enumerate(degrees) if word[axis] + 1 < bound)
        masks.append(mask)
        union |= mask
        assert union == (1 << union.bit_length()) - 1, (degrees, degree, word)
        sizes.append(union.bit_length())
    assert sizes[-1] == len(following)
    return sizes, masks


def check_boxes():
    subsets = 0
    for degrees in ((2, 2, 2, 2), (2, 3, 3), (3, 3, 4), (2, 2, 3, 3)):
        for degree in range(len(box(degrees)) - 1):
            sizes, masks = shadows(degrees, degree)
            for count, minimum in enumerate(sizes):
                for chosen in combinations(masks, count):
                    union = 0
                    for mask in chosen:
                        union |= mask
                    assert bin(union).count('1') >= minimum, (degrees, degree, chosen)
                    subsets += 1
    for prefix in ((2, 2), (2, 4), (3, 3), (2, 2, 2), (2, 3, 4)):
        last = sum(prefix) - len(prefix)
        degrees = prefix + (last,)
        sizes, _ = shadows(degrees, last - 1)
        assert len(sizes) == prod(prefix) == sizes[-1] + 1
        assert all(size == count + 1 for count, size in enumerate(sizes)
                   if 0 < count < len(sizes) - 1)
    sizes, masks = shadows((3, 2), 1)
    assert sizes[1] == 2 and bin(masks[1]).count('1') == 1
    print('Box subsets:', subsets, '| borderline prefixes: 5 | unordered (3,2) control: 1 < 2')


def equations(degrees, family, extra=0):
    """The 'singular' control has the common point (1,...,1)."""
    width = len(degrees) + extra
    zero = (0,) * width
    forms = []
    for axis, degree in enumerate(degrees):
        form = {increment(zero, axis, degree): 1}
        if family == 'feedback':
            if axis + 1 < width:
                form[increment(increment(zero, axis, degree - 1), axis + 1)] = -1
            else:
                tail = increment(zero, axis, degree - 2)
                form[increment(tail, 0, 2)] = 1
                form[increment(increment(tail, 0), 1)] = -1
        elif family in ('cycle', 'singular'):
            tail = increment(zero, axis, degree - 2)
            tail = increment(increment(tail, (axis + 1) % width), (axis + 2) % width)
            form[tail] = -2 if axis == width - 1 and family == 'cycle' else -1
        elif family != 'powers':
            raise ValueError(family)
        forms.append(form)
    return forms


def quotient_piece(degrees, forms, degree, prime):
    """Compute S_t/I_t from ALL Macaulay rows, without assuming a box basis."""
    width = len(next(iter(forms[0])))
    ambient = monomials(width, degree)
    positions = {word: index for index, word in enumerate(ambient)}
    relations = Span(prime)
    for bound, form in zip(degrees, forms):
        for multiplier in monomials(width, degree - bound):
            row = {positions[tuple(left + right for left, right in zip(multiplier, term))]: coeff
                   for term, coeff in form.items()}
            relations.add(row)
    basis = [word for index, word in enumerate(ambient) if index not in relations.rows]
    normal = {word: {index: 1} for index, word in enumerate(basis)}
    for pivot in sorted(relations.rows, reverse=True):
        vector = {}
        for column, value in relations.rows[pivot].items():
            if column != pivot:
                accumulate(vector, normal[ambient[column]], -value, prime)
        normal[ambient[pivot]] = vector
    return basis, normal


def apply_map(images, vector, prime):
    result = {}
    for column, value in vector.items():
        accumulate(result, images[column], value, prime)
    return result


def binary_exhaustion(maps, sizes):
    """All subspaces, not just coordinate subsets, by unique binary RREF."""
    width = len(sizes) - 1
    images = [[sum(1 << column for column in vector) for vector in operator]
              for operator in maps]
    tables = []
    for operator in images:
        table = [0]
        for mask in operator:
            table += [value ^ mask for value in table]
        tables.append(table)
    count = 0
    for rank, bound in enumerate(sizes):
        for pivots in combinations(range(width), rank):
            slots = [(row, column) for row, pivot in enumerate(pivots)
                     for column in range(pivot + 1, width) if column not in pivots]
            for pattern in range(1 << len(slots)):
                vectors = [1 << pivot for pivot in pivots]
                for bit, (row, column) in enumerate(slots):
                    if pattern & (1 << bit):
                        vectors[row] |= 1 << column
                leading = {}
                for vector in vectors:
                    for table in tables:
                        value = table[vector]
                        while value and value.bit_length() in leading:
                            value ^= leading[value.bit_length()]
                        if value:
                            leading[value.bit_length()] = value
                assert len(leading) >= bound, (vectors, leading, bound)
                count += 1
    return count


def test_quotient(degrees, family, prime, extra=0):
    """Restart the mixed-flag stream per system, then advance in degree order."""
    forms = equations(degrees, family, extra)
    rng = Random(SCALAR_SEED + prime)
    previous = None
    previous_maps = None
    flags = exhaustive = 0
    through = 2 * max(degrees) + 1 if extra else sum(degrees) - len(degrees) + 1
    bounds = degrees + (through + 1,) * extra
    layers = box(bounds)[:through + 1]
    for degree, layer in enumerate(layers):
        basis, normal = quotient_piece(degrees, forms, degree, prime)
        context = (degrees, family, prime, extra, degree)
        assert len(basis) == len(layer), (context, len(basis), len(layer))
        if previous is not None:
            maps = [[normal[increment(word, axis)] for word in previous]
                    for axis in range(len(bounds))]
            if previous_maps is not None:
                for first, second in combinations(range(len(bounds)), 2):
                    for left, right in zip(previous_maps[first], previous_maps[second]):
                        assert apply_map(maps[second], left, prime) == apply_map(
                            maps[first], right, prime), (context, first, second)
            sizes, _ = shadows(bounds, degree - 1)
            if prime == 2 and bounds == (3, 3, 3):
                exhaustive += binary_exhaustion(maps, sizes)
            for mode in ('lex', 'reverse', 'mixed'):
                order = list(range(len(previous)))
                if mode == 'reverse':
                    order.reverse()
                if mode == 'mixed':
                    rng.shuffle(order)
                inputs, outputs = Span(prime), Span(prime)
                for index, pivot in enumerate(order):
                    vector = {pivot: 1}
                    if mode == 'mixed':
                        for column in rng.sample(order[index + 1:], min(3, len(order) - index - 1)):
                            vector[column] = rng.choice((-1, 1, 2))
                    assert inputs.add(vector)
                    for operator in maps:
                        outputs.add(apply_map(operator, vector, prime))
                    assert len(outputs) >= sizes[len(inputs)], (
                        context, mode, len(inputs), len(outputs), sizes[len(inputs)])
                    flags += 1
                assert len(outputs) == len(basis), context
            previous_maps = maps
        previous = basis
    assert bool(previous) == bool(extra), (degrees, family, prime, extra)
    return flags, exhaustive


def check_quotients():
    cases = flags = exhaustive = 0
    for width, degree in product((3, 4, 5), (3, 4)):
        degrees = (degree,) * width
        for family, prime in product(('feedback', 'cycle'), (0, 2, 3, 5, 7)):
            sampled, full = test_quotient(degrees, family, prime)
            flags += sampled
            exhaustive += full
            cases += 1
        print('n=%d d=%d | two systems x Q,F2,F3,F5,F7 | Hilbert:' % (width, degree),
              [len(layer) for layer in box(degrees)], flush=True)
    for degrees in ((2, 3, 4, 4), (2, 3, 3, 4, 4)):
        for prime in (0, 2, 3, 5, 7):
            sampled, _ = test_quotient(degrees, 'cycle', prime)
            flags += sampled
            cases += 1
    degrees = (3, 3, 3)
    for prime in (0, 2, 3):
        basis, _ = quotient_piece(degrees, equations(degrees, 'singular'), 7, prime)
        assert basis, ('missed nonregular control', prime)
    print('Regular systems:', cases, '| flag prefixes:', flags,
          '| exhaustive binary subspaces:', exhaustive, '| nonregular controls: 3')
    extensions = (((6,), 'powers', 0), ((2, 2, 2), 'cycle', 0),
                  ((6, 6, 6), 'cycle', 0), ((2, 2), 'feedback', 2),
                  ((6, 6), 'feedback', 1))
    flags = full_cases = partial_cases = 0
    for (degrees, family, extra), prime in product(extensions, (0, 2, 3, 5, 7)):
        sampled, _ = test_quotient(degrees, family, prime, extra)
        flags += sampled
        if extra:
            partial_cases += 1
        else:
            full_cases += 1
    print('Additional full systems:', full_cases, '| partial systems:', partial_cases,
          '| flag prefixes:', flags)


def vanishes(coefficients, order, prime):
    """Reduce a polynomial in the clock modulo Phi_order, then modulo prime."""
    cyclotomic = {1: (-1, 1), 2: (1, 1), 3: (1, 1, 1), 4: (1, 0, 1),
                  5: (1, 1, 1, 1, 1), 6: (1, -1, 1)}[order]
    remainder = dict(coefficients)
    while remainder and max(remainder) >= len(cyclotomic) - 1:
        high = max(remainder)
        offset = high + 1 - len(cyclotomic)
        divisor = {offset + index: value for index, value in enumerate(cyclotomic)}
        accumulate(remainder, divisor, -remainder[high])
    return all(not (value % prime if prime else value) for value in remainder.values())


def gaussian_row(degree):
    row = [{0: 1}]
    for _ in range(degree):
        following = [{} for _ in range(len(row) + 1)]
        for count, coeff in enumerate(row):
            accumulate(following[count], {power + count: value for power, value in coeff.items()}, 1)
            accumulate(following[count + 1], coeff, 1)
        row = following
    return row


def shift(state, block, degree, step=1):
    return state[:block] + ((state[block] + step) % degree,) + state[block + 1:]


def check_conjugation(state, degree, order):
    def weight(indices):
        return {pair: 1 for pair in enumerate(indices)}

    for moving, slot in enumerate(state):
        target = shift(state, moving, degree)
        change = weight(target)
        accumulate(change, weight(state), -1)
        assert change == {(moving, slot): -1, (moving, target[moving]): 1}
        for rotated in range(len(state)):
            before = shift(state, rotated, degree, -1)
            assert shift(shift(before, moving, degree), rotated, degree) == target
            assert (slot - int(moving == rotated)) % degree == before[moving]
            correction = int(moving > rotated)
            assert (sum(state[:moving]) - correction - sum(before[:moving])) % order == 0
            if order > 1 and correction:
                assert (sum(state[:moving]) - sum(before[:moving])) % order != 0


def check_pencil(degree, blocks, prime, order):
    """Expand every path, treating all ell_(b,a) as independent symbols."""
    for start in product(range(degree), repeat=blocks):
        check_conjugation(start, degree, order)
        terms = {}
        for path in product(range(blocks), repeat=degree):
            state = start
            power = 0
            labels = []
            for moving in path:
                power += sum(state[:moving])
                labels.append((moving, state[moving]))
                state = shift(state, moving, degree)
            polynomial = terms.setdefault((state, tuple(sorted(labels))), {})
            polynomial[power] = polynomial.get(power, 0) + 1
        for block in range(blocks):
            diagonal = tuple((block, slot) for slot in range(degree))
            accumulate(terms[start, diagonal], {0: 1}, -1)
        for key, polynomial in terms.items():
            assert vanishes(polynomial, order, prime), (degree, prime, start, key, polynomial)


def check_cyclic():
    cases = 0
    for degree, prime in product((2, 3, 4, 5, 6), (0, 2, 3, 5, 7)):
        order = degree
        while prime and order % prime == 0:
            order //= prime
        row = gaussian_row(degree)
        assert row[0] == row[-1] == {0: 1}
        assert all(vanishes(coeff, order, prime) for coeff in row[1:-1]), (degree, prime)
        check_pencil(degree, 2, prime, order)
        cases += 1
        if degree in (3, 4):
            check_pencil(degree, 3, prime, order)
            cases += 1
    assert not vanishes(gaussian_row(3)[1], 1, 7)
    print('Symbolic cyclic pencils:', cases, '| Gaussian rows: 25')


def check_diagonal():
    """Compare independent rotations with squarefree terms surviving the diagonal."""
    tested = 0
    for degree, blocks, copies in ((3, 4, 1), (3, 2, 2), (4, 2, 2), (4, 3, 1)):
        initial = (0,) * (blocks * copies)
        seen, pending = {initial}, [initial]
        while pending:
            state = pending.pop()
            for axis in range(len(state)):
                target = shift(state, axis, degree)
                if target not in seen:
                    pending.append(target)
                    seen.add(target)
        surviving = set()
        for subset in combinations(range(degree * len(initial)), len(initial)):
            tested += 1
            occupied = {index // degree for index in subset}
            if len(occupied) == len(initial):
                families = [index // (degree * blocks) for index in subset]
                assert all(families.count(copy) == blocks for copy in range(copies))
                surviving.add(tuple(index % degree for index in subset))
        assert surviving == seen
        assert sum(-7 for _ in surviving) == -7 * degree ** len(initial)
    print('Rotation orbits: 4 | squarefree terms in diagonal degree:', tested)


def check_incidence():
    """Binary cubic contraction certificate over Z, on both charts of P^1."""
    matrix = [[{}, {}], [{}, {}]]
    for first, second, omitted in product('ab', 'cd', (0, 1)):
        count = int(first == 'b') + int(second == 'd') + omitted
        if count in (1, 2):
            matrix[count - 1][omitted][first + second] = 1

    def times(poly, letter):
        return {''.join(sorted(term + letter)): coeff for term, coeff in poly.items()}

    def leading(poly):
        weights = {term: 3 * term.count('a') + 2 * term.count('c') for term in poly}
        top = [term for term in poly if weights[term] == max(weights.values())]
        assert len(top) == 1 and poly[top[0]] == 1 and 't' not in top[0]
        return top[0]

    for chart in (0, 1):
        swap = str.maketrans('abcd', 'badc' if chart else 'abcd')
        contractions = []
        for column in (chart, 1 - chart):
            entry = dict(matrix[chart][column])
            accumulate(entry, times(matrix[1 - chart][column], 't'), 1)
            contractions.append({''.join(sorted(term.translate(swap))): value
                                 for term, value in entry.items()})
        first, second = contractions
        combination = times(first, 'c')
        accumulate(combination, times(second, 'd'), -1)
        assert leading(first) == 'ad' and leading(combination) == 'bcc'
        assert set(leading(first)).isdisjoint(leading(combination))
    print('Binary cubic incidence: coprime unit-leading terms on both dual charts')


def check_quaternion_layers():
    """Test layer transfer with Y=i*x1+j*x2+k*x4 and Z=x5 over Hamilton's H(Q).

    Columns are Y^a Z^b x^beta times a right unit 1,i,j,k. On those columns
    x4 acts by Y*(-k) + x1*(-j) + x2*i, with coefficients BEFORE the unit.
    Test cyclic generation and the original central equations independently.
    """
    units = ((1, 2, 3, 4), (2, -1, 4, -3), (3, -4, -1, 2), (4, 3, -2, -1))
    prefix = (2, 3, 3)
    degrees = prefix + (4, 4)
    bounds = (4, 4) + prefix
    states = sorted(product(*(range(bound) for bound in bounds)),
                    key=lambda state: (sum(state[:2]), state))
    positions = {state: index for index, state in enumerate(states)}

    def move(vector, axis, left=1):
        result = {}
        for column, coeff in vector.items():
            state = states[column // 4]
            if state[axis] + 1 == bounds[axis]:
                continue
            target = positions[increment(state, axis)]
            signed = units[abs(left) - 1][column % 4] * (1 if left > 0 else -1)
            result[4 * target + abs(signed) - 1] = coeff if signed > 0 else -coeff
        return result

    def translate(vector, right):
        result = {}
        for column, coeff in vector.items():
            signed = units[column % 4][right]
            result[4 * (column // 4) + abs(signed) - 1] = coeff if signed > 0 else -coeff
        return result

    def variable(vector, axis):
        if axis != 3:
            return move(vector, (2, 3, 4, None, 1)[axis])
        result = move(vector, 0, -4)
        accumulate(result, move(vector, 2, -3), 1)
        accumulate(result, move(vector, 3, 2), 1)
        return result

    def sum_squares(vector):
        result = {}
        for axis in (0, 1, 3):
            accumulate(result, variable(variable(vector, axis), axis), 1)
        return result

    def project(vector, alpha):
        return {key: value for key, value in vector.items() if states[key // 4][:2] == alpha}

    def layers(space):
        parts = {}
        for pivot, row in space.rows.items():
            alpha = states[pivot // 4][:2]
            part = parts.setdefault(alpha, Span())
            assert part.add(project(row, alpha))
        assert all(len(part) % 4 == 0 for part in parts.values())
        assert sum(map(len, parts.values())) == len(space)
        return parts

    for column in range(4 * len(states)):
        vector = {column: 1}
        for first, second in combinations(range(5), 2):
            assert variable(variable(vector, first), second) == variable(variable(vector, second), first)
        for axis in (0, 1, 2, 4):
            image = vector
            for _ in range(degrees[axis]):
                image = variable(image, axis)
            assert not image
        assert not sum_squares(sum_squares(vector))

    rng = Random(SECTION_SEED)
    checked = incoming = 0
    critical = proper = sharp = 0
    critical_degree = prefix[-1] - 1
    critical_width = len(box(prefix)[critical_degree])
    for degree, words in enumerate(box(degrees)[:-1]):
        columns = []
        full = Span()
        for word in words:
            vector = {0: 1}
            for axis, power in enumerate(word):
                for _ in range(power):
                    vector = variable(vector, axis)
            pencil = {}
            for axis, right in ((0, 1), (1, 2), (3, 3)):
                accumulate(pencil, translate(variable(vector, axis), right), 1)
            assert pencil == move(vector, 0)
            columns.append(vector)
            for right in range(4):
                assert full.add(translate(vector, right))
        assert len(full) == 4 * len(words) == 4 * sum(sum(state) == degree for state in states)
        sizes, _ = shadows(degrees, degree)
        for mode in ('prefix', 'mixed'):
            candidates = list(columns)
            if mode == 'mixed':
                rng.shuffle(candidates)
            inputs, outputs = Span(), Span()
            for index in range(max(1, len(words) // 3)):
                vector = dict(candidates[index])
                if mode == 'mixed' and index + 1 < len(words):
                    accumulate(vector, candidates[index + 1], -1)
                for right in range(4):
                    row = translate(vector, right)
                    assert inputs.add(row)
                    for axis in range(5):
                        outputs.add(variable(row, axis))
            assert len(outputs) >= 4 * sizes[len(inputs) // 4]
            output_layers = layers(outputs)
            for alpha, part in layers(inputs).items():
                shadow = Span()
                for row in part.rows.values():
                    for axis in range(5):
                        head = project(variable(row, axis), alpha)
                        shadow.add(head)
                        if head:
                            assert not output_layers[alpha].add(head), (degree, alpha, 'diagonal')
                    for axis in (0, 1):
                        image = move(row, axis)
                        if image:
                            target = increment(alpha, axis)
                            assert not output_layers[target].add(image), (degree, alpha, 'shift')
                            incoming += 1
                residual = degree - sum(alpha)
                dimension = len(part) // 4
                minimum = shadows(prefix, residual)[0][dimension]
                assert len(shadow) % 4 == 0 and len(shadow) >= 4 * minimum
                if residual == critical_degree:
                    critical += 1
                    if 0 < dimension < critical_width:
                        proper += 1
                        assert minimum == dimension + 1
                        sharp += len(shadow) == 4 * minimum
                checked += 1
    print('H(Q) | scalar columns:', 4 * len(states), '| leading layers:', checked,
          '| incoming Q-basis rows:', incoming)
    print('Residual (2,3,3) degree 2 | layers:', critical,
          '| nonzero proper:', proper, '| sharp among these:', sharp)


def main():
    if not __debug__:
        raise SystemExit('Assertions required; run without -O or PYTHONOPTIMIZE.')
    print('Verifier', __version__, '|', python_implementation(), python_version(),
          '| seeds: scalar', SCALAR_SEED, '+ characteristic, section', SECTION_SEED)
    check_cyclic()
    check_diagonal()
    check_incidence()
    check_boxes()
    check_quaternion_layers()
    check_quotients()
    print('PASS: finite checks only; no generic division or EGH certification.')


if __name__ == '__main__':
    main()
