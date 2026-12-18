"""Exact finite checks for the EGH preprint. Python 3.8+, no packages.

An integer p denotes F_p, except that p=0 denotes Q. Commutative monomials
are sorted tuples of variable indices, so ascending tuple order within a
degree is descending lex. Tensor words are NOT sorted. All tests run even
under python -O. No finite test here certifies a universal division property.
"""

from fractions import Fraction
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, product
from math import comb, factorial
from random import Random


def check(condition, *context):
    if not condition:
        raise AssertionError(context)


def monomial(*words):
    return tuple(sorted(sum(words, ())))


def add(target, key, value, prime):
    value += target.get(key, 0)
    if prime:
        value %= prime
    if value:
        target[key] = value
    else:
        target.pop(key, None)


def axpy(target, vector, scalar, prime):
    for key, value in vector.items():
        add(target, key, scalar * value, prime)


def apply(matrix, vector, prime):
    result = {}
    for key, scalar in vector.items():
        axpy(result, matrix[key], scalar, prime)
    return result


def insert(pivots, vector, prime):
    row = vector.copy()
    while row:
        lead = min(row)
        scalar = row[lead]
        if lead in pivots:
            axpy(row, pivots[lead], -scalar, prime)
        else:
            if scalar != 1:
                inverse = pow(scalar, -1, prime) if prime else Fraction(1, scalar)
                row = {key: value * inverse % prime if prime else value * inverse
                       for key, value in row.items()}
            pivots[lead] = row
            return True
    return False


def echelon(vectors, prime):
    pivots = {}
    for vector in vectors:
        insert(pivots, vector, prime)
    return pivots


def normal_forms(words, relations, prime):
    pivots = echelon(relations, prime)
    normal = {}
    for word in reversed(words):
        if word not in pivots:
            normal[word] = {word: 1}
        else:
            result = {}
            for tail, scalar in pivots[word].items():
                if tail != word:
                    axpy(result, normal[tail], -scalar, prime)
            normal[word] = result
    return [word for word in words if word not in pivots], normal


def macaulay_rows(size, forms, degree):
    for form in forms:
        order = len(next(iter(form)))
        if degree >= order:
            for extra in combinations_with_replacement(range(size), degree - order):
                yield {monomial(word, extra): scalar for word, scalar in form.items()}


def box(degrees):
    levels = [[] for _ in range(2 + sum(bound - 1 for bound in degrees))]
    for powers in product(*(range(bound) for bound in degrees)):
        word = tuple(index for index, power in enumerate(powers) for _ in range(power))
        levels[len(word)].append(word)
    return [sorted(level) for level in levels]


def shadow(words, target, size):
    return {monomial(word, (index,)) for word in words for index in range(size)} & target


def lex_bounds(levels, size):
    bounds = []
    for source, target in zip(levels, levels[1:]):
        covered = set()
        values = [0]
        for word in source:
            covered.update(shadow([word], set(target), size))
            check(covered == set(target[:len(covered)]), 'lex not closed', word)
            values.append(len(covered))
        bounds.append(values)
    socle = len(levels) - 2
    for degree in range(socle):
        for count, bound in enumerate(bounds[degree]):
            for other, dual in enumerate(bounds[socle - degree - 1]):
                check((other + bound <= len(levels[degree + 1])) ==
                      (count + dual <= len(levels[degree])), 'dual threshold', degree, count, other)
    return bounds


class Quotient:
    def __init__(self, forms, prime):
        self.size = len(forms)
        self.prime = prime
        self.forms = forms
        degrees = [len(next(iter(form))) for form in forms]
        self.levels = box(degrees)
        self.bounds = lex_bounds(self.levels, self.size)
        self.socle = len(self.levels) - 2
        self.basis, self.normal, self.maps = [], [], []
        for degree in range(self.socle + 2):
            words = list(combinations_with_replacement(range(self.size), degree))
            relations = macaulay_rows(self.size, forms, degree)
            basis, normal = normal_forms(words, relations, prime)
            self.basis.append(basis)
            self.normal.append(normal)
            if degree:
                self.maps.append([{word: normal[monomial(word, (index,))]
                                   for word in self.basis[degree - 1]} for index in range(self.size)])
        self.hilbert = list(map(len, self.basis))

    def check_ci(self):
        check(self.hilbert == list(map(len, self.levels)), 'CI Hilbert', self.forms, self.hilbert)
        top = self.basis[self.socle][0]
        for degree in range(self.socle + 1):
            dual = self.basis[self.socle - degree]
            pairing = ({right: value for right in dual
                        if (value := self.normal[self.socle][monomial(left, right)].get(top, 0))}
                       for left in self.basis[degree])
            check(len(echelon(pairing, self.prime)) == len(dual), 'pairing', degree)

    def grow(self, degree, vectors):
        return echelon((apply(matrix, row, self.prime) for row in vectors
                        for matrix in self.maps[degree]), self.prime)


def binary_subspaces(basis):
    for count in range(len(basis) + 1):
        for pivots in combinations(basis, count):
            positions = [(index, word) for index, pivot in enumerate(pivots)
                         for word in basis if word > pivot and word not in pivots]
            for bits in range(1 << len(positions)):
                rows = [{pivot: 1} for pivot in pivots]
                for bit, (index, word) in enumerate(positions):
                    if bits & (1 << bit):
                        rows[index][word] = 1
                yield rows


def flags(basis, prime, rng):
    yield [{word: 1} for word in basis]
    for _ in range(2):
        order = rng.sample(basis, len(basis))
        rows = []
        for index, pivot in enumerate(order):
            row = {pivot: 1}
            for tail in order[index + 1:]:
                if rng.randrange(3) == 0:
                    row[tail] = rng.randrange(1, prime) if prime else rng.choice([-1, 1])
            rows.append(row)
        yield rows


def test_shadows(algebra, rng):
    exhaustive = sampled = 0
    prime = algebra.prime
    for degree, bounds in enumerate(algebra.bounds):
        basis = algebra.basis[degree]
        if prime == 2 and len(basis) <= 6:
            for rows in binary_subspaces(basis):
                rank = len(algebra.grow(degree, rows))
                check(rank >= bounds[len(rows)], 'binary shadow', algebra.forms, degree, rows, rank)
                exhaustive += 1
        else:
            for rows in flags(basis, prime, rng):
                grown = {}
                for count, vector in enumerate(rows, 1):
                    for matrix in algebra.maps[degree]:
                        insert(grown, apply(matrix, vector, prime), prime)
                    check(len(grown) >= bounds[count], 'flag shadow', degree, rows[:count])
                    sampled += 1
    for start in range(1, min(4, algebra.socle + 1)):
        part = {}
        generators = list(algebra.forms)
        for degree, basis in enumerate(algebra.basis[:-1]):
            if degree == start or degree == start + 1:
                for row in list(flags(basis, prime, rng))[-1][:2]:
                    generators.append(row)
                    insert(part, row, prime)
            lex = algebra.levels[degree][:len(part)]
            direct = echelon(macaulay_rows(algebra.size, generators, degree), prime)
            check(len(algebra.normal[degree]) - len(direct) == len(algebra.levels[degree]) - len(lex),
                  'ideal HF', degree, start)
            part = algebra.grow(degree, part.values())
            target = algebra.levels[degree + 1]
            check(shadow(lex, set(target), algebra.size) <= set(target[:len(part)]), 'ideal closure')
    return exhaustive, sampled


def cyclic(size, prime, singular=False):
    forms = []
    for index in range(size):
        pair = tuple(sorted(((index + 1) % size, (index + 2) % size)))
        scalar = -1 if singular or index or prime == 2 else 1
        form = {(index, index): 1, pair: scalar % prime if prime else scalar}
        if prime == 2 and not index and not singular:
            form[0, 1] = 1
        forms.append(form)
    return forms


class Clifford:
    def __init__(self, forms, prime):
        self.prime = prime
        self.indices = range(len(forms))
        self.pairs = {pair: {index: form[pair] for index, form in enumerate(forms) if pair in form}
                      for pair in combinations_with_replacement(self.indices, 2)}
        self.reduce = lru_cache(None)(self._reduce)

    def _reduce(self, word, last=False):
        positions = [pos for pos in range(len(word) - 1) if word[pos] >= word[pos + 1]]
        if not positions:
            return {(word, ()): 1}
        pos = positions[-1 if last else 0]
        high, low = word[pos:pos + 2]
        head, tail = word[:pos], word[pos + 2:]
        result = {}
        if high != low:
            axpy(result, self.reduce(head + (low, high) + tail, last), -1, self.prime)
        for central, value in self.pairs[low, high].items():
            for (exterior, powers), scalar in self.reduce(head + tail, last).items():
                add(result, (exterior, monomial(powers, (central,))), value * scalar, self.prime)
        return result

    def basis(self, degree):
        return [(exterior, powers) for length in range(degree % 2, degree + 1, 2)
                for exterior in combinations(self.indices, length)
                for powers in combinations_with_replacement(self.indices, (degree - length) // 2)]

    def test_operators(self, algebra):
        for word in product(self.indices, repeat=3):
            check(self.reduce(word) == self.reduce(word, True), 'PBW ambiguity', word)
        for length in range(algebra.size + 1):
            for word in combinations(self.indices, length):
                for index in self.indices:
                    operator = {}
                    if index not in word:
                        sign = (-1) ** sum(letter < index for letter in word)
                        add(operator, (monomial(word, (index,)), ()), sign, self.prime)
                    for pos, letter in enumerate(word):
                        if letter <= index:
                            for central, value in self.pairs[letter, index].items():
                                key = word[:pos] + word[pos + 1:], (central,)
                                add(operator, key, (-1) ** pos * value, self.prime)
                    check(operator == self.reduce((index,) + word), 'dual Tate action', index, word)
        square = {}
        for left, right in product(self.indices, repeat=2):
            for coefficient, scalar in self.reduce((left, right)).items():
                add(square, (tuple(sorted((left, right))), coefficient), scalar, self.prime)
        expected = {(term, ((), (index,))): scalar for index, form in enumerate(algebra.forms)
                    for term, scalar in form.items()}
        check(square == expected, 'symbolic square')
        reduced = {}
        for (term, coefficient), scalar in square.items():
            for word, value in algebra.normal[2][term].items():
                add(reduced, (word, coefficient), scalar * value, self.prime)
        check(not reduced, 'square in quotient', reduced)
        check(any(self.reduce((left, right)) != self.reduce((right, left))
                  for left, right in combinations(self.indices, 2)), 'commutative test case')
        surviving = 0
        for word, vector in algebra.normal[algebra.size].items():
            if vector:
                orbit = factorial(algebra.size)
                for index in self.indices:
                    orbit //= factorial(word.count(index))
                surviving += orbit
        check(surviving, 'zero top coefficient')
        return surviving

    def test_strands(self, algebra, cutoff):
        transposes = []
        for maps in algebra.maps:
            transpose = {}
            for index, matrix in enumerate(maps):
                for target, row in matrix.items():
                    for source, scalar in row.items():
                        transpose.setdefault(source, []).append((target, index, scalar))
            transposes.append(transpose)
        for internal in range(1, cutoff + 1):
            previous, kernel = None, len(self.basis(internal))
            for degree in range(1, min(algebra.size, internal) + 1):
                matrix = {}
                coefficients = self.basis(internal - degree)
                check(len(coefficients) == comb(algebra.size + internal - degree - 1,
                                                internal - degree), 'PBW Hilbert')
                for source in algebra.basis[degree]:
                    for exterior, powers in coefficients:
                        column = {}
                        for target, index, scalar in transposes[degree - 1][source]:
                            for (word, extra), value in self.reduce((index,) + exterior).items():
                                add(column, (target, word, monomial(powers, extra)),
                                    scalar * value, self.prime)
                        if previous is not None:
                            check(not apply(previous, column, self.prime), 'd^2', internal, degree)
                        matrix[source, exterior, powers] = column
                rank = len(echelon(matrix.values(), self.prime))
                check(rank == kernel, 'nonexact (5.2)', internal, degree, rank, kernel)
                kernel = len(matrix) - rank
                previous = matrix
            check(not kernel, 'top kernel', internal, kernel)

    def fiber_theta(self, algebra):
        indices = self.indices
        letters = [word for length in range(len(indices) + 1) for word in combinations(indices, length)]
        tensor = list(product(letters, repeat=len(indices)))
        for degree in range(algebra.socle + 1):
            pivots = {}
            for subset in algebra.levels[degree]:
                for vector in tensor:
                    column = {((), vector): 1}
                    for index in subset:
                        output = {}
                        for (term, factors), scalar in column.items():
                            for letter in indices:
                                image = algebra.normal[len(term) + 1][monomial(term, (letter,))]
                                for (word, powers), value in self.reduce((letter,) + factors[index]).items():
                                    if all(power == index for power in powers):
                                        updated = factors[:index] + (word,) + factors[index + 1:]
                                        for target, entry in image.items():
                                            add(output, (target, updated), scalar * value * entry, self.prime)
                        column = output
                    insert(pivots, column, self.prime)
            check(len(pivots) == len(tensor) * algebra.hilbert[degree], 'fiber rank', degree, len(pivots))
        return len(tensor)


ONE = frozenset({(0, 0)})
FIRST = frozenset({(1, 0)})
SECOND = frozenset({(0, 1)})


def weyl(left, right):
    """PBW product of sums of u^a v^b over F2, vu = uv + 1."""
    if left == ONE:
        return right
    if right == ONE:
        return left
    terms = set()
    for first, second in left:
        for third, fourth in right:
            terms ^= {(first + third, second + fourth)}
            if second & third & 1:
                terms ^= {(first + third - 1, second + fourth - 1)}
    return frozenset(terms)


def conjugate(entry):
    return entry ^ frozenset((first - 1, second - 1) for first, second in entry if first & second & 1)


def toggle(vector, word, entry):
    value = vector.get(word, frozenset()) ^ entry
    if value:
        vector[word] = value
    else:
        vector.pop(word, None)


def right_insert(pivots, vector):
    """Fraction-free column elimination over the central localization of the Weyl algebra."""
    while vector:
        lead = min(vector)
        if lead not in pivots:
            pivots[lead] = vector
            return
        column = pivots[lead]
        scalar = column[lead]
        if scalar == vector[lead]:
            norm, factor = ONE, ONE
        else:
            witness = conjugate(scalar)
            norm = weyl(scalar, witness)
            check(norm and all(not ((first | second) & 1) for first, second in norm), 'bad norm')
            factor = weyl(witness, vector[lead])
        vector = {word: weyl(entry, norm) for word, entry in vector.items()}
        for word, entry in column.items():
            toggle(vector, word, weyl(entry, factor))
        check(lead not in vector, 'wrong-sided elimination')


def change_basis(theta, vector):
    result = {}
    for word, scalar in vector.items():
        for target, entry in theta[word].items():
            toggle(result, target, weyl(entry, scalar))
    return result


def box_times(index, vector):
    return {monomial((index,), word): scalar for word, scalar in vector.items() if index not in word}


def weyl_transfer(size, rng):
    forms = [{(index, index): 1} for index in range(size)]
    forms[0][1, 2] = 1
    algebra = Quotient(forms, 2)
    algebra.check_ci()
    check(algebra.levels == algebra.basis, 'unexpected lex initials')
    check(weyl(FIRST, SECOND) ^ weyl(SECOND, FIRST) == ONE, 'commuting coefficients')
    probe = {}
    right_insert(probe, {0: FIRST, 1: SECOND})
    right_insert(probe, {0: weyl(FIRST, SECOND), 1: weyl(SECOND, SECOND)})
    check(len(probe) == 1, 'right dependence')
    right_insert(probe, {0: weyl(SECOND, FIRST), 1: weyl(SECOND, SECOND)})
    check(len(probe) == 2, 'left multiple incorrectly treated as right multiple')
    linear = [{(index,): ONE} for index in range(size)]
    linear[0].update({(1,): FIRST, (2,): SECOND})

    def multiply(operator, vector):
        result = {}
        for letter, coefficient in operator.items():
            for word, scalar in vector.items():
                for target in algebra.normal[len(word) + 1][monomial(letter, word)]:
                    toggle(result, target, weyl(coefficient, scalar))
        return result

    for left, right in product(range(size), repeat=2):
        value = multiply(linear[left], linear[right])
        check(value == multiply(linear[right], linear[left]), 'columns')
        if left == right:
            check(not value, 'nilpotence')
    theta = {(): {(): ONE}}
    for basis in algebra.levels[1:]:
        pivots = {}
        for word in basis:
            theta[word] = multiply(linear[word[0]], theta[word[1:]])
            right_insert(pivots, theta[word])
        check(len(pivots) == len(basis), 'theta rank', basis)
    total = 0
    for degree, basis in enumerate(algebra.basis[:-1]):
        for word in basis:
            check(change_basis(theta, theta[word]) == {word: ONE}, 'theta inverse')
            for index in range(size):
                check(multiply(linear[index], theta[word]) ==
                      change_basis(theta, box_times(index, {word: ONE})), 'intertwining', word, index)
        for rows in flags(basis, 2, rng):
            source, grown, ordinary = {}, {}, {}
            for count, row in enumerate(rows, 1):
                vector = change_basis(theta, {word: ONE for word in row})
                right_insert(source, vector)
                for index in reversed(range(size)):
                    right_insert(grown, box_times(index, vector))
                    insert(ordinary, apply(algebra.maps[degree][index], row, 2), 2)
                leading = shadow(source, set(algebra.levels[degree + 1]), size)
                check(len(source) == count and leading <= grown.keys(), 'lost pivot', degree, count)
                check(len(ordinary) >= len(grown) >= len(leading) >= algebra.bounds[degree][count],
                      'right-D shadow', degree, count)
                total += 1
    return total


def polynomial_power(form, power, prime):
    result = {(): 1}
    for _ in range(power):
        output = {}
        for left, scalar in result.items():
            for right, value in form.items():
                add(output, monomial(left, right), scalar * value, prime)
        result = output
    return result


def test_powers():
    linear = [{(index, index): 1 for index in row} for row in [(0, 1, 2), (0,), (0, 2)]]
    for prime, powers, allowed in [(2, (1, 2, 6), True), (3, (1, 3, 6), True),
                                   (0, (1, 1, 3), True), (0, (1, 2, 2), False)]:
        for system in (cyclic(3, prime), linear):
            algebra = Quotient([polynomial_power(form, power, prime)
                                for form, power in zip(system, powers)], prime)
            algebra.check_ci()
        check((algebra.basis == algebra.levels) == allowed, 'power initials', prime, powers)
    squares = box((2,) * 4)
    cubes = box((3,) * 4)
    small, large = lex_bounds(squares, 4), lex_bounds(cubes, 4)
    check((small[1][2], large[5][2], large[1][2] - len(cubes[2]) + len(squares[2])) == (5, 3, 3),
          'padding gap')


def test_slices_and_lifts():
    partial = cyclic(3, 5)
    Quotient(partial, 5).check_ci()
    for index, form in enumerate(partial):
        form[index, 3] = 1
    ideal = partial + [{(0, 3): 1, (1, 2): 2}, {(1, 3, 3): 1}, {(3,) * 4: 1}]
    levels = box((2, 2, 2))
    segments = {}
    for degree in range(8):
        pivots = echelon(({(word.count(3), tuple(letter for letter in word if letter != 3)): scalar
                            for word, scalar in row.items()}
                           for row in macaulay_rows(4, ideal, degree)), 5)
        original = comb(3 + degree, 3) - len(pivots)
        quotient = 0
        for power in range(degree + 1):
            rest = degree - power
            available = levels[rest] if rest < len(levels) else []
            width = comb(2 + rest, 2) - sum(index == power for index, _ in pivots)
            check(0 <= width <= len(available), 'invalid slice', degree, power)
            quotient += width
            segment = set(available[:len(available) - width])
            segments[rest, power] = segment
            if power:
                check(segments[rest, power - 1] <= segment, 'slice nesting')
            if rest:
                check(shadow(segments[rest - 1, power], set(available), 3) <= segment, 'slice ideal')
        check(quotient == original, 'slice HF', degree)
    check(not quotient, 'slices not exhausted')
    first = {(0, 0): 1, (0, 1): 1, (1, 1): 1}
    second = {(0, 0, 1): 1, (0, 1, 1): 1}
    for prime in (2, 3):
        small = Quotient([first, second], prime)
        small.check_ci()
        for slope in range(prime + 1):
            factor = {(1,): 1} if slope == prime else {(0,): 1}
            if 0 < slope < prime:
                factor[1,] = slope
            lifted = {}
            for word in first:
                for letter, scalar in factor.items():
                    add(lifted, monomial(word, letter), scalar, prime)
            large = Quotient([lifted, second], prime)
            if prime == 2 or slope != 2:
                check(large.hilbert[-1] > 0, 'missed bad linear multiplier')
                continue
            large.check_ci()
            for degree, basis in enumerate(small.basis[:-1]):
                images = [{monomial(word, letter): scalar for letter, scalar in factor.items()}
                          for word in basis]
                rank = len(echelon((apply(large.normal[degree + 1], row, prime) for row in images), prime))
                check(rank == len(basis), 'colon injection', degree)
                check(small.bounds[degree] == large.bounds[degree + 1][:rank + 1], 'shifted shadow')


def tensor(left, right, prime):
    result = {}
    for prefix, scalar in left.items():
        for suffix, value in right.items():
            add(result, prefix + suffix, scalar * value, prime)
    return result


def bracket(left, right, prime):
    result = tensor(left, right, prime)
    axpy(result, tensor(right, left, prime), -1, prime)
    return result


def tensor_power(vector, prime):
    result = {(): 1}
    for _ in range(prime):
        result = tensor(result, vector, prime)
    return result


def wedge(vector, word, prime):
    result = {}
    for letter, scalar in vector.items():
        if letter not in word:
            sign = (-1) ** sum(index < letter for index in word)
            add(result, monomial((letter,), word), sign * scalar, prime)
    return result


def test_periodic(prime, dimension, commutators, directions):
    exterior = [word for degree in range(dimension + 1)
                for word in combinations(range(dimension), degree)]
    differential = {}
    for word in exterior:
        column = {}
        for first, second in combinations(range(len(word)), 2):
            pair = word[first], word[second]
            rest = word[:first] + word[first + 1:second] + word[second + 1:]
            axpy(column, wedge(commutators[pair], rest, prime), (-1) ** (first + second), prime)
        differential[word] = column
    for vector, power in directions:
        negative_ad = {}
        for word in exterior:
            column = {}
            for pos, letter in enumerate(word):
                rest = word[:pos] + word[pos + 1:]
                for index, scalar in vector.items():
                    term = wedge(commutators[index, letter], rest, prime)
                    axpy(column, term, (-1) ** (pos + 1) * scalar, prime)
            negative_ad[word] = column
        periodic = {}
        for word in exterior:
            value = {word: 1}
            for _ in range(prime - 1):
                value = apply(negative_ad, value, prime)
            column = differential[word].copy()
            for term, scalar in value.items():
                axpy(column, wedge(vector, term, prime), scalar, prime)
            axpy(column, wedge(power, word, prime), -1, prime)
            periodic[word] = column
        check(all(not apply(periodic, column, prime) for column in periodic.values()), 'periodic square')
        check(2 * len(echelon(periodic.values(), prime)) == len(exterior), 'periodic homology', vector)
    return len(exterior) // 2


def restricted(prime, order):
    forms = [{(0,) * order: 1, (0,) + (1,) * (order - 1): 1}, {(1,) * order: 1}]
    algebra = Quotient(forms, prime)
    algebra.check_ci()
    pieces = {1: [{(0,): 1}, {(1,): 1}]}
    for degree in range(2, order + 1):
        candidates = [bracket(left, right, prime) for cut in range(1, degree)
                      for left in pieces[cut] for right in pieces[degree - cut]]
        if not degree % prime:
            candidates.extend(tensor_power(row, prime) for row in pieces[degree // prime])
        pieces[degree] = list(echelon(candidates, prime).values())
    words = list(product(range(2), repeat=order))
    symmetric = {}
    for word in words:
        symmetric.setdefault(tuple(sorted(word)), {})[word] = 1
    relations = []
    top_span = echelon(pieces[order], prime)
    for content, orbit in symmetric.items():
        check(not insert(top_span, orbit, prime), 'symmetric sum not restricted', content)
        if 0 < content.count(0) < order:
            relation = orbit.copy()
            for index, form in enumerate(forms):
                add(relation, (index,) * order, -form.get(content, 0), prime)
            relations.append(relation)
    _, project = normal_forms(words, relations, prime)
    pieces[order] = list(echelon((apply(project, row, prime) for row in pieces[order]), prime).values())
    basis = [row for rows in pieces.values() for row in rows]
    pivot = {min(row): index for index, row in enumerate(basis)}
    dimension = len(basis)
    low = sum(len(rows) for degree, rows in pieces.items() if degree <= order // prime)

    def coordinates(vector):
        reduced, result = {}, {}
        for word, scalar in vector.items():
            if len(word) < order:
                add(reduced, word, scalar, prime)
            elif len(word) == order:
                axpy(reduced, project[word], scalar, prime)
        while reduced:
            lead = min(reduced)
            index = pivot[lead]
            result[index] = reduced[lead]
            axpy(reduced, basis[index], -reduced[lead], prime)
        return result

    central = [coordinates({(index,) * order: 1}) for index in range(2)]
    check(len(echelon(central, prime)) == 2, 'central basis')
    for content, orbit in symmetric.items():
        expected = {}
        for index, form in enumerate(forms):
            axpy(expected, central[index], form.get(content, 0), prime)
        check(coordinates(orbit) == expected, 'restricted power identity', content)
    products = [[{(): 1}]] + [[] for _ in range(order - 1)]
    for index, row in enumerate(basis):
        weight = len(min(row))
        for degree in reversed(range(order - weight)):
            for prefix in products[degree]:
                value = prefix
                for exponent in range(1, (order - 1 - degree) // weight + 1):
                    if index < low and exponent == prime:
                        break
                    value = tensor(value, row, prime)
                    products[degree + exponent * weight].append(value)
    for degree, layer in enumerate(products):
        check(len(layer) == len(echelon(layer, prime)) == 2 ** degree, 'low PBW', degree)
    commutators = {(left, right): coordinates(bracket(basis[left], basis[right], prime))
                   for left, right in product(range(dimension), repeat=2)}
    directions = []
    for coefficients in product(range(prime), repeat=low):
        if not any(coefficients):
            continue
        vector = {index: value for index, value in enumerate(coefficients) if value}
        power = coordinates(tensor_power(apply(basis, vector, prime), prime))
        check(len(echelon([vector, power], prime)) == 2, 'restricted dependence', vector)
        directions.append((vector, power))
    rank = test_periodic(prime, dimension, commutators, directions)
    print('restricted p={} q={} dim(g)={} dim(E)={} directions={} periodic rank={}/{}'.format(
        prime, order, dimension, low, len(directions), rank, 2 * rank))


def test_mixed():
    for twist in (False, True):
        forms = [{(index,) * degree: 1} for index, degree in enumerate((2, 3, 4))]
        if twist:
            forms[0][1, 2] = 1
        algebra = Quotient(forms, 2)
        algebra.check_ci()
        counts = []
        for degree, bounds in enumerate(algebra.bounds):
            minima = [100] * len(bounds)
            count = 0
            for rows in binary_subspaces(algebra.basis[degree]):
                count += 1
                rank = len(algebra.grow(degree, rows))
                minima[len(rows)] = min(minima[len(rows)], rank)
            check(all(actual >= bound for actual, bound in zip(minima, bounds)), 'mixed shadow')
            if not twist:
                check(minima == bounds, 'pure minima')
            if degree == 2:
                check(minima == [0, 2, 3, 4, 5, 6], 'degree 2 minima')
            if degree == 4:
                check(minima == [0, 1, 2, 3 if twist else 2, 3, 3], 'degree 4 minima')
            counts.append(count)
        check(counts == [2, 16, 374, 2825, 374, 16, 2], 'subspace counts')


def negative_control():
    algebra = Quotient(cyclic(3, 5, singular=True), 5)
    check(algebra.hilbert[-1] > 0, 'missed nonregular sequence')
    coefficients = Clifford(algebra.forms, 5)
    square = {}
    for pair in product(range(3), repeat=2):
        axpy(square, coefficients.reduce(pair), 1, 5)
    check(not square, 'missed square-zero coefficient')


def main():
    negative_control()
    print('Control: singular cyclic triple has H(4)>0 and (e0+e1+e2)^2=0')
    for size in range(3, 8):
        for prime in (2, 5, 0):
            algebra = Quotient(cyclic(size, prime), prime)
            algebra.check_ci()
            coefficients = Clifford(algebra.forms, prime)
            surviving = coefficients.test_operators(algebra)
            cutoff = size + 1
            coefficients.test_strands(algebra, cutoff)
            exhaustive, flags_checked = test_shadows(algebra, Random(1000 * size + prime))
            fiber = coefficients.fiber_theta(algebra) if size == 3 else None
            print('n={} k={} H={} top={} strands=1..{} exhaustive={} flag_steps={}{}'.format(
                size, 'F' + str(prime) if prime else 'Q', algebra.hilbert, surviving, cutoff,
                exhaustive, flags_checked, ' fiber_dim=' + str(fiber) if fiber else ''))
        print('n={} Weyl right-D flag_steps={}'.format(size, weyl_transfer(size, Random(100 + size))))
    restricted(3, 3)
    restricted(2, 4)
    test_mixed()
    test_slices_and_lifts()
    test_powers()
    print('Mixed (2,3,4): 3609 subspaces per algebra; slices, lifts, power initials and padding passed')
    print('PASS: finite local checks only')


if __name__ == '__main__':
    main()
