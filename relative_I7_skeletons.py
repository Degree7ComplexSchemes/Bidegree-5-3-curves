"""Census of the maximally inflected I7 skeletons with three isolated tags."""

from collections import Counter
from itertools import combinations, product
from math import prod


def in_arc(start, end, point):
    return 0 < (point - start) % 16 < (end - start) % 16


def residual_degree(oval, tags, signs):
    position = [1 if oval > tag else -1 for tag in tags]
    eta = [(-1)**(index + 1) * signs[tag] for index, tag in enumerate(tags)]
    triple_point = sum(direction * side for direction, side in zip(eta, position))
    return abs(triple_point + prod(position) * signs[oval])


def skeleton_keys(kinds, tags):
    fine = []
    coarser = []
    after_leaf = []
    after_flip = []
    for direction, start in product((1, -1), (0, 8)):
        order = [(start + direction*i) % 16 for i in range(16)]
        fine.append(tuple((kinds[i], i in tags) for i in order))
        mark_count = 0
        runs = []
        for i in order:
            kind = kinds[i]
            if kind in ('J', 'Z'):
                runs.append((kind, mark_count))
                mark_count = 0
            else:
                runs.append((kind, 0))
                mark_count += i in tags
        runs.append(('', mark_count))
        coarser.append(tuple(runs))
        barriers = [i for i in order if kinds[i] == 'J' and
                    'Z' not in (kinds[(i-1)%16], kinds[(i+1)%16])]
        assert len(barriers) == 2
        marks = []
        for i in barriers:
            current = (i + direction) % 16
            count = 0
            while current not in barriers:
                count += current in tags
                current = (current + direction) % 16
            marks.append(count)
        after_leaf.append((tuple(kinds[i] for i in order), tuple(marks)))
        after_flip.append((tuple('L' if j in (1,7,9,15) else kinds[i]
                                 for j, i in enumerate(order)), tuple(marks)))
    return min(fine), min(coarser), min(after_leaf), min(after_flip)


def census():
    fine = {}
    coarser = {}
    after_leaf = {}
    after_flip = {}
    ordered = 0
    witnesses = {}
    for ends in product((False, True), repeat=4):
        kinds = ['A' if i % 2 else 'U' for i in range(16)]
        kinds[0] = kinds[8] = 'Z'
        for k, choose_second in zip((1, 3, 5, 7), ends):
            kinds[16-k if choose_second else k] = 'J'
        ovals = [i for i in range(16) if kinds[i] in ('A', 'U')]
        signs = []
        current = 1
        for kind in kinds:
            signs.append(current)
            if kind in ('J', 'Z'):
                current = -current
        assert current == 1
        for tags in combinations(ovals, 3):
            majority = sum(signs[i] for i in tags)
            if abs(majority) == 3:
                continue
            ordered += 1
            spectator, = [i for i in tags if signs[i] != majority]
            start, end = [i for i in tags if i != spectator]
            if in_arc(start, end, spectator):
                start, end = end, start
            unmarked = [i for i in ovals if i not in tags]
            assert all(signs[i] == majority for i in unmarked if in_arc(start, end, i))
            degree_two = sum(signs[i] == majority for i in unmarked)
            degrees = Counter(residual_degree(oval, tags, signs) for oval in unmarked)
            assert set(degrees) <= {0, 2} and degrees[2] == degree_two
            jumps = tuple(i for i in range(16) if kinds[i] == 'J')
            if (jumps, tags) in [((1, 5, 7, 13), (2, 3, 6)),
                                ((1, 3, 5, 7), (2, 4, 6))]:
                witnesses[jumps] = degree_two
            key, compressed, leaf_key, flip_key = skeleton_keys(kinds, tags)
            assert fine.setdefault(key, degree_two) == degree_two
            assert coarser.setdefault(compressed, degree_two) == degree_two
            assert after_leaf.setdefault(leaf_key, degree_two) == degree_two
            assert after_flip.setdefault(flip_key, degree_two) == degree_two
    assert witnesses == {(1, 5, 7, 13): 3, (1, 3, 5, 7): 7}
    return (ordered, Counter(fine.values()), Counter(coarser.values()),
            Counter(after_leaf.values()), Counter(after_flip.values()))


if __name__ == '__main__':
    ordered, fine, coarser, after_leaf, after_flip = census()
    assert ordered == 1088
    assert fine == {3: 200, 7: 76}
    assert coarser == {3: 20, 7: 12}
    assert after_leaf == {3: 4, 7: 3}
    assert after_flip == {3: 1, 7: 1}
    print(f'{ordered} ordered states, {sum(fine.values())} unoriented states')
    print(f'Before exchanges: {dict(sorted(fine.items()))}')
    print(f'After exchanges:  {dict(sorted(coarser.items()))}')
    print(f'After leaf transfers:  {dict(sorted(after_leaf.items()))}')
    print(f'After leaf flips:  {dict(sorted(after_flip.items()))}')
