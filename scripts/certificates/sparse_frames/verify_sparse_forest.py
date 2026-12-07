#!/usr/bin/env python3
"""Replay moving-root stars, dyadic state-prep grafts, and sparse forest identities."""

from dataclasses import dataclass
from fractions import Fraction
from math import atan2, cos, log2, sin

import numpy as np


TOL = 1e-11


@dataclass
class Tree:
    rep: int
    left: "Tree | None" = None
    right: "Tree | None" = None
    theta: float = 0.0

    def leaves(self):
        if self.left is None:
            return [self.rep]
        return self.left.leaves() + self.right.leaves()

    def support(self):
        return set(self.leaves())


def rotation(size, left, right, theta):
    result = np.eye(size)
    result[np.ix_([left, right], [left, right])] = [[cos(theta), -sin(theta)], [sin(theta), cos(theta)]]
    return result


def apply_word(size, word):
    result = np.eye(size)
    for left, right, theta in word:
        result = rotation(size, left, right, theta) @ result
    return result


def temporal_tree(v, outgoing):
    def continuation(index):
        if index == len(outgoing[v]):
            return Tree(v)
        child, theta = outgoing[v][index]
        return Tree(v, continuation(index + 1), temporal_tree(child, outgoing), theta)

    return continuation(0)


def macro(tree):
    output = []
    path = []
    current = tree
    while current.left is not None:
        first, second = current.left, current.right
        if len(first.leaves()) >= len(second.leaves()):
            heavy, light = first, second
        else:
            heavy, light = second, first
        path.append((current, heavy.rep))
        output.append(light)
        current = heavy
    output.append(current)
    output.sort(key=lambda x: x.rep != tree.rep)
    assert output[0].rep == tree.rep
    assert len({x.rep for x in output}) == len(output)
    return path, output


def moving_star(size, center, path):
    permutation = np.eye(size)
    ordinary = np.eye(size)
    star = []
    used = {center}
    for node, next_rep in path:
        left, right = node.left.rep, node.right.rep
        gate = rotation(size, left, right, node.theta)
        ordinary = gate @ ordinary
        carrier = int(np.argmax(permutation[:, center]))
        assert carrier in (left, right)
        other = right if carrier == left else left
        virtual = int(np.argmax(permutation[other]))
        assert virtual not in used
        used.add(virtual)
        swap = np.eye(size)
        if carrier != next_rep:
            swap[[carrier, next_rep]] = swap[[next_rep, carrier]]
        local = permutation.T @ swap.T @ gate @ permutation
        block = local[np.ix_([center, virtual], [center, virtual])]
        lifted = np.eye(size)
        lifted[np.ix_([center, virtual], [center, virtual])] = block
        assert np.linalg.norm(local - lifted, ord=2) < TOL
        star.append((virtual, block))
        permutation = swap @ permutation
    return ordinary, permutation, star


def balanced_star(size, center, factors):
    """Factor a star using real 1-vs-2 CSD at each interval."""
    if len(factors) == 1:
        leaf, block = factors[0]
        matrix = np.eye(size)
        matrix[np.ix_([center, leaf], [center, leaf])] = block
        return leaf, np.eye(size), matrix, np.eye(size)
    length = len(factors) // 2
    left, ul, rl, vl = balanced_star(size, center, factors[:length])
    right, ur, rr, vr = balanced_star(size, center, factors[length:])
    inds = [center, left, right]
    core = (rr @ rl)[np.ix_(inds, inds)]
    c = np.clip(core[0, 0], -1.0, 1.0)
    s = np.sqrt(max(0, 1 - c * c))
    if s > 1e-8:
        u = core[1:, 0] / s
        v = -core[0, 1:] / s
        u /= np.linalg.norm(u)
        v /= np.linalg.norm(v)
        u2 = np.column_stack([u, [-u[1], u[0]]])
        v2 = np.column_stack([v, [-v[1], v[0]]])
    else:
        c = np.copysign(1.0, c)
        s = 0.0
        u2 = core[1:, 1:]
        v2 = np.diag([c, 1.0])
    iu = np.eye(3)
    iv = np.eye(3)
    iu[1:, 1:] = u2
    iv[1:, 1:] = v2
    diagonal = (iu.T @ core @ iv)[2, 2]
    middle = np.array([[c, -s, 0], [s, c, 0], [0, 0, np.copysign(1.0, diagonal)]])
    assert np.linalg.norm(core - iu @ middle @ iv.T, ord=2) < 1e-7

    outer_u = np.eye(size)
    outer_v = np.eye(size)
    outer_u[np.ix_([left, right], [left, right])] = u2
    outer_v[np.ix_([left, right], [left, right])] = v2
    rest = (rr @ rl).copy()
    rest[np.ix_(inds, inds)] = middle
    return left, ul @ ur @ outer_u, rest, vl @ vr @ outer_v


def weighted_shape(items):
    counts = [len(x.leaves()) for x in items]
    total = sum(counts)
    prefix = 0
    paths = {}
    for item, count in zip(items, counts):
        depth = 1
        capacity = count
        while capacity < total:
            capacity *= 2
            depth += 1
        midpoint = Fraction(2 * prefix + count, 2 * total)
        code = str(format(int(midpoint * (1 << depth)), f"0{depth}b"))
        assert all(not code.startswith(c) and not c.startswith(code) for c in paths)
        paths[code] = Tree(item.rep)
        prefix += count

    def clean(node):
        if node in paths:
            return paths[node]
        branches = [clean(node + bit) for bit in "01" if any(p.startswith(node + bit) for p in paths)]
        if len(branches) == 1:
            return branches[0]
        return Tree(branches[0].rep, *branches)

    return clean("")


def prepare(shape, vector):
    if shape.left is None:
        return []
    left, right = shape.left, shape.right
    left_norm = np.linalg.norm(vector[left.leaves()])
    right_norm = np.linalg.norm(vector[right.leaves()])
    theta = atan2(right_norm, left_norm)
    return [(left.rep, right.rep, theta)] + prepare(left, vector) + prepare(right, vector)


def graft(shape, replacements):
    if shape.left is None:
        return replacements.get(shape.rep, Tree(shape.rep))
    left = graft(shape.left, replacements)
    right = graft(shape.right, replacements)
    assert left.rep == shape.left.rep
    assert right.rep == shape.right.rep
    return Tree(left.rep, left, right)


def assigned_paths(tree, prefix=""):
    if tree.left is None:
        return {tree.rep: prefix}
    return assigned_paths(tree.left, prefix + "0") | assigned_paths(tree.right, prefix + "1")


def all_shape_pairs(tree, prefix=""):
    if tree.left is None:
        return []
    return [(prefix, tree.left.rep, tree.right.rep)] + all_shape_pairs(tree.left, prefix + "0") + all_shape_pairs(tree.right, prefix + "1")


def run_forest(outgoing, roots):
    size = len(outgoing)
    original_word = [(v, w, theta) for v, children in enumerate(outgoing) for w, theta in children]
    original = apply_word(size, original_word)
    records = []

    def visit(tree):
        if tree.left is None:
            return tree
        path, outputs = macro(tree)
        w, permutation, star = moving_star(size, tree.rep, path)
        _, left, middle, right = balanced_star(size, tree.rep, star)
        assert np.linalg.norm(permutation @ left @ middle @ right.T - w, ord=2) < 1e-7
        shape = weighted_shape(outputs)
        assert shape.rep == tree.rep
        column = w[:, tree.rep]
        word = prepare(shape, column)
        signs = np.diag(np.where(column < 0, -1.0, 1.0))
        h = signs @ apply_word(size, word)
        assert np.linalg.norm(h[:, tree.rep] - column) < TOL
        a = h.T @ w
        unit = np.eye(size)[:, tree.rep]
        assert np.linalg.norm(a[:, tree.rep] - unit) < TOL
        records.append((tree.rep, set(shape.leaves()), h, a))
        replacements = {sub.rep: visit(sub) for sub in outputs if sub.left is not None}
        return graft(shape, replacements)

    grafted = [visit(temporal_tree(root, outgoing)) for root in roots]
    compressed_heights = []
    for shape in grafted:
        paths = assigned_paths(shape)
        q = max(map(len, paths.values()))
        data = {label: path.ljust(q, "0") for label, path in paths.items()}
        assert len(set(data.values())) == len(data)
        for prefix, left, right in all_shape_pairs(shape):
            assert data[left] == prefix + "0" * (q - len(prefix))
            assert data[right] == prefix + "1" + "0" * (q - len(prefix) - 1)
        assert q <= 3 * max(1, log2(len(paths))) + 2
        compressed_heights.append(q)

    total_h = np.eye(size)
    total_a = np.eye(size)
    for i, (root, support, h, a) in enumerate(records):
        for earlier_root, earlier_support, _, _ in records[:i]:
            assert support & earlier_support <= {root}
            assert not ((support - {root}) & (earlier_support - {earlier_root}))
        total_h = h @ total_h
        total_a = a @ total_a
    assert np.linalg.norm(total_h @ total_a - original, ord=2) < TOL
    return len(records), max(compressed_heights)


def fixture(kind, size, rng):
    outgoing = [[] for _ in range(size)]
    roots = [0]
    for v in range(1, size):
        if kind == "chain":
            parent = v - 1
        elif kind == "binary":
            parent = (v - 1) // 2
        elif kind == "star":
            parent = 0
        elif v % 11 == 0:
            roots.append(v)
            continue
        else:
            parent = int(rng.integers(0, v))
        theta = rng.uniform(-np.pi, np.pi)
        if v % 13 == 0:
            theta = np.pi
        outgoing[parent].append((v, theta))
    return outgoing, roots


def main():
    rng = np.random.default_rng(13)
    for kind, size in [("star", 35), ("chain", 97), ("binary", 63), ("random", 41), ("random", 59)]:
        result = run_forest(*fixture(kind, size, rng))
        print(f"{kind}: {size} labels, {result[0]} macros, grafted depth {result[1]}")


if __name__ == "__main__":
    main()
