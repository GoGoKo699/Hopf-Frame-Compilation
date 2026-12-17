"""Exhaust short Hankel labels and replay the two-sector payload echo."""

import numpy as np


def hankel(k):
    r = 4 * k + 2
    slots = 1 << (r + k - 1)
    parity = np.array([i.bit_count() & 1 for i in range(1 << r)], dtype=np.uint8)
    i, t = np.ogrid[:slots, :1 << r]
    images = sum(parity[(i >> j) & t] << j for j in range(k))
    # Every nonzero difference maps uniformly onto the entire key alphabet.
    for y in range(1 << k):
        assert np.all((images[:, 1:] == y).sum(axis=0) == slots >> k)
    return images


def offsets(k, images, rng):
    slots, size = images.shape
    # In slots 2^l the low key bits are reserved for t_l. All other bits are h.
    allowed = np.ones((slots, 1 << k), bool)
    allowed[1 << np.arange(size.bit_length() - 1), 1::2] = False
    yield np.zeros(slots, np.uint8)
    draws = rng.random(allowed.shape)
    yield np.argmax(draws * allowed, axis=1).astype(np.uint8)
    # Forbid a prescribed set from hitting any zero slot. The last two cases
    # include a pair at distance size/2 under XOR, defeating the first shift.
    high = size // 2
    cases = [[size - 1]] if k == 1 else [[0], [0, high], [high - 1, size - 1, high]]
    for missing in cases:
        choices = allowed.copy()
        for t in missing:
            choices[np.arange(slots), images[:, t]] = False
        assert np.all(choices.any(axis=1))
        h = np.argmax(draws * choices, axis=1).astype(np.uint8)
        assert np.all(images[:, missing] != h[:, None])
        yield h


def swap(data, selected):
    # Three XOR shears. Selection of the root itself or no hit leaves it alone.
    cols = np.flatnonzero(selected)
    rows = selected[cols]
    data[rows, cols] ^= data[0, cols]
    data[0, cols] ^= data[rows, cols]
    data[rows, cols] ^= data[0, cols]


def check(k, images, h, rng):
    slots, size = images.shape
    m, high = 1 << k, size // 2
    bad = np.all(images != h[:, None], axis=0)
    s = np.flatnonzero(bad)
    n = len(s)
    counts = np.stack([(images[:, s] == y).sum(axis=1) for y in range(m)], axis=1)
    assert not counts[np.arange(slots), h].any()
    assert ((m * counts - n) ** 2).sum() == slots * n * m * (m - 1)
    assert n < m ** 2
    differences = np.zeros(size, bool)
    differences[np.bitwise_xor.outer(s, s)] = True
    d = high + np.flatnonzero(~differences[high:])[0]
    low = d ^ high
    labels = np.arange(size)
    pivots = 1 << np.arange(size.bit_length() - 1)
    data = rng.integers(0, 16, size=images.shape, dtype=np.uint8)
    before = data.copy()
    target = rng.integers(0, 2, size=size, dtype=np.uint8)
    expected = target ^ (data[0] >> 2 == 3)
    for flip in (0, high):
        t = labels ^ flip
        z = t ^ (high * bad[t % high])
        z ^= low * (z >= high)
        assert np.array_equal(np.sort(z), labels)
        keys = images[:, z] ^ h[:, None]
        hit = keys == 0
        assert hit[:, t < high].any(axis=0).all()
        selected = hit.argmax(axis=0)
        for _ in range(2):
            target ^= (t < high) & (data[0] & 1)
            swap(data, selected)
            # Leaf payload is (two-bit input, old target, old copy).
            for _ in range(2):
                data ^= hit & ((data >> 1) & 1)
                data ^= np.where(hit, 2 * (data >> 2 == 3), 14).astype(np.uint8)
            swap(data, selected)
        assert np.array_equal(data, before)
        restored = pivots @ (keys[pivots] & 1)
        assert np.array_equal(keys ^ images[:, restored], np.broadcast_to(h[:, None], keys.shape))
        restored ^= low * (restored >= high)
        restored ^= high * bad[restored % high]
        assert np.array_equal(restored, t)
    assert np.array_equal(target, expected)
    return n, d


if __name__ == "__main__":
    rng = np.random.default_rng(456)
    for k in (1, 2):
        images = hankel(k)
        results = [check(k, images, h, rng) for h in offsets(k, images, rng)]
        if k == 2:
            assert results[-1][1] > images.shape[1] // 2
        print(k, "key bits,", len(results) * images.shape[1], "packed inputs, bad sizes and shifts:",
              [(n, int(d)) for n, d in results])
