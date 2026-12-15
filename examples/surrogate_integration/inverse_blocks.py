"""Independent integer tests of order and locality for batched reductions.

No scores, signals or model weights are needed. All indices start at zero.
"""
from collections import Counter
from math import prod


def routes(length, groups, width):
    """Count potential dependencies by intersecting intervals of input slots."""
    if min(length, groups, width) < 1:
        raise ValueError("expected positive lengths")
    total = length * groups
    q, r = divmod(total, width)
    sizes = [width] * q + ([r] if r else [])
    mixed, moved = 0, 0
    first = None
    for j, size in enumerate(sizes):
        lo, hi = width * j, width * j + size - 1
        if lo // length != hi // length:
            mixed += size
        if size > 1:
            moved += size
            if first is None:
                first = lo
    # Pull back the final (group, offset) into the batch and out again.
    for i in range(total):
        group, offset = divmod(i, length)
        block, inner = divmod(group * length + offset, width)
        assert inner < sizes[block]
        assert sum(sizes[:block]) + inner == i

    def record(errors, foreign, other, position):
        return dict(sizes=sizes, wrong=errors, foreign=foreign,
                    other_arm=other, first_error=position)

    actual = record(0, 0, 0, None)
    blend = record(moved, moved if length > 1 else 0, mixed, first)
    # A shift by one crosses exactly one boundary per nontrivial group.
    rotation = record(total if total > 1 else 0, total if length > 1 else 0,
                      groups if groups > 1 else 0, 0 if total > 1 else None)
    return dict(ordered=actual, chunk_reduction=blend, reordered=rotation)


def source_intervals(length, groups, width):
    """Number of slots of each contiguous group in each batch."""
    sizes = routes(length, groups, width)["ordered"]["sizes"]
    blocks = []
    for i, size in enumerate(sizes):
        lo = i * width
        parts = [max(0, min(lo + size, (j + 1) * length) - max(lo, j * length))
                 for j in range(groups)]
        assert sum(parts) == size
        blocks.append(parts)
    assert all(sum(col) == length for col in zip(*blocks))
    return blocks


def unique_rows(ids, axis):
    """Does each reduction cell serve at most one output row?"""
    return bool((ids.min(axis=axis) == ids.max(axis=axis)).all())


def controls():
    import numpy as np
    a = np.arange(5).repeat(6).reshape(5, 2, 3)
    assert unique_rows(a, (1, 2))
    assert unique_rows(a.transpose(0, 2, 1).reshape(5, 6), 1)
    fail = [not unique_rows(a, 0), not unique_rows(a, -3),
            not unique_rows(a.swapaxes(0, 1), (1, 2)),
            not unique_rows(a.reshape(10, 3), 1) or
            Counter(a.reshape(10, 3)[:, 0]) != Counter(range(5)),
            not unique_rows(a, (0, 1, 2))]
    tiny = routes(5, 2, 4)
    fail.extend([tiny["chunk_reduction"]["foreign"] == 10,
                 tiny["reordered"]["wrong"] == 10])
    assert all(fail)
    return len(fail)


def block_rows(count, trailing):
    """A reverse index map. These entries denote output row IDs."""
    import numpy as np
    return np.repeat(np.arange(count, dtype=np.int32), prod(trailing)).reshape(count, *trailing)


if __name__ == "__main__":
    print(controls())
