"""Row-locality checks for anonymous batched operators. No signal inputs."""
from dataclasses import dataclass
from math import prod


class MixedAxis(ValueError):
    """The proposed transformation fails to preserve the row partition."""


@dataclass(frozen=True)
class Layout:
    dims: tuple

    def __post_init__(self):
        if not self.dims or any(type(i) is not int or i <= 0 for i in self.dims):
            raise ValueError("all extents must be positive")

    def permute(self, *order):
        if sorted(order) != list(range(len(self.dims))):
            raise ValueError("invalid permutation")
        if order[0] != 0:
            raise MixedAxis("row axis moved")
        return Layout(tuple(self.dims[j] for j in order))

    def reshape(self, *shape):
        # Flattening in logical order lists a whole row before the next one.
        if shape.count(-1) > 1 or any(i <= 0 and i != -1 for i in shape):
            raise ValueError("invalid reshape")
        size = prod(self.dims)
        missing = size // prod(i for i in shape if i != -1)
        shape = tuple(missing if i == -1 else i for i in shape)
        if not shape or prod(shape) != size:
            raise ValueError("size mismatch")
        if shape[0] != self.dims[0] or prod(shape[1:]) != prod(self.dims[1:]):
            raise MixedAxis("row boundaries changed")
        return Layout(shape)

    def local(self, *axes):
        n = len(self.dims)
        if any(not -n <= a < n for a in axes):
            raise ValueError("axis outside shape")
        if any(a % n == 0 for a in axes):
            raise MixedAxis("row participates in reduction")
        return self

    def normalize_suffix(self, *sizes):
        if not sizes or self.dims[-len(sizes):] != sizes:
            raise ValueError("normalization shape mismatch")
        return self.local(*range(-len(sizes), 0))

    def squeeze(self, axis):
        self.local(axis)
        if self.dims[axis] != 1:
            raise ValueError("axis is not a singleton")
        axis %= len(self.dims)
        return Layout(self.dims[:axis] + self.dims[axis + 1:])


def route(rows, arms, chunk_size, mix=False, rotate=False):
    """Carry single-bit provenance through concatenation and an ordered split.

    mix is an artificial reduction across a whole chunk. rotate is an
    artificial reorder following concatenation. They test separate failure modes.
    """
    if min(rows, arms, chunk_size) < 1:
        raise ValueError("empty design")
    count = rows * arms
    slots = [1 << j for j in range(count)]
    routed, sizes = [], []
    for i in range(0, count, chunk_size):
        part = slots[i:i + chunk_size]
        sizes.append(len(part))
        union = 0
        for item in part:
            union |= item
        routed.extend([union] * len(part) if mix else part)
    if rotate:
        routed = routed[1:] + routed[:1]
    wrong, foreign, other_arm = [], [], []
    for group in range(arms):
        for row, origin in enumerate(routed[group * rows:(group + 1) * rows]):
            j = group * rows + row
            same_row = sum(1 << (row + a * rows) for a in range(arms))
            same_group = ((1 << rows) - 1) << (group * rows)
            if origin != (1 << j):
                wrong.append(j)
            if origin & ~same_row:
                foreign.append(j)
            if origin & ~same_group:
                other_arm.append(j)
    return dict(sizes=sizes, wrong=len(wrong), foreign=len(foreign),
                other_arm=len(other_arm), first_error=wrong[0] if wrong else None)


def self_check():
    example = Layout((5, 2, 3))
    assert example.permute(0, 2, 1).reshape(-1, 6).dims == (5, 6)
    assert example.normalize_suffix(2, 3).local(-1) == example
    failures = [lambda: example.local(0), lambda: example.local(-3),
                lambda: example.permute(1, 0, 2), lambda: example.reshape(10, 3),
                lambda: example.normalize_suffix(5, 2, 3)]
    for fn in failures:
        try:
            fn()
        except MixedAxis:
            continue
        raise AssertionError("an invalid row partition was accepted")
    assert route(5, 2, 4)["wrong"] == 0
    assert route(5, 2, 4, mix=True)["foreign"] == 10
    assert route(5, 2, 4, rotate=True)["wrong"] == 10
    return len(failures) + 2


if __name__ == "__main__":
    print(self_check())
