# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0"]
# ///
"""Check the sector cutoffs and rational examples at their first excluded degree."""

from flint import arb, ctx, fmpq

ctx.prec = 128
height = fmpq(2048)
rows = [(fmpq(1, 2), 4194304, 6432),
        (fmpq(3, 8), 7456540, 8577),
        (fmpq(373332637445906, 10**15), 7523293, 8615)]


def csc_squared(t, width):
    return (t*t + width*width)**2 / (4*t*t*width*width)


for width, degree, order in rows:
    assert csc_squared(height, width).floor() == degree
    angle = 2 * (arb(width) / arb(height)).atan()
    assert (arb.pi() / angle - 1).floor().unique_fmpz() == order
    near_height, near_width = height + fmpq(1, 10**10), width - fmpq(1, 10**13)
    assert csc_squared(near_height, near_width) < degree + 1
    angle = 2 * (arb(near_width) / arb(near_height)).atan()
    assert ((order + 2) * angle).sin() < 0
    print("width, Jensen degree, Toeplitz order", width, degree, order)

den = arb("12.21124")*arb(23).log() + arb("28.62531")*arb(height).log() - arb("30.20841")
width = arb(1)/2 - 1/den
assert den > 226 and arb("28.62531") / den**2 < width
bound = csc_squared(arb(height), width)
assert arb("4269423.65") < bound < arb("4269423.66")
print("Dedekind zero-free-region cutoff", bound)
