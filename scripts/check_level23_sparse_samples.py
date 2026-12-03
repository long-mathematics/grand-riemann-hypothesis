# /// script
# requires-python = ">=3.10"
# dependencies = ["python-flint==0.9.0", "numpy==2.5.5"]
# ///
"""Certify the first intervals of the sparse smooth-norm test from exact counts."""

from flint import arb, ctx


def integer_part(value):
    result = value.floor().unique_fmpz()
    assert result is not None
    return int(result)


def main():
    ctx.prec = 128
    direct_limit = 10**6
    # The count verifier checks all N through direct_limit. Classify every
    # integer in each sample interval using its certified sign ranges.
    negative_start, negative_end = 2420, 3376
    eps = arb(1) / 100000
    number = integer_part((arb(12750) / (2 * arb.pi())) ** 2)
    assert number == 4117756
    print(f"Unrounded eta samples inside the spectral certificate: {number}.")
    assert 102 < 30 * arb(30).log() < 103
    negative_samples = []
    for j in range(1, 38):
        u = arb(j).lambertw().exp()
        lower = integer_part(((1 - eps) * u).exp())
        upper = integer_part(((1 + eps) * u).exp())
        if j == 37:
            assert lower > direct_limit
            break
        assert 1 <= lower <= upper <= direct_limit
        if negative_start <= lower and upper <= negative_end:
            negative_samples.append(j)
            print(f"Negative sample {j} uses integer cutoffs {lower} through {upper}.")
        else:
            assert upper < negative_start or lower > negative_end
    assert negative_samples == [16, 17]
    print("All other samples from 1 through 36 are positive.")


if __name__ == "__main__":
    main()
