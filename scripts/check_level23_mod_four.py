"""Integer Sturm certificate for the split-index congruence at level 23."""


def eta_product(limit):
    # First form the ordinary product of (1-q^j)(1-q^(23j)) modulo 4.
    # Truncating at q^(limit-1) and multiplying by q gives eta(z)eta(23z).
    result = [1] + [0] * (limit - 1)
    for factor in (1, 23):
        for degree in range(factor, limit, factor):
            for n in range(limit - 1, degree - 1, -1):
                result[n] = (result[n] - result[n-degree]) % 4
    return [0] + result


def pentagonal_eta(limit):
    # An independent exact expansion, using Euler's pentagonal-number theorem.
    def terms(scale):
        yield 0, 1
        j = 1
        while scale*j*(3*j-1)//2 < limit:
            for offset in (-1, 1):
                yield scale*j*(3*j + offset)//2, (-1)**j
            j += 1

    result = [0] * (limit + 1)
    for a, sign_a in terms(1):
        for b, sign_b in terms(23):
            if a + b + 1 <= limit:
                result[a + b + 1] += sign_a*sign_b
    return result


def main():
    level = 92**2
    index = level * 3 * 24 // (2 * 23)
    bound = 2 * index // 12
    assert (level, index, bound) == (8464, 13248, 2208)
    a = pentagonal_eta(bound)
    assert [value % 4 for value in a] == eta_product(bound)

    supported = 0
    for n in range(1, bound + 1, 2):
        # Euler's criterion for the square classes of (Z/23Z)^*.
        if pow(n, 11, 23) != 1:
            continue
        v = sum(a[j]*a[n-j] for j in range(1, n))
        chi = 1 if n % 4 == 1 else -1
        # U is congruent to the eta product modulo 2 and 1-chi is even.
        assert (v - (1-chi)*a[n]) % 4 == 0, (n, v, a[n])
        supported += 1
    assert supported == 528
    assert [sum(a[j]*a[p-j] for j in range(1, p)) for p in (2, 23)] == [1, 0]
    print(f"All {supported} supported coefficients pass through the Sturm bound {bound}.")
    print("Both eta expansions agree. Direct endpoint values are v_2=1 and v_23=0.")


if __name__ == "__main__":
    main()
