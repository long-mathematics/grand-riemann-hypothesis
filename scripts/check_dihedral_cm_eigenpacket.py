"""Exact local CM variance and discriminant checks in three class-number-three fields."""

from math import isqrt


def prime_list(limit):
    return [p for p in range(2, limit + 1) if all(p % d for d in range(2, isqrt(p) + 1))]


def primitive_generator(disc, norm, p):
    # alpha=(a+b*sqrt(-disc))/2, disc=3 mod 4. Exclude membership in p O_K.
    for b in range(isqrt(4*norm // disc) + 1):
        square = 4*norm - disc*b*b
        a = isqrt(square)
        if a*a == square and (a-b) % 2 == 0:
            if b % p or ((a-b)//2) % p:
                return a, b
    return None


def multiply(u, v, linear, constant):
    # In Z[t]/(t^3-linear*t-constant) this represents all three root values.
    c = [0]*5
    for i, x in enumerate(u):
        for j, y in enumerate(v):
            c[i+j] += x*y
    for i in (4, 3):
        c[i-2] += linear*c[i]
        c[i-3] += constant*c[i]
    return tuple(c[:3])


def add_scaled(u, v, scale):
    return tuple(x + scale*y for x, y in zip(u, v))


def trace(u, linear):
    return 3*u[0] + 2*linear*u[2]


def check_prime(disc, p, powers):
    c0 = (disc+1)//4
    roots = sum((x*x - x + c0) % p == 0 for x in range(p))
    epsilon = roots - 1
    active = roots == 2 and primitive_generator(disc, p, p) is None
    linear = constant = b1 = 0
    zero = (0, 0, 0)
    unit = (1, 0, 0)
    if active:
        # P^3=(alpha); alpha is primitive at p, unlike any ideal mixing P and Pbar.
        a, b = primitive_generator(disc, p**3, p)
        constant = (a*a - disc*b*b)//2
        b1 = a*b
        linear = 3*p*p
        cp = (0, 1, 0)
    elif roots == 0:
        cp = zero
    elif epsilon == 0:
        # For these three prime discriminants the ramified ideal is (sqrt(-disc)).
        assert p == disc
        cp = (-p, 0, 0)
    else:
        a, b = primitive_generator(disc, p, p)
        cp = ((a*a - disc*b*b)//2, 0, 0)
    previous, current = zero, unit
    trace_last, trace_now = 2, constant
    b_last, b_now = 0, b1
    for k in range(1, powers + 1):
        new = add_scaled(multiply(cp, current, linear, constant), previous, -epsilon*p*p)
        power_trace = add_scaled(new, previous, -epsilon*p*p)
        if epsilon == 0:
            assert power_trace == ((-p)**k, 0, 0)
        # Sum_(i<j)(v_i-v_j)^2=3*Tr(v^2)-Tr(v)^2.
        variance = (3*trace(multiply(power_trace, power_trace, linear, constant), linear)
                    - trace(power_trace, linear)**2)
        assert variance == 18*p**(2*k)*int(active and k % 3 != 0), (disc, p, k)
        if active and k % 3:
            # Discriminant of the cubic with these three roots. Obtain its
            # coefficients independently from the power sums via Newton's identities.
            t1 = trace(power_trace, linear)
            squared = multiply(power_trace, power_trace, linear, constant)
            t2 = trace(squared, linear)
            t3 = trace(multiply(squared, power_trace, linear, constant), linear)
            assert t1 == 0 and t2 == 6*p**(2*k) and t3 == 3*trace_now
            discriminant = 27*(4*p**(6*k) - trace_now**2)
            assert discriminant == 27*disc*b_now*b_now
            if p != 3:
                assert discriminant % p
        previous, current = current, new
        trace_last, trace_now = trace_now, constant*trace_now-p**6*trace_last
        b_last, b_now = b_now, constant*b_now-p**6*b_last
    return active


def main():
    primes = prime_list(127)
    for disc in (23, 31, 59):
        selected = []
        for p in primes:
            if check_prime(disc, p, 12):
                selected.append(p)
        if disc == 23:
            independent = [p for p in primes if p != 23 and
                           all((x*x*x-x-1) % p for x in range(p))]
            assert selected == independent
        print(f"D={disc}: checked {len(primes)} primes, including {disc}, to exponent 12;"
              f" {len(selected)} nontrivial split primes.")
    print("All exact variances, cubic discriminants, and nonzero reductions passed.")


if __name__ == "__main__":
    main()
