// Certify log(I_n) - 2 log(binomial(2n,n)) for every n <= 10,000,000.
// Build with: c++ -O2 -std=c++17 check_level23_index_bound.cpp -lmpfr -lgmp
#include <array>
#include <cmath>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <iostream>
#include <vector>
#include <mpfr.h>

using Integer = std::int64_t;
using Wide = __int128_t;
constexpr int limit = 10'000'000;
constexpr Integer scale = Integer{1} << 30;

// The principal norm form is (u^2+23v^2)/4 with u and v of equal parity.
std::vector<bool> principal_norms(int top) {
    std::vector<bool> represented(top + 1);
    for (Integer v = 1; 23*v*v <= 4LL*top; ++v) {
        for (Integer u = v % 2; u*u + 23*v*v <= 4LL*top; u += 2) {
            represented[(u*u + 23*v*v)/4] = true;
        }
    }
    return represented;
}

Integer scaled_log(int p, mpfr_t lo, mpfr_t hi) {
    mpfr_set_ui(lo, p, MPFR_RNDN);
    mpfr_log(hi, lo, MPFR_RNDU);
    mpfr_log(lo, lo, MPFR_RNDD);
    mpfr_mul_2ui(lo, lo, 30, MPFR_RNDD);
    mpfr_mul_2ui(hi, hi, 30, MPFR_RNDU);
    Integer lower = mpfr_get_sj(lo, MPFR_RNDD);
    if (lower != mpfr_get_sj(hi, MPFR_RNDD)) {
        std::cerr << "Unresolved logarithm at prime " << p << '\n';
        std::exit(1);
    }
    return lower;
}

int main() {
    const int top = 2*limit;
    const auto principal = principal_norms(top);
    std::array<bool,23> square{};
    for (int r = 1; r < 23; ++r) square[r*r % 23] = true;
    std::vector<bool> composite(top + 1);
    std::vector<Integer> weight(top + 1);
    mpfr_t lo, hi;
    mpfr_inits2(96, lo, hi, (mpfr_ptr) nullptr);
    for (int p = 2; p <= top; ++p) {
        if (composite[p]) continue;
        for (Integer j = Integer(p)*p; j <= top; j += p) composite[j] = true;
        int coefficient = 0;
        if (p == 23 || principal[p]) coefficient = -2;
        else if (square[p % 23]) coefficient = 1;
        if (p <= 2000 && p != 23) {
            int roots = 0;
            for (Integer x = 0; x < p; ++x)
                if ((x*x*x - x - 1) % p == 0) ++roots;
            if (coefficient != 1 - roots) {
                std::cerr << "Root-count disagreement at prime " << p << '\n';
                return 1;
            }
        }
        if (coefficient == 0) continue;
        const Integer value = coefficient*scaled_log(p, lo, hi);
        for (Integer power = p; power <= top; power *= p)
            for (Integer j = power; j <= top; j += power) weight[j] += value;
    }
    mpfr_clears(lo, hi, (mpfr_ptr) nullptr);

    Integer centered = 0;
    long double largest = 0;
    int where = 0;
    int certified_hundredths = 1;
    for (int n = 1; n <= limit; ++n) {
        centered += weight[2] + weight[2*n - 1] - weight[n];
        const Integer upper = centered + 4LL*n;
        if (upper <= 0) continue;
        // Each unsuccessful test raises the proved constant for this and all
        // previously checked n. Only this integer test enters the certificate.
        const Wide lhs = Wide(10000)*upper*upper;
        const Wide unit = Wide(scale)*scale*n;
        while (lhs >= Wide(certified_hundredths)*certified_hundredths*unit)
            ++certified_hundredths;
        long double ratio = static_cast<long double>(centered)/(scale*std::sqrt((long double)n));
        if (ratio > largest) { largest = ratio; where = n; }
    }
    std::cout << "All 1 <= n <= " << limit << " satisfy F(n) < "
              << certified_hundredths << "/100 * sqrt(n).\n"
              << "Largest rounded diagnostic F(n)/sqrt(n) = " << std::setprecision(12)
              << largest << " at n = " << where << '\n';
    return 0;
}
