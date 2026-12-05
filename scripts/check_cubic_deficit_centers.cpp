// C++20, GMP, MPFR. Example: c++ -O3 -std=c++20 check_cubic_deficit_centers.cpp -lmpfr -lgmp
// Run ./a.out 4 10000000000 and ./a.out 5 10000000000.
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

#include <mpfr.h>
#if defined(__SIZEOF_INT128__)
using Wide = __int128_t;
#else
#include <boost/multiprecision/cpp_int.hpp>
using Wide = boost::multiprecision::int128_t;
#endif
using UInt = std::uint64_t;

constexpr UInt log_scale = UInt(1) << 28;
constexpr UInt harmonic_scale = UInt(1) << 54;
constexpr UInt scale_ratio = harmonic_scale / log_scale;
constexpr UInt log_width = 32;
constexpr UInt max_center = 10000000000ULL;

UInt integer_sqrt(UInt n) {
    UInt a = static_cast<UInt>(std::sqrt(static_cast<long double>(n)));
    while ((a + 1) * (a + 1) <= n) ++a;
    while (a * a > n) --a;
    return a;
}

std::vector<UInt> logarithm_table() {
    mpfr_t lower, upper;
    mpfr_inits2(128, lower, upper, static_cast<mpfr_ptr>(nullptr));
    std::vector<UInt> result(1 << 15);
    for (unsigned b = 1; b < result.size(); ++b) {
        mpfr_set_ui(lower, b, MPFR_RNDN);
        mpfr_log(upper, lower, MPFR_RNDU);
        mpfr_log(lower, lower, MPFR_RNDD);
        mpfr_mul_2ui(lower, lower, 28, MPFR_RNDD);
        mpfr_mul_2ui(upper, upper, 28, MPFR_RNDU);
        result[b] = mpfr_get_ui(lower, MPFR_RNDD);
        if (result[b] != mpfr_get_ui(upper, MPFR_RNDD))
            throw std::runtime_error("logarithm table floor unresolved");
    }
    mpfr_clears(lower, upper, static_cast<mpfr_ptr>(nullptr));
    return result;
}

UInt lower_log(UInt p, const std::vector<UInt>& table) {
    if (p < table.size()) return table[p];
    const unsigned shift = std::bit_width(p) - 15;
    const UInt b = p >> shift, base = b << shift;
    // For t = (p-base)/base, 0 <= t < 2^-14 and 0 <= t-log(1+t) <= t^2/2.
    return table[b] + shift * table[2] + log_scale * (p - base) / base - 1;
}

// All primes here are odd. Store half gaps, with 65535 as a continuation word.
struct PrimeGaps {
    std::vector<std::uint16_t> words;
    UInt last = 1;
    UInt count = 0;

    void append(UInt prime) {
        UInt gap = (prime - last) / 2;
        while (gap >= 65535) {
            words.push_back(65535);
            gap -= 65535;
        }
        words.push_back(static_cast<std::uint16_t>(gap));
        last = prime;
        ++count;
    }
};

struct PrimeCursor {
    const PrimeGaps& primes;
    std::size_t position = 0;
    UInt next = 1;

    explicit PrimeCursor(const PrimeGaps& source) : primes(source) { advance(); }

    void advance() {
        if (position == primes.words.size()) {
            next = std::numeric_limits<UInt>::max();
            return;
        }
        unsigned word;
        do {
            word = primes.words[position++];
            next += 2 * word;
        } while (word == 65535);
    }
};

PrimeGaps represented_primes(UInt limit, UInt d) {
    std::vector<bool> small(integer_sqrt(limit) + 1, true);
    std::vector<UInt> base_primes;
    for (UInt p = 3; p < small.size(); p += 2) {
        if (!small[p]) continue;
        base_primes.push_back(p);
        for (UInt n = p * p; n < small.size(); n += 2 * p) small[n] = false;
    }

    PrimeGaps result;
    result.words.reserve(limit / 110 + 1024);
    constexpr UInt width = 1 << 21;
    for (UInt low = 1; low <= limit; low += width) {
        const UInt high = std::min(low + width - 1, limit), count = (high - low) / 2 + 1;
        std::vector<unsigned char> prime(count, 1), represented(count, 0);
        for (UInt p : base_primes) {
            if (p * p > high) break;
            UInt start = std::max(p * p, ((low + p - 1) / p) * p);
            if (start % 2 == 0) start += p;
            for (UInt j = (start - low) / 2; j < count; j += p) prime[j] = 0;
        }
        for (UInt y = 1; d * y * y <= high; ++y) {
            const UInt c = d * y * y, last = integer_sqrt(high - c);
            UInt first = low > c ? integer_sqrt(low - c - 1) + 1 : 0;
            if ((first + y) % 2 == 0) ++first;
            for (UInt x = first; x <= last; x += 2) represented[(c + x * x - low) / 2] = 1;
        }
        for (UInt j = 0; j < count; ++j) {
            const UInt p = low + 2 * j;
            if (prime[j] && represented[j] && p > (d == 23 ? 23U : 3U)) result.append(p);
        }
    }
    return result;
}

struct Prefix {
    PrimeCursor primes;
    const std::vector<UInt>& logs;
    UInt count = 0, log_lower = 0, harmonic_lower = 0, harmonic_upper = 0;

    Prefix(const PrimeGaps& source, const std::vector<UInt>& table) : primes(source), logs(table) {}

    void advance_to(UInt bound) {
        while (primes.next <= bound) {
            const UInt p = primes.next, l = lower_log(p, logs);
            const UInt lower = l * scale_ratio / p;
            const UInt upper = ((l + log_width) * scale_ratio + p - 1) / p;
            if (std::numeric_limits<UInt>::max() - log_lower < l ||
                std::numeric_limits<UInt>::max() - harmonic_upper < upper)
                throw std::overflow_error("integer prefix overflow");
            log_lower += l;
            harmonic_lower += lower;
            harmonic_upper += upper;
            ++count;
            primes.advance();
        }
    }
};

struct DeficitCheck {
    Prefix left, middle, right;
    UInt ratio, log_ratio, previous = 0;
    Wide previous_bound = 0;

    DeficitCheck(const PrimeGaps& primes, const std::vector<UInt>& logs, UInt r) :
        left(primes, logs), middle(primes, logs), right(primes, logs), ratio(r), log_ratio(logs[r]) {}

    void center(UInt q) {
        left.advance_to(q / ratio);
        middle.advance_to(q);
        right.advance_to(q * ratio);
        const Wide left_sum = Wide(ratio) * scale_ratio *
            (middle.log_lower - left.log_lower + log_width * (middle.count - left.count))
            - Wide(q) * (middle.harmonic_lower - left.harmonic_lower);
        const Wide right_sum = Wide(ratio) * q * (right.harmonic_upper - middle.harmonic_upper)
            - Wide(scale_ratio) * (right.log_lower - middle.log_lower);
        const Wide bound = Wide(ratio - 1) * q * log_ratio * scale_ratio - 6 * (left_sum + right_sum);
        if (bound <= 0) throw std::logic_error("positive sign unresolved at " + std::to_string(q));
        if (q >= 59) {
            // Both endpoint values exceed c*sqrt(q/R), hence so does the concave graph.
            const UInt upper_sqrt = 1 + integer_sqrt(ratio * q * (UInt(1) << 20));
            const unsigned tenths = ratio == 4 ? 25 : 33;
            const Wide segment_bound = previous >= 59 ? std::min(bound, previous_bound) : bound;
            if (segment_bound * 10240 <= Wide(tenths) * harmonic_scale * upper_sqrt)
                throw std::logic_error("normalized bound unresolved through " + std::to_string(q));
        }
        previous = q;
        previous_bound = bound;
    }
};

int main(int argc, char** argv) {
    if (argc != 3) {
        std::cerr << "Usage: check_cubic_deficit_centers R LIMIT\n";
        return 2;
    }
    const UInt ratio = std::stoull(argv[1]), limit = std::stoull(argv[2]);
    if ((ratio != 4 && ratio != 5) || limit < 59 || limit > max_center)
        throw std::invalid_argument("require R=4 or 5 and 59 <= LIMIT <= 10^10");
    const auto logs = logarithm_table();
    const auto primes = represented_primes(ratio * limit, ratio == 4 ? 23 : 27);
    DeficitCheck check(primes, logs, ratio);
    check.center(1);
    UInt count = 0;
    for (PrimeCursor cursor(primes); cursor.next <= limit; cursor.advance()) {
        if (check.previous < 59 && cursor.next > 59) check.center(59);
        check.center(cursor.next);
        ++count;
    }
    if (check.previous < 59 && limit >= 59) check.center(59);
    if (check.previous < limit) check.center(limit);
    std::cout << "R=" << ratio << " limit=" << limit << " split centers=" << count
              << " split primes through R*limit=" << primes.count << "\n"
              << "B_R(q/R)>0 for 1<=q<=limit; B_R(q/R)/sqrt(q/R)>"
              << (ratio == 4 ? "2.5" : "3.3") << " for 59<=q<=limit.\n";
}
