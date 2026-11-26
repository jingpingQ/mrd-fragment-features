#include <array>
#include <cstdint>

namespace {
constexpr int kStats = 17;
constexpr int kMotifs = 64;
constexpr std::array<int, 5> kOffsets{0, -20, -10, 10, 20};

int word(const uint8_t* ref, int cut, bool reverse) {
    int code = 0;
    for (int i = -5; i < 3; ++i) {
        const int base = ref[reverse ? cut - i - 1 : cut + i] & 7;
        if (base > 3) return -1;
        code = (code << 2) | (reverse ? 3 - base : base);
    }
    return code;
}

void count_end(const uint8_t* ref, int cut, int strand, const int32_t* lookup, int64_t* output) {
    if (!(ref[cut] & 8)) return;
    std::array<int, kOffsets.size()> codes;
    // Require a valid real end and all four shifted windows before counting any of them.
    for (std::size_t i = 0; i < codes.size(); ++i) {
        codes[i] = word(ref, cut + strand * kOffsets[i], strand < 0);
        if (codes[i] < 0) return;
    }
    for (std::size_t i = 0; i < codes.size(); ++i) {
        const int motif = (codes[i] >> 2) & 63;
        int64_t* dst = output + ((i != 0) * kMotifs + motif) * kStats;
        const int32_t* value = lookup + codes[i] * kStats;
        for (int j = 0; j < kStats; ++j) dst[j] += value[j];
    }
}
}

extern "C" void mgw644_count(const uint8_t* ref, int n, const int32_t* start,
                             const int32_t* end, int count, const int32_t* lookup,
                             int64_t* output) {
    for (int i = 0; i < count; ++i) {
        const int length = end[i] - start[i];
        if (start[i] < 0 || end[i] > n || length < 100 || length > 220) continue;
        int64_t* band = output + (length >= 150) * 2 * kMotifs * kStats;
        if (start[i] >= 25 && start[i] <= n - 25)
            count_end(ref, start[i], 1, lookup, band);
        if (end[i] >= 25 && end[i] <= n - 25)
            count_end(ref, end[i], -1, lookup, band);
    }
}
