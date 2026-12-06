// Adaptive binary range coding for the gaps between sorted Morton keys.
// Each frame starts with the same model, so decoding needs no previous frame.
#pragma once
#include "cloudbench/cloudbench.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cstdint>
#include <stdexcept>
#include <utility>
#include <vector>
namespace cloudbench::morton_entropy {
class Writer {
    std::uint64_t low = 0;
    std::uint32_t range = UINT32_MAX;
    unsigned cache = 0;
    size_t pending = 1;
    Bytes bytes;
    void shift() {
        const auto word = std::uint32_t(low);
        const auto carry = unsigned(low >> 32);
        if (word < 0xff000000u || carry) {
            bytes.push_back(std::uint8_t(cache + carry));
            bytes.insert(bytes.end(), pending - 1, std::uint8_t(255 + carry));
            pending = 0;
            cache = word >> 24;
        }
        ++pending;
        low = std::uint32_t(word << 8);
    }
public:
    bool bit(unsigned prob, bool one) {
        const auto bound = (range >> 12) * prob;
        if (one) { low += bound; range -= bound; }
        else range = bound;
        if (range < (1u << 24)) { range <<= 8; shift(); }
        return one;
    }
    Bytes finish() {
        for (int i = 0; i < 5; ++i) shift();
        return std::move(bytes);
    }
};

class Reader {
    View data;
    size_t pos = 0;
    std::uint32_t range = UINT32_MAX, code = 0;
    unsigned byte() {
        if (pos == data.size()) throw std::invalid_argument("short Morton entropy stream");
        return data[pos++];
    }
public:
    explicit Reader(View input) : data(input) {
        if (byte() != 0) throw std::invalid_argument("invalid Morton entropy prefix");
        for (int i = 0; i < 4; ++i) code = (code << 8) | byte();
    }
    bool bit(unsigned prob, bool) {
        const auto bound = (range >> 12) * prob;
        const bool one = code >= bound;
        if (one) { code -= bound; range -= bound; }
        else range = bound;
        if (range < (1u << 24)) { range <<= 8; code = (code << 8) | byte(); }
        return one;
    }
    bool finished() const { return pos == data.size() && code == 0; }
};

class Model {
    // Length context uses the recent mean bit width. Residual bits depend on
    // width, bit position, and the low bits of the previous spatial key.
    std::array<std::uint16_t, 32 * 64> lengths;
    std::vector<std::uint16_t> residuals;
    std::uint64_t last = 0;
    unsigned predicted = 24;
    template<class IO>
    static bool bit(IO &io, std::uint16_t &p, bool input) {
        bool one = io.bit(p, input);
        if (one) p -= p >> 5; else p += (4096 - p) >> 5;
        return one;
    }
public:
    Model() : residuals(32 * 32 * 64, 2048) { lengths.fill(2048); }
    template<class IO>
    std::uint64_t gap(IO &io, std::uint64_t input = 0) {
        const unsigned width = std::bit_width(input);
        unsigned n = 0;
        const unsigned ctx = std::min(predicted / 4, 31u);
        while (bit(io, lengths[ctx * 64 + n], n < width)) {
            if (++n > 63) throw std::invalid_argument("oversized Morton entropy gap");
        }
        std::uint64_t d = n ? 1 : 0;
        for (int k = int(n) - 2; k >= 0; --k) {
            auto idx = (std::min(n, 31u) * 32 + std::min(k, 31)) * 64 +
                       ((last >> k) & 7) * 8 + (d & 7);
            d = (d << 1) | bit(io, residuals[idx], (input >> k) & 1);
        }
        predicted = (3 * predicted + 4 * n + 2) / 4;
        if (d > (UINT64_MAX >> 1) - last) throw std::invalid_argument("Morton entropy key overflow");
        last += d;
        return d;
    }
};
}
