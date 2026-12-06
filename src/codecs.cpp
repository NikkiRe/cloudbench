#include "cloudbench/cloudbench.hpp"
#include "morton_entropy.hpp"
#include <algorithm>
#include <bit>
#include <cmath>
#include <cstring>
#include <limits>
#include <memory>
#include <stdexcept>
#include <string_view>
#include <unordered_set>
#include <utility>
#include <zstd.h>

namespace cloudbench {
namespace {
constexpr unsigned header_size = 24;
constexpr unsigned limit = 64 * 1024 * 1024;
enum Method : std::uint8_t {
    raw, zstd, delta, dedup, millimeter, morton_map, rounded_map,
    compact_rounded_map, bcc_map, bcc_exceptions_map, livox_ray = 10, bcc_blocks_map = 11
};
bool grid_method(unsigned method) { return method == millimeter || method == livox_ray; }
void check(bool valid, const char *message) {
    if (!valid)
        throw std::invalid_argument(message);
}
void append32(Bytes &dst, std::uint32_t value) {
    for (unsigned shift = 0; shift < 32; shift += 8)
        dst.push_back(value >> shift);
}
unsigned read32(View src, size_t off) {
    unsigned v = 0;
    for (unsigned i = 0; i < 4; ++i)
        v |= unsigned(src[off + i]) << (8 * i);
    return v;
}
size_t zcheck(size_t value) {
    if (ZSTD_isError(value))
        throw std::runtime_error(ZSTD_getErrorName(value));
    return value;
}
constexpr size_t zstd_context_reuse_limit = 64 * 1024;

Bytes compress(View data, int level) {
    Bytes out(ZSTD_compressBound(data.size()));
    if (data.size() <= zstd_context_reuse_limit) {
        // A stream can produce thousands of small frames per second. Reuse
        // the workspace per thread while keeping large allocations transient.
        thread_local std::unique_ptr<ZSTD_CCtx, decltype(&ZSTD_freeCCtx)> context(
            ZSTD_createCCtx(), ZSTD_freeCCtx);
        if (!context)
            throw std::bad_alloc();
        out.resize(zcheck(ZSTD_compressCCtx(context.get(), out.data(), out.size(),
                                           data.data(), data.size(), level)));
    } else {
        out.resize(zcheck(ZSTD_compress(out.data(), out.size(), data.data(),
                                       data.size(), level)));
    }
    return out;
}

size_t decompress(View payload, std::span<uint8_t> out) {
    if (out.size() > zstd_context_reuse_limit)
        return zcheck(ZSTD_decompress(out.data(), out.size(), payload.data(), payload.size()));
    thread_local std::unique_ptr<ZSTD_DCtx, decltype(&ZSTD_freeDCtx)> context(
        ZSTD_createDCtx(), ZSTD_freeDCtx);
    if (!context)
        throw std::bad_alloc();
    return zcheck(ZSTD_decompressDCtx(context.get(), out.data(), out.size(),
                                     payload.data(), payload.size()));
}
Bytes make_frame(View payload, Method method, bool grid, unsigned stride,
                 unsigned input, unsigned kept) {
    Bytes frame = {'C', 'L', 'D', 1, method, static_cast<uint8_t>(grid), 0, 0};
    frame.reserve(header_size + payload.size());
    append32(frame, stride);
    append32(frame, input);
    append32(frame, kept);
    append32(frame, payload.size());
    frame.insert(frame.end(), payload.begin(), payload.end());
    return frame;
}
// A byte lane holds the same byte of the same field across records. Modular
// differencing preserves every bit, including float NaNs and signed zeros.
Bytes transform(View records, unsigned stride, bool inverse) {
    Bytes out(records.size());
    size_t count = records.size() / stride;
    for (unsigned col = 0; col < stride; ++col) {
        std::uint8_t prev = 0;
        for (size_t r = 0; r < count; ++r) {
            size_t lane = col * count + r, row = r * stride + col;
            if (inverse) {
                prev += records[lane];
                out[row] = prev;
            } else {
                out[lane] = records[row] - prev;
                prev = records[row];
            }
        }
    }
    return out;
}
void put32(std::span<uint8_t> dst, size_t off, uint32_t value) {
    for (unsigned j = 0; j < 4; ++j)
        dst[off + j] = value >> (8 * j);
}
constexpr int32_t grid_limit = 1 << 28;
constexpr uint32_t zero_return = 0x80000000u;
float from_mm(int32_t v) { return static_cast<float>(v / 1000.0); }
bool exact_mm(uint32_t bits, int32_t &coordinate) {
    double mm = double(std::bit_cast<float>(bits)) * 1000.;
    if (!(std::abs(mm) <= grid_limit))
        return false;
    coordinate = static_cast<int32_t>(std::round(mm));
    return std::bit_cast<uint32_t>(from_mm(coordinate)) == bits;
}

using GridPoint = std::array<int32_t, 3>;
int dominant_axis(const GridPoint &point) {
    int axis = 0;
    for (int j = 1; j < 3; ++j)
        if (std::abs(point[j]) > std::abs(point[axis]))
            axis = j;
    return axis;
}

// Each laser has a smooth change of direction even when the range jumps.
// Predict two components from the first decoded component in fixed point.
struct RayHistory {
    GridPoint previous{}, older{};
    size_t previous_row{}, older_row{};
    bool initialized{}, have_pair{};

    int32_t project(int axis, int j, int32_t primary, size_t row) const {
        if (!initialized)
            return 0;
        constexpr int64_t scale = 1 << 20;
        auto slope = int64_t(previous[j]) * scale / previous[axis];
        auto gap = static_cast<int64_t>(row - previous_row);
        auto previous_gap = static_cast<int64_t>(previous_row - older_row);
        if (have_pair && gap <= 4 * previous_gap &&
            int64_t(older[axis]) * previous[axis] > 0 &&
            std::abs(older[axis]) >= std::abs(older[dominant_axis(older)]) / 2) {
            auto change = slope - int64_t(older[j]) * scale / older[axis];
            if (std::abs(change) < scale / 4)
                slope += change * gap / previous_gap;
        }
        return static_cast<int32_t>(std::clamp<int64_t>(
            int64_t(primary) * slope / scale, -grid_limit, grid_limit));
    }

    GridPoint transform(GridPoint input, size_t row, bool inverse) {
        GridPoint position = input, residual = input;
        int axis = dominant_axis(previous);
        for (int slot = 0; slot < 3; ++slot) {
            int j = (axis + slot) % 3;
            auto prediction = slot == 0 ? previous[axis] : project(axis, j, position[axis], row);
            if (inverse) {
                int64_t value = int64_t(prediction) + residual[slot];
                check(value >= -grid_limit && value <= grid_limit, "invalid ray coordinate");
                position[j] = static_cast<int32_t>(value);
            } else {
                residual[slot] = position[j] - prediction;
            }
        }
        check(position != GridPoint{}, "unexpected zero ray");
        older = previous;
        previous = position;
        older_row = previous_row;
        previous_row = row;
        have_pair = initialized;
        initialized = true;
        return inverse ? position : residual;
    }
};

// Return false on the first coordinate that cannot be represented bit-exactly.
bool millimeters(View records, unsigned stride, Bytes &out, bool inverse, Method method) {
    out.assign(records.begin(), records.end());
    const bool use_rays = method == livox_ray && stride == 19;
    std::vector<RayHistory> lasers(use_rays ? 256 : 0);
    GridPoint previous{};
    uint32_t prev_word = 0, prev_diff = 0;
    for (size_t row = 0, pos = 0; pos < records.size(); ++row, pos += stride) {
        GridPoint xyz{};
        bool empty = true;
        for (size_t axis = 0; axis < 3; ++axis) {
            uint32_t bits = read32(records, pos + axis * 4);
            if (inverse) {
                if (axis == 0 && bits == zero_return)
                    break;
                if (!use_rays)
                    bits += uint32_t(previous[axis]);
                xyz[axis] = std::bit_cast<int32_t>(bits);
                if (!use_rays)
                    check(xyz[axis] >= -grid_limit && xyz[axis] <= grid_limit,
                          "invalid grid coordinate");
                empty = false;
            } else {
                if (!exact_mm(bits, xyz[axis]))
                    return false;
                if (xyz[axis] != 0)
                    empty = false;
            }
        }
        if (use_rays && !empty)
            xyz = lasers[records[pos + 18]].transform(xyz, row, inverse);
        for (size_t axis = 0; axis < 3; ++axis) {
            uint32_t word;
            if (inverse)
                word = std::bit_cast<uint32_t>(from_mm(xyz[axis]));
            else if (empty)
                word = axis == 0 ? zero_return : 0;
            else if (use_rays)
                word = uint32_t(xyz[axis]);
            else
                word = uint32_t(xyz[axis]) - uint32_t(previous[axis]);
            put32(out, pos + axis * 4, word);
        }
        if (!empty && !use_rays)
            previous = xyz;
        // Livox offset_time grows almost linearly; transformation remains
        // invertible for any other 32-bit field in the same position.
        if (stride >= 16) {
            uint32_t word = read32(records, pos + 12);
            if (inverse) {
                prev_diff += word;
                prev_word += prev_diff;
                put32(out, pos + 12, prev_word);
            } else {
                auto diff = word - prev_word;
                put32(out, pos + 12, diff - prev_diff);
                prev_diff = diff;
                prev_word = word;
            }
        }
    }
    return true;
}
// Keep the return bitmap separate so missing returns do not interrupt the
// spatial residual streams. Empty lane tails are zero and compress cheaply.
Bytes grid_lanes(View input, unsigned stride, size_t count, bool inverse) {
    size_t mask_bytes = (count + 7) / 8;
    size_t size = count * stride;
    Bytes out(inverse ? size : size + mask_bytes);
    size_t valid = 0;
    for (size_t r = 0; r < count; ++r) {
        size_t pos = r * stride;
        bool empty = inverse ? bool(input[size + r / 8] & (1u << (r % 8)))
                             : read32(input, pos) == zero_return;
        if (empty) {
            if (inverse)
                put32(out, pos, zero_return);
            else
                out[size + r / 8] |= 1u << (r % 8);
        } else {
            for (size_t axis = 0; axis < 3; ++axis) {
                size_t base = axis * 4 * count + valid;
                uint32_t value = 0;
                if (!inverse) {
                    auto word = read32(input, pos + 4 * axis);
                    value = (word << 1) ^ (0u - (word >> 31));
                }
                for (unsigned j = 0; j < 4; ++j) {
                    if (inverse)
                        value |= uint32_t(input[base + j * count]) << (8 * j);
                    else
                        out[base + j * count] = value >> (8 * j);
                }
                if (inverse)
                    put32(out, pos + 4 * axis,
                          (value >> 1) ^ (0u - (value & 1)));
            }
            ++valid;
        }
        for (size_t col = 12; col < stride; ++col) {
            if (inverse)
                out[pos + col] = input[col * count + r];
            else
                out[col * count + r] = input[pos + col];
        }
    }
    return out;
}
Bytes compact(Block b) {
    size_t count = b.records.size() / b.stride, budget = count / 5;
    std::unordered_set<std::string_view> seen;
    seen.reserve(count);
    Bytes out;
    out.reserve(b.records.size());
    for (size_t pos = 0; pos < b.records.size(); pos += b.stride) {
        auto row = b.records.subspan(pos, b.stride);
        std::string_view xyz(reinterpret_cast<const char *>(row.data()), 12);
        if (budget && !seen.insert(xyz).second) {
            --budget;
            continue;
        }
        out.insert(out.end(), row.begin(), row.end());
    }
    return out;
}
Bytes pack(Block b, Method method) {
    check(b.stride >= 12 && b.stride <= 4096 && b.records.size() <= limit &&
              b.records.size() % b.stride == 0,
          "invalid packed block");
    View data = b.records;
    Bytes kept, lanes, compressed, grid;
    bool on_grid =
        grid_method(method) && millimeters(data, b.stride, grid, false, method);
    if (on_grid) {
        grid = grid_lanes(grid, b.stride, b.records.size() / b.stride, false);
        data = grid;
    }
    if (method == dedup) {
        kept = compact(b);
        data = kept;
    }
    unsigned count =
        (method == dedup ? kept.size() : b.records.size()) / b.stride;
    if (!on_grid &&
        (method == delta || method == dedup || grid_method(method))) {
        lanes = transform(data, b.stride, false);
        data = lanes;
    }
    if (method != raw) {
        compressed = compress(data, grid_method(method) ? 9 : 1);
        data = compressed;
    }
    return make_frame(data, method, on_grid, b.stride,
                      b.records.size() / b.stride, count);
}

constexpr auto map_stride = MapUpdateEncoder::record_size;
constexpr uint32_t morton_axis_limit = 1u << 21;
constexpr uint64_t morton_key_limit = uint64_t{1} << 63;
constexpr size_t morton_origin_bytes = 12;
constexpr size_t morton_max_point_bytes = 10; // Up to 9 for the key delta, one tag.
constexpr int32_t morton_block_edge = 4;
constexpr unsigned morton_local_bits = 6;
constexpr uint64_t morton_local_mask = (uint64_t{1} << morton_local_bits) - 1;
constexpr size_t morton_block_prefix_size = morton_origin_bytes + 8;
constexpr size_t rounded_prefix_size = 8;
constexpr size_t compact_rounded_prefix_size = 12;
constexpr size_t compact_rounded_point_limit = 2048;

uint64_t spread_bits(uint64_t bits) {
    bits = (bits | bits << 32) & 0x001f00000000ffffULL;
    bits = (bits | bits << 16) & 0x001f0000ff0000ffULL;
    bits = (bits | bits << 8) & 0x100f00f00f00f00fULL;
    bits = (bits | bits << 4) & 0x10c30c30c30c30c3ULL;
    return (bits | bits << 2) & 0x1249249249249249ULL;
}
uint32_t compact_bits(uint64_t bits) {
    bits &= 0x1249249249249249ULL;
    bits = (bits ^ bits >> 2) & 0x10c30c30c30c30c3ULL;
    bits = (bits ^ bits >> 4) & 0x100f00f00f00f00fULL;
    bits = (bits ^ bits >> 8) & 0x001f0000ff0000ffULL;
    bits = (bits ^ bits >> 16) & 0x001f00000000ffffULL;
    return (bits ^ bits >> 32) & (morton_axis_limit - 1);
}

void append_key_delta(Bytes &out, uint64_t value) {
    while (value >= 128) {
        out.push_back(128 | (value & 127));
        value >>= 7;
    }
    out.push_back(value);
}
uint64_t read_key_delta(View data, size_t &position) {
    uint64_t value = 0;
    for (unsigned shift = 0; shift < 63; shift += 7) {
        check(position < data.size(), "truncated Morton delta");
        auto byte = data[position++];
        value |= uint64_t(byte & 127) << shift;
        if (byte < 128) {
            check(shift == 0 || byte != 0, "noncanonical Morton delta");
            return value;
        }
    }
    throw std::invalid_argument("invalid Morton delta");
}

// Store a shared integer origin, increasing Morton keys as deltas, and a
// separate tag lane. Out-of-grid coordinates use the existing exact codec.
Bytes morton_data(View records, int32_t step, bool bcc = false, bool blocks = false) {
    if (records.empty())
        return {};
    struct Entry {
        // Keep X and Y here until the frame origin is known and the key is ready.
        union {
            std::array<int32_t, 2> xy;
            uint64_t key;
        };
        int32_t z;
        uint8_t tag;
        bool shifted;
    };
    const auto count = records.size() / map_stride;
    std::vector<Entry> entries;
    entries.reserve(count);
    std::array<int32_t, 3> origin;
    origin.fill(grid_limit);
    for (size_t pos = 0; pos < records.size(); pos += map_stride) {
        std::array<int32_t, 3> xyz;
        int32_t phase = 0;
        for (size_t axis = 0; axis < 3; ++axis) {
            if (!exact_mm(read32(records, pos + 4 * axis), xyz[axis]))
                return {};
            if (step != 1) {
                auto offset = xyz[axis] % step;
                if (offset < 0)
                    offset += step;
                if (bcc && axis == 0 && offset == step / 2)
                    phase = offset;
                if (offset != phase)
                    return {};
                xyz[axis] = (xyz[axis] - phase) / step;
            }
            origin[axis] = std::min(origin[axis], xyz[axis]);
        }
        entries.push_back({.xy = {xyz[0], xyz[1]}, .z = xyz[2], .tag = records[pos + 12],
                           .shifted = phase != 0});
    }
    if (blocks) {
        for (auto &coordinate : origin)
            coordinate = coordinate / morton_block_edge - (coordinate % morton_block_edge < 0);
    }
    for (auto &entry : entries) {
        const std::array xyz{entry.xy[0], entry.xy[1], entry.z};
        uint64_t key = 0;
        for (size_t axis = 0; axis < 3; ++axis) {
            const auto base = blocks ? origin[axis] * morton_block_edge : origin[axis];
            const auto coordinate = uint32_t(xyz[axis] - base);
            if (coordinate >= morton_axis_limit)
                return {};
            key |= spread_bits(coordinate) << (blocks ? 2 - axis : axis);
        }
        if (bcc && key >= morton_key_limit / 2)
            return {};
        entry.key = bcc ? 2 * key + entry.shifted : key;
    }
    // Most frames cover less than 56 Morton bits. When key and tag fit in
    // one word, sort the packed order directly. Wider frames retain all bits.
    if (count >= 4096 && std::ranges::all_of(entries, [](const Entry &e) {
            return e.key <= (UINT64_MAX >> 8);
        })) {
        std::vector<uint64_t> order;
        order.reserve(count);
        for (const auto &e : entries) order.push_back((e.key << 8) | e.tag);
        constexpr unsigned width = 8, buckets = 1u << width;
        uint64_t varying = 0;
        for (auto k : order) varying |= k ^ order.front();
        std::vector<uint64_t> scratch(count);
        for (unsigned shift = 0; varying; varying >>= width, shift += width) {
            if (!(varying & (buckets - 1))) continue;
            std::array<size_t, buckets> offsets{};
            for (auto k : order) ++offsets[(k >> shift) & (buckets - 1)];
            size_t end = 0;
            for (auto &offset : offsets) {
                const auto n = offset;
                offset = end;
                end += n;
            }
            for (auto k : order) scratch[offsets[(k >> shift) & (buckets - 1)]++] = k;
            order.swap(scratch);
        }
        for (size_t i = 0; i < count; ++i) {
            entries[i].key = order[i] >> 8;
            entries[i].tag = static_cast<uint8_t>(order[i]);
        }
    } else {
        std::ranges::sort(entries, {}, [](const Entry &e) { return std::pair(e.key, e.tag); });
    }
    Bytes data;
    data.reserve(morton_origin_bytes + 4 * count);
    for (size_t axis = 0; axis < 3; ++axis)
        append32(data, uint32_t(origin[blocks ? 2 - axis : axis]));
    if (blocks) {
        // A 4 mm cube is six low Morton bits. Store its address once and
        // restart the one-byte local deltas at each occupied cube.
        Bytes block_deltas, lengths, local;
        local.reserve(count);
        uint64_t last = 0;
        for (size_t first = 0; first < count;) {
            const auto block = entries[first].key >> morton_local_bits;
            append_key_delta(block_deltas, block - last);
            last = block;
            auto previous = block << morton_local_bits;
            auto end = first;
            do {
                const auto key = entries[end++].key;
                local.push_back(key - previous);
                previous = key;
            } while (end < count && (entries[end].key >> morton_local_bits) == block);
            append_key_delta(lengths, end - first);
            first = end;
        }
        append32(data, block_deltas.size());
        append32(data, lengths.size());
        data.insert(data.end(), block_deltas.begin(), block_deltas.end());
        data.insert(data.end(), lengths.begin(), lengths.end());
        data.insert(data.end(), local.begin(), local.end());
    } else {
        uint64_t last = 0;
        for (const auto &entry : entries) {
            const auto key = entry.key;
            append_key_delta(data, key - last);
            last = key;
        }
    }
    for (const auto &entry : entries)
        data.push_back(entry.tag);
    return data;
}

Bytes pack_morton_map(View records, int32_t step = 1) {
    auto data = morton_data(records, step);
    if (data.empty())
        return {};
    const auto count = records.size() / map_stride;
    return make_frame(compress(data, 1), morton_map, false, map_stride, count, count);
}

Bytes expand(View payload, size_t minimum, size_t maximum) {
    check(zcheck(ZSTD_findFrameCompressedSize(payload.data(), payload.size())) ==
              payload.size(), "extra compressed map payload");
    const auto size = ZSTD_getFrameContentSize(payload.data(), payload.size());
    check(size >= minimum && size <= maximum, "invalid map payload size");
    Bytes data(size);
    check(decompress(payload, data) == size, "decoded map length mismatch");
    return data;
}

Decoded unpack_morton_data(View data, uint32_t count, int32_t step, bool bcc = false) {
    check(data.size() >= morton_origin_bytes + 2 * size_t(count) &&
              data.size() <= morton_origin_bytes + morton_max_point_bytes * count,
          "invalid Morton data size");

    std::array<int32_t, 3> origin;
    for (size_t axis = 0; axis < 3; ++axis) {
        origin[axis] = std::bit_cast<int32_t>(read32(data, axis * 4));
        check(origin[axis] >= -grid_limit && origin[axis] <= grid_limit,
              "invalid Morton origin");
    }
    View keys = data.subspan(morton_origin_bytes,
                             data.size() - morton_origin_bytes - count);
    View tags = data.last(count);
    Bytes records;
    records.reserve(size_t(count) * map_stride);
    uint64_t key = 0;
    size_t position = 0;
    for (size_t i = 0; i < count; ++i) {
        const auto difference = read_key_delta(keys, position);
        check(difference < morton_key_limit - key, "Morton key overflow");
        check(!i || difference != 0 || tags[i - 1] < tags[i],
              "invalid tag order for repeated Morton key");
        key += difference;
        const auto phase = bcc && (key & 1) ? step / 2 : 0;
        const auto spatial_key = bcc ? key >> 1 : key;
        for (size_t axis = 0; axis < 3; ++axis) {
            const auto cell = origin[axis] + int32_t(compact_bits(spatial_key >> axis));
            const auto coordinate = int64_t(cell) * step + phase;
            check(coordinate >= -grid_limit && coordinate <= grid_limit,
                  "invalid Morton coordinate");
            append32(records, std::bit_cast<uint32_t>(from_mm(int32_t(coordinate))));
        }
        records.push_back(tags[i]);
    }
    check(position == keys.size(), "extra Morton deltas");
    return {std::move(records), map_stride, count};
}

Bytes unpack_morton_blocks(View data, uint32_t count) {
    const auto point_bytes = 2 * size_t(count);
    check(data.size() >= morton_block_prefix_size + point_bytes, "invalid Morton block data size");
    std::array<int32_t, 3> origin;
    for (size_t axis = 0; axis < 3; ++axis) {
        origin[axis] = std::bit_cast<int32_t>(read32(data, axis * 4));
        check(origin[axis] >= -grid_limit / morton_block_edge &&
              origin[axis] <= grid_limit / morton_block_edge, "invalid Morton block origin");
    }
    const auto deltas_size = read32(data, morton_origin_bytes);
    const auto lengths_size = read32(data, morton_origin_bytes + 4);
    const auto block_bytes = data.size() - morton_block_prefix_size - point_bytes;
    check(deltas_size <= block_bytes && lengths_size == block_bytes - deltas_size,
          "invalid Morton block lanes");
    const auto deltas = data.subspan(morton_block_prefix_size, deltas_size);
    const auto lengths = data.subspan(morton_block_prefix_size + deltas_size, lengths_size);
    const auto offsets = data.subspan(data.size() - point_bytes, count);
    const auto tags = data.last(count);

    Bytes records;
    records.reserve(size_t(count) * map_stride);
    constexpr auto block_limit = morton_key_limit >> morton_local_bits;
    uint64_t block = 0;
    size_t i = 0, delta_pos = 0, length_pos = 0;
    while (i < count) {
        const auto delta = read_key_delta(deltas, delta_pos);
        check((!i || delta) && delta < block_limit - block, "invalid Morton block delta");
        block += delta;
        const auto length = read_key_delta(lengths, length_pos);
        check(length && length <= count - i, "invalid Morton block point count");
        std::array<int64_t, 3> base;
        for (size_t axis = 0; axis < 3; ++axis)
            base[axis] = (int64_t(origin[axis]) + compact_bits(block >> axis)) * morton_block_edge;
        const auto first = i;
        unsigned local = 0;
        for (; i < first + length; ++i) {
            local += offsets[i];
            check(local <= morton_local_mask && (i == first || offsets[i] || tags[i - 1] < tags[i]),
                  "invalid Morton block point order");
            for (size_t axis = 0; axis < 3; ++axis) {
                const auto coordinate = base[2 - axis] + compact_bits(local >> (2 - axis));
                check(coordinate >= -grid_limit && coordinate <= grid_limit, "invalid Morton block coordinate");
                append32(records, std::bit_cast<uint32_t>(from_mm(int32_t(coordinate))));
            }
            records.push_back(tags[i]);
        }
    }
    check(delta_pos == deltas.size() && length_pos == lengths.size(), "extra Morton blocks");
    return records;
}

Decoded unpack_morton_map(View frame, int32_t step = 1) {
    const auto count = read32(frame, 12);
    auto data = expand(frame.subspan(header_size),
                       morton_origin_bytes + 2 * size_t(count),
                       morton_origin_bytes + morton_max_point_bytes * count);
    return unpack_morton_data(data, count, step);
}

Decoded unpack(View frame, Method method) {
    check(frame_size(frame) == frame.size() && frame[4] == method,
          "unexpected frame");
    unsigned stride = read32(frame, 8), count = read32(frame, 12),
             kept = read32(frame, 16);
    size_t size = size_t(kept) * stride;
    View payload = frame.subspan(header_size);
    if (frame[5])
        size += (kept + 7) / 8;
    Bytes data(size);
    if (method == raw) {
        check(size == payload.size(), "raw length mismatch");
        std::copy(payload.begin(), payload.end(), data.begin());
    } else {
        check(zcheck(ZSTD_findFrameCompressedSize(
                  payload.data(), payload.size())) == payload.size(),
              "extra payload");
        check(decompress(payload, data) == size, "decoded length mismatch");
        if (!frame[5] &&
            (method == delta || method == dedup || grid_method(method)))
            data = transform(data, stride, true);
        if (frame[5]) {
            data = grid_lanes(data, stride, kept, true);
            Bytes restored;
            millimeters(data, stride, restored, true, method);
            data = std::move(restored);
        }
    }
    return {std::move(data), stride, count};
}

bool grid_coordinate_bits(double millimeters, uint32_t &bits) {
    if (std::abs(millimeters) > grid_limit)
        return false;
    bits = std::bit_cast<uint32_t>(from_mm(int32_t(millimeters)));
    // Below 8192 m binary32 rounding is strictly below half a millimeter.
    // The integer coordinate therefore survives the decoder conversion.
    if (std::abs(millimeters) <= 8'192'000 && millimeters == int32_t(millimeters))
        return true;
    int32_t restored;
    return exact_mm(bits, restored) && restored == millimeters;
}

bool bcc_center(View point, int32_t step, std::span<uint8_t> center) {
    std::array<double, 3> cubic, shifted, original;
    const auto half = step / 2;
    double cubic_error = 0, shifted_error = 0;
    for (size_t axis = 0; axis < 3; ++axis) {
        original[axis] = std::bit_cast<float>(read32(point, axis * 4));
        const auto millimeters = original[axis] * 1000;
        cubic[axis] = std::round(millimeters / step) * step;
        shifted[axis] = std::round((millimeters - half) / step) * step + half;
        const auto dc = millimeters - cubic[axis], ds = millimeters - shifted[axis];
        cubic_error += dc * dc;
        shifted_error += ds * ds;
    }
    const auto &nearest = shifted_error < cubic_error ? shifted : cubic;
    double actual_error = 0;
    for (size_t axis = 0; axis < 3; ++axis) {
        uint32_t bits;
        if (!grid_coordinate_bits(nearest[axis], bits))
            return false;
        const auto displacement = original[axis] - std::bit_cast<float>(bits);
        actual_error += displacement * displacement;
        put32(center, axis * 4, bits);
    }
    // The covering radius of the two interleaved cubes is sqrt(5) * step / 4.
    const auto edge_m = step / 1000.0;
    return actual_error <= (5.0 / 16) * edge_m * edge_m;
}

// The first 14 offsets preserve the original site IDs. A wider search also
// probes the 12 face diagonals, without expanding the per-point owner flags.
constexpr std::array<GridPoint, 26> bcc_offsets{{
    {-1,-1,-1}, {-1,-1,1}, {-1,1,-1}, {-1,1,1},
    {1,-1,-1}, {1,-1,1}, {1,1,-1}, {1,1,1},
    {-2,0,0}, {2,0,0}, {0,-2,0}, {0,2,0}, {0,0,-2}, {0,0,2},
    {-2,-2,0}, {-2,0,-2}, {-2,0,2}, {-2,2,0}, {0,-2,-2}, {0,-2,2},
    {0,2,-2}, {0,2,2}, {2,-2,0}, {2,0,-2}, {2,0,2}, {2,2,0}
}};

bool offset_center(View nearest, int32_t step, unsigned site, std::span<uint8_t> result) {
    for (size_t axis = 0; axis < 3; ++axis) {
        const auto base = std::round(double(std::bit_cast<float>(read32(nearest, axis * 4))) * 1000);
        uint32_t bits;
        if (!grid_coordinate_bits(base + bcc_offsets[site - 1][axis] * (step / 2), bits))
            return false;
        put32(result, axis * 4, bits);
    }
    result[12] = nearest[12];
    return true;
}

// Sites share axis coordinates. Convert each of the 15 possible axis values
// to the actual decoder float once, so the bound includes roundoff.
template<class Available>
unsigned choose_bcc_neighbor(View point, int32_t step, uint32_t radius_mm, std::span<uint8_t> center, Available available) {
    struct AxisValue {
        uint32_t bits{};
        double error = std::numeric_limits<double>::infinity();
    };
    std::array<std::array<AxisValue, 5>, 3> axes;
    for (size_t axis = 0; axis < 3; ++axis) {
        const auto base = std::round(double(std::bit_cast<float>(read32(center, axis * 4))) * 1000);
        const double observed = std::bit_cast<float>(read32(point, axis * 4));
        for (int offset = -2; offset <= 2; ++offset) {
            auto &value = axes[axis][offset + 2];
            if (grid_coordinate_bits(base + offset * (step / 2), value.bits)) {
                const auto diff = observed - std::bit_cast<float>(value.bits);
                value.error = diff * diff;
            }
        }
    }
    const double reach = radius_mm / 1000.0;
    std::array<std::pair<double, unsigned>, bcc_offsets.size()> candidates;
    size_t count = 0;
    const auto sites = radius_mm > uint32_t(step) ? bcc_offsets.size() : size_t{14};
    for (unsigned index = 0; index < sites; ++index) {
        const auto &offset = bcc_offsets[index];
        const auto error = axes[0][offset[0] + 2].error + axes[1][offset[1] + 2].error +
                           axes[2][offset[2] + 2].error;
        if (error <= reach * reach)
            candidates[count++] = {error, index};
    }
    std::sort(candidates.begin(), candidates.begin() + count);
    for (size_t i = 0; i < count; ++i) {
        const auto index = candidates[i].second;
        std::array<uint8_t, map_stride> candidate;
        for (size_t axis = 0; axis < 3; ++axis)
            put32(candidate, axis * 4, axes[axis][bcc_offsets[index][axis] + 2].bits);
        candidate[12] = center[12];
        if (available(candidate)) {
            std::ranges::copy(candidate, center.begin());
            return index + 1;
        }
    }
    return 0;
}

bool grid_center(View point, int32_t step, std::span<uint8_t> center, bool bcc) {
    center[12] = point[12];
    if (bcc)
        return bcc_center(point, step, center);
    for (size_t axis = 0; axis < 12; axis += 4) {
        const double value = std::bit_cast<float>(read32(point, axis));
        const auto cell = std::round(value * 1000 / step);
        uint32_t bits;
        if (!grid_coordinate_bits(cell * step, bits) ||
            std::abs(std::bit_cast<float>(bits) - value) > step / 2000.0)
            return false;
        put32(center, axis, bits);
    }
    return true;
}

constexpr size_t exact_morton_prefix_size = 8;
constexpr size_t float_order_min_points = 128;

bool uses_bcc(MapPacking packing) {
    return packing == MapPacking::morton_bcc || packing == MapPacking::morton_bcc_compact ||
           packing == MapPacking::morton_bcc_blocks || packing == MapPacking::morton_bcc_neighbors;
}

bool has_exact_morton(unsigned method) {
    return method == bcc_exceptions_map || method == bcc_blocks_map;
}

size_t compact_rounded_maximum(size_t count, unsigned method) {
    const auto origin_size = method == bcc_blocks_map ? morton_block_prefix_size : morton_origin_bytes;
    const auto extra = has_exact_morton(method) ? exact_morton_prefix_size + origin_size : 0;
    return compact_rounded_prefix_size + morton_origin_bytes + count * map_stride + extra;
}

Bytes pack_rounded_subframes(View centers, View exceptions, uint32_t step,
                            size_t count) {
    auto grid = pack_morton_map(centers, int32_t(step));
    if (grid.empty() && !centers.empty())
        grid = pack({centers, map_stride}, millimeter);
    auto exact = exceptions.empty() ? Bytes{} : pack({exceptions, map_stride}, delta);
    Bytes payload;
    payload.reserve(rounded_prefix_size + grid.size() + exact.size());
    append32(payload, step);
    append32(payload, grid.size());
    payload.insert(payload.end(), grid.begin(), grid.end());
    payload.insert(payload.end(), exact.begin(), exact.end());
    return make_frame(payload, rounded_map, false, map_stride, count, count);
}

Bytes compress_exact_tail(Bytes &prefix, View records) {
    const auto prefix_size = prefix.size();
    const auto exact = transform(records, map_stride, false);
    prefix.insert(prefix.end(), exact.begin(), exact.end());
    auto payload = compress(prefix, 1);
    prefix.resize(prefix_size);
    return payload;
}

Bytes compress_ordered_floats(Bytes &prefix, View records) {
    if (records.size() < float_order_min_points * map_stride)
        return {};
    std::vector<std::pair<uint64_t, uint32_t>> order;
    order.reserve(records.size() / map_stride);
    for (size_t pos = 0; pos < records.size(); pos += map_stride) {
        uint64_t key = 0;
        for (size_t axis = 0; axis < 3; ++axis) {
            const auto bits = read32(records, pos + 4 * axis);
            // Map IEEE-754 values to monotonic unsigned keys, then interleave
            // the top 21 bits per axis. The records keep all original bits.
            const auto sortable = bits ^ ((0u - (bits >> 31)) | zero_return);
            key |= spread_bits(sortable >> 11) << axis;
        }
        order.emplace_back(key, static_cast<uint32_t>(pos));
    }
    std::ranges::sort(order);
    Bytes ordered;
    ordered.reserve(records.size());
    for (const auto &[key, pos] : order) {
        const auto row = records.subspan(pos, map_stride);
        ordered.insert(ordered.end(), row.begin(), row.end());
    }
    return compress_exact_tail(prefix, ordered);
}

// Try a millimeter Morton lane and keep arbitrary floats in a byte-exact lane.
// If no point matches the millimeter grid, the float lane can still be sorted.
std::pair<Bytes, Method> compress_split_exceptions(Bytes &prefix, View records, Bytes &fallback,
                                                   bool try_blocks) {
    if (records.empty())
        return {};
    auto millimeter = morton_data(records, 1);
    View integer_records = records;
    Bytes integer_points;
    Bytes floating;
    if (millimeter.empty()) {
        for (size_t pos = 0; pos < records.size(); pos += map_stride) {
            const auto row = records.subspan(pos, map_stride);
            int32_t mm;
            const auto exact = exact_mm(read32(row, 0), mm) && exact_mm(read32(row, 4), mm) &&
                               exact_mm(read32(row, 8), mm);
            auto &lane = exact ? integer_points : floating;
            lane.insert(lane.end(), row.begin(), row.end());
        }
        if (integer_points.empty()) {
            auto ordered = compress_ordered_floats(prefix, records);
            if (!ordered.empty() && ordered.size() < fallback.size())
                fallback = std::move(ordered);
            return {};
        }
        if (floating.empty())
            return {};
        millimeter = morton_data(integer_points, 1);
        if (millimeter.empty())
            return {};
        integer_records = integer_points;
    }
    const auto millimeter_count = integer_records.size() / map_stride;
    const auto prefix_size = prefix.size();
    const auto pack_lane = [&](View lane) {
        prefix.resize(prefix_size);
        append32(prefix, millimeter_count);
        append32(prefix, lane.size());
        prefix.insert(prefix.end(), lane.begin(), lane.end());
        auto payload = compress_exact_tail(prefix, floating);
        auto ordered = compress_ordered_floats(prefix, floating);
        if (!ordered.empty() && ordered.size() < payload.size())
            return ordered;
        return payload;
    };
    auto payload = pack_lane(millimeter);
    if (try_blocks && millimeter_count >= 128) {
        auto blocks = morton_data(integer_records, 1, false, true);
        if (!blocks.empty()) {
            auto candidate = pack_lane(blocks);
            if (candidate.size() < payload.size())
                return {std::move(candidate), bcc_blocks_map};
        }
    }
    return {std::move(payload), bcc_exceptions_map};
}

Bytes pack_rounded_map(View centers, View exceptions, uint32_t step, MapPacking packing) {
    const auto count = (centers.size() + exceptions.size()) / map_stride;
    const auto bcc = uses_bcc(packing);
    if (!bcc && count > compact_rounded_point_limit)
        return pack_rounded_subframes(centers, exceptions, step, count);

    auto grid = centers.empty() ? Bytes{} : morton_data(centers, int32_t(step), bcc);
    View remainder = exceptions;
    Bytes combined;
    if (grid.empty() && !centers.empty()) {
        if (exceptions.empty()) {
            remainder = centers;
        } else {
            combined.reserve(centers.size() + exceptions.size());
            combined.insert(combined.end(), centers.begin(), centers.end());
            combined.insert(combined.end(), exceptions.begin(), exceptions.end());
            remainder = combined;
        }
    }
    Bytes data;
    data.reserve(compact_rounded_prefix_size + grid.size() + remainder.size());
    append32(data, step);
    append32(data, grid.empty() ? 0 : centers.size() / map_stride);
    append32(data, grid.size());
    data.insert(data.end(), grid.begin(), grid.end());
    auto payload = compress_exact_tail(data, remainder);
    const auto try_blocks = packing == MapPacking::morton_bcc_blocks || packing == MapPacking::morton_bcc_neighbors;
    if (packing == MapPacking::morton_bcc_compact || try_blocks) {
        auto [split, method] = compress_split_exceptions(data, remainder, payload, try_blocks);
        if (!split.empty() && split.size() < payload.size())
            return make_frame(split, method, false, map_stride, count, count);
    }
    return make_frame(payload, bcc ? bcc_map : compact_rounded_map, false, map_stride, count, count);
}

Decoded unpack_rounded_map(View frame) {
    const auto payload = frame.subspan(header_size);
    const auto step = read32(payload, 0), grid_size = read32(payload, 4);
    check(step && step <= grid_limit &&
              grid_size <= payload.size() - rounded_prefix_size,
          "invalid rounded map layout");
    const auto grid = payload.subspan(rounded_prefix_size, grid_size);
    const auto exact = payload.subspan(rounded_prefix_size + grid_size);
    const auto expected = read32(frame, 12);
    auto verify_part = [](View part, Method method, bool centers) {
        if (part.empty())
            return 0u;
        check(frame_size(part) == part.size() && read32(part, 8) == map_stride &&
                  (part[4] == method || (centers && part[4] == morton_map)),
              "invalid rounded map subframe");
        return read32(part, 12);
    };
    check(verify_part(grid, millimeter, true) + verify_part(exact, delta, false) ==
              expected,
          "rounded map point count mismatch");
    if (grid.empty())
        return unpack(exact, delta);
    auto decoded = grid[4] == morton_map ? unpack_morton_map(grid, step)
                                         : unpack(grid, millimeter);
    if (!exact.empty()) {
        auto tail = unpack(exact, delta);
        decoded.records.insert(decoded.records.end(), tail.records.begin(), tail.records.end());
    }
    decoded.input_count = expected;
    return decoded;
}

// Set flag 2 only when coding the large grid lane saves complete frame bytes.
Bytes try_entropy_frame(Bytes frame, int side_level = 1) {
    if (frame[4] != bcc_map && !has_exact_morton(frame[4])) return frame;
    const auto count = read32(frame, 12);
    if (count < 256) return frame;
    auto data = expand(View(frame).subspan(header_size), compact_rounded_prefix_size,
                       compact_rounded_maximum(count, frame[4]));
    const auto grid_count = read32(data, 4), grid_size = read32(data, 8);
    if (grid_count < 256) return frame;
    constexpr size_t start = compact_rounded_prefix_size + morton_origin_bytes;
    const size_t key_bytes = grid_size - morton_origin_bytes - grid_count;
    const auto keys = View(data).subspan(start, key_bytes);
    morton_entropy::Model model;
    morton_entropy::Writer writer;
    size_t pos = 0;
    for (unsigned i = 0; i < grid_count; ++i) model.gap(writer, read_key_delta(keys, pos));
    check(pos == key_bytes, "invalid encoder Morton lane");
    auto coded = writer.finish();
    data.erase(data.begin() + start, data.begin() + start + key_bytes);
    auto side = compress(data, side_level);
    if (header_size + 4 + side.size() + coded.size() >= frame.size()) return frame;
    frame.resize(header_size);
    frame[5] = 2;
    put32(frame, 20, 4 + side.size() + coded.size());
    append32(frame, side.size());
    frame.insert(frame.end(), side.begin(), side.end());
    frame.insert(frame.end(), coded.begin(), coded.end());
    return frame;
}

Bytes expand_entropy(View payload, uint32_t count, size_t maximum) {
    check(payload.size() >= 9, "short entropy map");
    const auto side_size = read32(payload, 0);
    check(side_size <= payload.size() - 9, "invalid entropy side length");
    constexpr size_t start = compact_rounded_prefix_size + morton_origin_bytes;
    auto side = expand(payload.subspan(4, side_size), start, maximum);
    const auto n = read32(side, 4), grid_size = read32(side, 8);
    check(n && n <= count && n <= side.size() - start &&
              grid_size >= morton_origin_bytes + 2 * size_t(n) &&
              grid_size <= morton_origin_bytes + morton_max_point_bytes * size_t(n),
          "invalid entropy grid dimensions");
    const size_t key_bytes = grid_size - morton_origin_bytes - n;
    check(key_bytes <= maximum - side.size(), "entropy map exceeds original size bound");
    Bytes data;
    data.reserve(side.size() + key_bytes);
    data.insert(data.end(), side.begin(), side.begin() + start);
    morton_entropy::Reader reader(payload.subspan(4 + side_size));
    morton_entropy::Model model;
    for (unsigned i = 0; i < n; ++i) {
        append_key_delta(data, model.gap(reader));
        check(data.size() - start <= key_bytes, "oversized entropy key lane");
    }
    check(reader.finished() && data.size() - start == key_bytes, "invalid entropy terminator");
    data.insert(data.end(), side.begin() + start, side.end());
    return data;
}

Decoded unpack_compact_rounded_map(View frame) {
    const auto count = read32(frame, 12);
    const auto exact_morton = has_exact_morton(frame[4]);
    const auto bcc = frame[4] == bcc_map || exact_morton;
    const auto maximum = compact_rounded_maximum(count, frame[4]);
    const auto payload = frame.subspan(header_size);
    const auto data = frame[5] == 2 ? expand_entropy(payload, count, maximum) :
                      expand(payload, compact_rounded_prefix_size, maximum);
    const auto step = read32(data, 0), grid_count = read32(data, 4), grid_size = read32(data, 8);
    const auto body_size = data.size() - compact_rounded_prefix_size;
    check(step && step <= grid_limit && (!bcc || !(step % 2)) &&
              grid_count <= count && grid_size <= body_size &&
              bool(grid_count) == bool(grid_size),
          "invalid compact rounded map layout");
    auto remainder = View(data).subspan(compact_rounded_prefix_size + grid_size);
    uint32_t exact_count = 0;
    View exact_keys;
    if (exact_morton) {
        check(remainder.size() >= exact_morton_prefix_size, "missing exact Morton layout");
        exact_count = read32(remainder, 0);
        const auto exact_size = read32(remainder, 4);
        remainder = remainder.subspan(exact_morton_prefix_size);
        check(exact_count && exact_count <= count - grid_count && exact_size <= remainder.size(),
              "invalid exact Morton layout");
        exact_keys = remainder.first(exact_size);
        remainder = remainder.subspan(exact_size);
    }
    check(remainder.size() == size_t(count - grid_count - exact_count) * map_stride,
          "invalid compact rounded map exact records");
    Bytes records;
    if (grid_count) {
        records = unpack_morton_data(View(data).subspan(compact_rounded_prefix_size, grid_size),
                                     grid_count, int32_t(step), bcc).records;
    }
    if (exact_count) {
        records.reserve(size_t(count) * map_stride);
        auto exact = frame[4] == bcc_blocks_map ? unpack_morton_blocks(exact_keys, exact_count) :
                     unpack_morton_data(exact_keys, exact_count, 1).records;
        records.insert(records.end(), exact.begin(), exact.end());
    }
    if (!remainder.empty()) {
        auto exact = transform(remainder, map_stride, true);
        if (records.empty())
            return {std::move(exact), map_stride, count};
        records.insert(records.end(), exact.begin(), exact.end());
    }
    return {std::move(records), map_stride, count};
}

size_t table_capacity(size_t current, size_t maximum, size_t count) {
    if (count <= current - current / 4)
        return current;
    size_t capacity = std::max<size_t>(8, current);
    while (count > capacity - capacity / 4) {
        if (capacity > maximum / 2)
            throw std::length_error("map key capacity overflow");
        capacity *= 2;
    }
    return capacity;
}

size_t free_slot(std::span<const uint32_t> hashes, size_t hash, uint32_t empty = 0) noexcept {
    const auto mask = hashes.size() - 1;
    auto index = hash & mask;
    while (hashes[index] != empty)
        index = (index + 1) & mask;
    return index;
}

} // namespace
size_t frame_size(View f) {
    check(f.size() >= header_size && f[0] == 'C' && f[1] == 'L' &&
              f[2] == 'D' && f[3] == 1 && f[4] <= bcc_blocks_map &&
              (f[5] == 0 || (grid_method(f[4]) && f[5] == 1) ||
               ((f[4] == bcc_map || has_exact_morton(f[4])) && f[5] == 2)) && !f[6] &&
              !f[7],
          "bad frame header");
    unsigned stride = read32(f, 8), n = read32(f, 12), k = read32(f, 16),
             bytes = read32(f, 20);
    if (f[4] == morton_map) {
        check(stride == map_stride && n && n == k && n <= limit / map_stride &&
                  bytes <= ZSTD_compressBound(morton_origin_bytes +
                                               morton_max_point_bytes * n),
              "invalid Morton frame dimensions");
        return header_size + bytes;
    }
    if (f[4] == rounded_map) {
        constexpr auto subframe_overhead = rounded_prefix_size + 2 * header_size;
        check(stride == map_stride && n && n == k && n <= limit / map_stride &&
                  bytes >= rounded_prefix_size + header_size &&
                  bytes <= subframe_overhead +
                               2 * ZSTD_compressBound(size_t(n) * (map_stride + 1)),
              "invalid rounded map frame dimensions");
        return header_size + bytes;
    }
    if (f[4] == compact_rounded_map || f[4] == bcc_map || has_exact_morton(f[4])) {
        const auto maximum = compact_rounded_maximum(n, f[4]);
        check(stride == map_stride && n && n == k && n <= limit / map_stride &&
                  bytes && bytes <= ZSTD_compressBound(maximum),
              "invalid compact rounded map frame dimensions");
        return header_size + bytes;
    }
    check(stride >= 12 && stride <= 4096 && n <= limit / stride && k <= n &&
              (f[4] == dedup ? n - k <= n / 5 : k == n) &&
              bytes <= ZSTD_compressBound(size_t(k) * stride +
                                          (f[5] ? (k + 7) / 8 : 0)),
          "invalid frame dimensions");
    return header_size + bytes;
}
std::string RawCodec::name() const { return "raw"; }
Bytes RawCodec::encode(Block b) const { return pack(b, raw); }
Decoded RawCodec::decode(View f) const { return unpack(f, raw); }
std::string ZstdCodec::name() const { return "zstd"; }
Bytes ZstdCodec::encode(Block b) const { return pack(b, zstd); }
Decoded ZstdCodec::decode(View f) const { return unpack(f, zstd); }
std::string DeltaCodec::name() const { return "delta"; }
Bytes DeltaCodec::encode(Block b) const { return pack(b, delta); }
Decoded DeltaCodec::decode(View f) const { return unpack(f, delta); }
std::string MillimeterCodec::name() const { return "millimeter"; }
Bytes MillimeterCodec::encode(Block b) const { return pack(b, millimeter); }
Decoded MillimeterCodec::decode(View f) const { return unpack(f, millimeter); }
std::string LivoxRayCodec::name() const { return "livox-ray"; }
Bytes LivoxRayCodec::encode(Block b) const { return pack(b, livox_ray); }
Decoded LivoxRayCodec::decode(View f) const { return unpack(f, livox_ray); }
std::string DedupCodec::name() const { return "dedup"; }
Bytes DedupCodec::encode(Block b) const { return pack(b, dedup); }
Decoded DedupCodec::decode(View f) const { return unpack(f, dedup); }

size_t MapUpdateEncoder::Hash::operator()(const Record &point) const noexcept {
    return std::hash<std::string_view>{}(
        {reinterpret_cast<const char *>(point.data()), point.size()});
}

MapUpdateEncoder::MapUpdateEncoder(MapPacking packing, uint32_t grid_mm)
    : MapUpdateEncoder(packing, grid_mm, default_site_cache_mib) {}

MapUpdateEncoder::MapUpdateEncoder(MapPacking packing, uint32_t grid_mm, uint32_t site_cache_mib)
    : packing(packing), grid_mm(grid_mm), neighbor_radius_mm(grid_mm),
      recent_slots(packing == MapPacking::morton_bcc_neighbors ?
          std::bit_floor(static_cast<size_t>(std::min<uint64_t>(
              (uint64_t(site_cache_mib) << 20) / sizeof(Record), no_point))) : 0) {
    check(grid_mm <= grid_limit && (!grid_mm || packing != MapPacking::millimeter),
          "invalid map grid step");
    check(!uses_bcc(packing) || (grid_mm && !(grid_mm % 2)),
          "body-centered grid needs a positive even grid edge");
}

void MapUpdateEncoder::set_neighbor_radius_mm(uint32_t mm) {
    check(packing == MapPacking::morton_bcc_neighbors, "site radius requires BCC neighbors");
    neighbor_radius_mm = mm;
}

size_t MapUpdateEncoder::shard_index(size_t hash) noexcept {
    return hash >> (std::numeric_limits<size_t>::digits - shard_bits);
}

MapUpdateEncoder::Record MapUpdateEncoder::StoredPoint::original() const noexcept {
    auto record = key;
    for (size_t axis = 0; axis < 3; ++axis)
        if (flags & (1u << axis))
            record[axis * 4 + 3] = 0x80;
    return record;
}

template <class Pool>
size_t MapUpdateEncoder::slot(const Pool &pool, std::span<const PointId> table,
                              const Record &point, size_t hash) noexcept {
    const auto mask = table.size() - 1;
    auto index = hash & mask;
    while (table[index] != no_point && pool[table[index]].key != point)
        index = (index + 1) & mask;
    return index;
}

template <class Pool>
void MapUpdateEncoder::reserve_points(Shard &shard, const Pool &pool, size_t count) {
    auto &points = shard.point_ids;
    const auto capacity = table_capacity(points.size(), points.max_size(), count);
    if (capacity == points.size())
        return;
    std::vector<PointId> grown(capacity, no_point);
    for (const auto id : points) {
        if (id == no_point)
            continue;
        const auto &key = pool[id].key;
        grown[free_slot(grown, Hash{}(key), no_point)] = id;
    }
    points.swap(grown);
}

namespace {
uint8_t seen_tag(size_t hash) noexcept {
    const auto tag = uint8_t(hash >> 19);
    return tag ? tag : 1;
}
}
bool MapUpdateEncoder::contains_seen(const Record &key, size_t hash) const noexcept {
    const auto &shard = seen[shard_index(hash)];
    if (shard.tags.empty()) return false;
    const auto tag = seen_tag(hash);
    const auto mask = shard.tags.size() - 1;
    auto i = hash & mask;
    while (shard.tags[i]) {
        if (shard.tags[i] == tag && stored_points[shard.ids[i]].key == key) return true;
        i = (i + 1) & mask;
    }
    return false;
}

void MapUpdateEncoder::insert_seen(SeenShard &shard, size_t hash, PointId id) noexcept {
    const auto mask = shard.tags.size() - 1;
    auto i = hash & mask;
    while (shard.tags[i]) i = (i + 1) & mask;
    shard.tags[i] = seen_tag(hash);
    shard.ids[i] = id;
    ++shard.count;
}

void MapUpdateEncoder::reserve_seen(SeenShard &shard, size_t count) {
    const auto cap = table_capacity(shard.ids.size(), shard.ids.max_size(), count);
    if (cap == shard.ids.size()) return;
    SeenShard next{std::vector<uint8_t>(cap), std::vector<PointId>(cap), 0};
    for (size_t i = 0; i < shard.ids.size(); ++i)
        if (shard.tags[i]) {
            const auto id = shard.ids[i];
            insert_seen(next, Hash{}(stored_points[id].key), id);
        }
    shard = std::move(next);
}

uint32_t MapUpdateEncoder::representative_hash(size_t hash) noexcept {
    const auto fingerprint = uint32_t(hash);
    return fingerprint ? fingerprint : 1;
}

size_t MapUpdateEncoder::representative_shard(uint32_t hash) noexcept {
    return hash >> (32 - shard_bits);
}

bool MapUpdateEncoder::stored_center(PointId id, Record &center) const noexcept {
    const auto &owner = stored_points[id];
    const auto site = owner.flags >> 3;
    return grid_center(owner.key, int32_t(grid_mm), center, uses_bcc(packing)) &&
           (!site || offset_center(center, int32_t(grid_mm), site, center));
}

const MapUpdateEncoder::Record &MapUpdateEncoder::recent_center(PointId id) const noexcept {
    const auto index = id & (recent_slots - 1);
    return recent_pages[index / page_slots][index % page_slots];
}

MapUpdateEncoder::Record &MapUpdateEncoder::recent_center(PointId id) noexcept {
    return const_cast<Record &>(std::as_const(*this).recent_center(id));
}

size_t MapUpdateEncoder::representative_slot(const RepresentativeShard &shard,
                                             const Record &center,
                                             uint32_t hash) const noexcept {
    const auto mask = shard.hashes.size() - 1;
    auto index = hash & mask;
    while (shard.hashes[index]) {
        if (shard.hashes[index] == hash) {
            Record reconstructed;
            const auto id = shard.point_ids[index];
            if (stored_points.size() - id <= recent_slots ? recent_center(id) == center :
                (stored_center(id, reconstructed) && reconstructed == center))
                break;
        }
        index = (index + 1) & mask;
    }
    return index;
}

void MapUpdateEncoder::reserve_representatives(RepresentativeShard &shard,
                                                size_t count) {
    const auto capacity = table_capacity(shard.hashes.size(),
                                         std::min(shard.hashes.max_size(),
                                                  shard.point_ids.max_size()), count);
    if (capacity == shard.hashes.size())
        return;
    std::vector<uint32_t> hashes(capacity);
    std::vector<PointId> points(capacity);
    for (size_t old = 0; old < shard.hashes.size(); ++old) {
        const auto hash = shard.hashes[old];
        if (hash) {
            const auto index = free_slot(hashes, hash);
            hashes[index] = hash;
            points[index] = shard.point_ids[old];
        }
    }
    shard.hashes.swap(hashes);
    shard.point_ids.swap(points);
}

void MapUpdateEncoder::erase_representative(const Record &center) noexcept {
    const auto hash = representative_hash(Hash{}(center));
    auto &shard = representatives[representative_shard(hash)];
    if (shard.hashes.empty())
        return;
    auto hole = representative_slot(shard, center, hash);
    if (!shard.hashes[hole])
        return;
    const auto mask = shard.hashes.size() - 1;
    for (auto next = (hole + 1) & mask; shard.hashes[next]; next = (next + 1) & mask) {
        const auto home = shard.hashes[next] & mask;
        // Close only holes on the next key's probe path, including wraparound.
        if (((hole - home) & mask) < ((next - home) & mask)) {
            shard.hashes[hole] = shard.hashes[next];
            shard.point_ids[hole] = shard.point_ids[next];
            hole = next;
        }
    }
    shard.hashes[hole] = 0;
    --shard.count;
}

Bytes MapUpdateEncoder::encode(Block block) {
    check((block.stride == record_size || block.stride == 19) &&
              block.records.size() <= limit &&
              block.records.size() % block.stride == 0,
          "expected packed XYZ+tag or Livox records");
    const size_t tag_offset = block.stride == 19 ? 17 : 12;
    // With neighbors enabled, every occupied lattice site stays indexed, including
    // exact observations. A later exact hit restores its former owner while the
    // site remains occupied. Candidate probes then need only the two site tables.
    const bool index_exact_sites = packing == MapPacking::morton_bcc_neighbors;
    // At the minimum BCC step, a float representing a lattice site far from
    // the origin can round to a half-millimeter tie on all three axes. Check
    // original coordinates too if the nearest-site choice is ambiguous.
    const bool probe_originals = !index_exact_sites || grid_mm == 2;
    Shard pending;
    std::vector<StoredPoint> pending_points;
    std::array<size_t, 1 << shard_bits> additional{};
    struct PendingRepresentative {
        Record key;
        PointId original;
        uint32_t hash;
    };
    Shard pending_centers;
    std::vector<PendingRepresentative> new_representatives;
    std::array<size_t, 1 << shard_bits> center_counts{};
    std::vector<Record> resolved;
    Bytes updates, exceptions;
    auto append = [](Bytes &out, const Record &point) {
        out.insert(out.end(), point.begin(), point.end());
    };
    auto contains = [](const auto &pool, const Shard &shard, const Record &point, size_t hash) {
        const auto &table = shard.point_ids;
        return !table.empty() && table[slot(pool, table, point, hash)] != no_point;
    };
    for (size_t pos = 0; pos < block.records.size(); pos += block.stride) {
        // Size temporary indexes from an observed prefix. A repetitive frame
        // does not allocate a point table for every observation.
        constexpr size_t sample = 1024;
        if (pos == sample * block.stride && block.records.size() / block.stride >= 8 * sample) {
            const size_t count = block.records.size() / block.stride;
            const auto forecast = [count](size_t seen) {
                return std::min({count, size_t(512 * 1024), size_t(uint64_t(seen) * count / sample)});
            };
            const auto points = forecast(pending_points.size());
            reserve_points(pending, pending_points, points);
            pending_points.reserve(points);
            const auto centers = forecast(new_representatives.size());
            reserve_points(pending_centers, new_representatives, centers);
            new_representatives.reserve(centers);
        }
        auto row = block.records.subspan(pos, block.stride);
        Record original;
        std::copy_n(row.begin(), 12, original.begin());
        original[12] = row[tag_offset];
        StoredPoint stored{original};
        auto &key = stored.key;
        for (size_t axis = 0; axis < 12; axis += 4) {
            auto bits = read32(row, axis);
            check(std::isfinite(std::bit_cast<float>(bits)),
                  "nonfinite XYZ in map input");
            // +0 and -0 denote the same position; transmit the first sample.
            if (bits == 0x80000000u) {
                key[axis + 3] = 0;
                stored.flags |= 1u << (axis / 4);
            }
        }
        const auto hash = Hash{}(key);
        const auto index = shard_index(hash);
        if (contains_seen(key, hash))
            continue;
        const auto capacity = pending.point_ids.size();
        auto entry = capacity ? slot(pending_points, pending.point_ids, key, hash) : 0;
        if (capacity && pending.point_ids[entry] != no_point)
            continue;
        reserve_points(pending, pending_points, pending_points.size() + 1);
        if (pending.point_ids.size() != capacity)
            entry = slot(pending_points, pending.point_ids, key, hash);
        const auto pending_id = static_cast<PointId>(pending_points.size());
        pending_points.push_back(stored);
        pending.point_ids[entry] = pending_id;
        ++additional[index];
        if (!grid_mm) {
            append(updates, original);
            continue;
        }

        Record center;
        if (!grid_center(key, int32_t(grid_mm), center, uses_bcc(packing))) {
            append(exceptions, original);
            continue;
        }
        const auto center_capacity = pending_centers.point_ids.size();
        struct Site {
            size_t hash, slot, shard;
            uint32_t fingerprint;
            PointId current, previous;
        };
        const auto locate = [&](const Record &site) {
            const auto hash = Hash{}(site);
            const auto local = center_capacity ? slot(new_representatives, pending_centers.point_ids,
                                                       site, hash) : 0;
            const auto fingerprint = representative_hash(hash);
            const auto group = representative_shard(fingerprint);
            const auto &shard = representatives[group];
            PointId previous = no_point;
            if (!shard.hashes.empty()) {
                const auto index = representative_slot(shard, site, fingerprint);
                if (shard.hashes[index])
                    previous = shard.point_ids[index];
            }
            return Site{hash, local, group, fingerprint,
                        center_capacity ? pending_centers.point_ids[local] : no_point, previous};
        };
        const auto occupied = [&](const Record &site, const Site &found) {
            return found.current != no_point || found.previous != no_point ||
                   (probe_originals && (contains(pending_points, pending, site, found.hash) ||
                    contains_seen(site, found.hash)));
        };
        auto found = locate(center);
        if (key == center) {
            // The center may have been used for an earlier point. Emit that
            // point's original position so the map now contains both positions.
            if (found.current != no_point) {
                auto &representative = new_representatives[found.current];
                append(exceptions, pending_points[representative.original].original());
                // The exact observation now occupies the site. The neighbor
                // index retains the old owner as a witness to that same site.
                if (!index_exact_sites) {
                    representative.original = no_point;
                    --center_counts[found.shard];
                }
                continue;
            }
            if (found.previous != no_point) {
                append(exceptions, stored_points[found.previous].original());
                if (!index_exact_sites)
                    resolved.push_back(center);
                continue;
            }
            if (!index_exact_sites) {
                append(updates, center);
                continue;
            }
        } else {
            if (occupied(center, found)) {
                unsigned chosen = 0;
                if (packing == MapPacking::morton_bcc_neighbors) {
                    chosen = choose_bcc_neighbor(key, int32_t(grid_mm), neighbor_radius_mm, center, [&](const Record &candidate) {
                        auto next = locate(candidate);
                        if (occupied(candidate, next))
                            return false;
                        found = next;
                        return true;
                    });
                }
                if (!chosen) {
                    append(exceptions, original);
                    continue;
                }
                pending_points[pending_id].flags |= uint8_t(chosen << 3);
            }
        }
        reserve_points(pending_centers, new_representatives, new_representatives.size() + 1);
        if (pending_centers.point_ids.size() != center_capacity)
            found.slot = slot(new_representatives, pending_centers.point_ids, center, found.hash);
        const auto id = static_cast<PointId>(new_representatives.size());
        new_representatives.push_back({center, pending_id, found.fingerprint});
        pending_centers.point_ids[found.slot] = id;
        ++center_counts[found.shard];
        append(updates, center);
    }
    if (pending_points.empty())
        return {};
    const auto first = stored_points.size();
    if (pending_points.size() > no_point - first)
        throw std::length_error("map key index capacity overflow");

    // Publish the new keys only after successful validation and compression.
    Bytes frame;
    if (grid_mm)
        frame = pack_rounded_map(updates, exceptions, grid_mm, packing);
    else if (packing == MapPacking::morton)
        frame = pack_morton_map(updates);
    if (frame.empty())
        frame = MillimeterCodec{}.encode({updates, record_size});
    if (entropy_coding) frame = try_entropy_frame(std::move(frame));
    // Independent shards avoid temporarily doubling the whole table on growth.
    for (size_t index = 0; index < seen.size(); ++index) {
        auto &shard = seen[index];
        reserve_seen(shard, shard.count + additional[index]);
    }
    if (!new_representatives.empty()) {
        for (size_t i = 0; i < center_counts.size(); ++i) {
            auto &shard = representatives[i];
            reserve_representatives(shard, shard.count + center_counts[i]);
        }
    }
    const auto total = first + pending_points.size();
    const auto cached = std::min(total, recent_slots);
    while (recent_pages.size() < cached / page_slots + (cached % page_slots != 0))
        recent_pages.emplace_back(page_slots);
    stored_points.resize(total);
    for (size_t i = 0; i < pending_points.size(); ++i) {
        const auto id = static_cast<PointId>(first + i);
        const auto &point = pending_points[i];
        const auto hash = Hash{}(point.key);
        auto &shard = seen[shard_index(hash)];
        stored_points[id] = point;
        insert_seen(shard, hash, id);
    }
    for (const auto &representative : new_representatives) {
        const auto pending_id = representative.original;
        if (pending_id == no_point)
            continue;
        const auto hash = representative.hash;
        auto &shard = representatives[representative_shard(hash)];
        const auto index = free_slot(shard.hashes, hash);
        shard.hashes[index] = hash;
        const auto id = static_cast<PointId>(first + pending_id);
        if (total - id <= recent_slots)
            recent_center(id) = representative.key;
        shard.point_ids[index] = id;
        ++shard.count;
    }
    for (const auto &center : resolved)
        erase_representative(center);
    return frame;
}

namespace {
// Restart the first key of each piece at its absolute value. Other deltas,
// the shared origin, tags and the original point order remain unchanged.
template<class Emit>
void split_keys(View lane, uint32_t count, uint32_t target, Emit emit) {
    check(lane.size() >= morton_origin_bytes + 2 * size_t(count) &&
          lane.size() <= morton_origin_bytes + morton_max_point_bytes * size_t(count), "invalid split key lanes");
    auto origin = lane.first(morton_origin_bytes);
    auto keys = lane.subspan(morton_origin_bytes, lane.size() - morton_origin_bytes - count);
    auto tags = lane.last(count);
    size_t pos = 0;
    uint64_t key = 0;
    for (uint32_t begin = 0; begin < count;) {
        const auto take = std::min(target, count - begin);
        uint64_t first = 0;
        size_t rest = 0;
        for (uint32_t i = 0; i < take; ++i) {
            const auto delta = read_key_delta(keys, pos);
            check(delta < morton_key_limit - key && ((!begin && !i) || delta ||
                      tags[begin + i - 1] < tags[begin + i]), "invalid split key order");
            key += delta;
            if (!i) { first = key; rest = pos; }
        }
        Bytes part(origin.begin(), origin.end());
        append_key_delta(part, first);
        part.insert(part.end(), keys.begin() + rest, keys.begin() + pos);
        part.insert(part.end(), tags.begin() + begin, tags.begin() + begin + take);
        begin += take;
        emit(part, take, begin == count);
    }
    check(pos == keys.size(), "extra split Morton keys");
}

// Keep a 4 mm block intact so its local offsets never need a second origin.
template<class Emit>
void split_blocks(View lane, uint32_t count, uint32_t target, Emit emit) {
    const auto points_size = 2 * size_t(count);
    check(lane.size() >= morton_block_prefix_size + points_size, "invalid split block size");
    const auto dsize = read32(lane, 12), lsize = read32(lane, 16);
    check(uint64_t(dsize) + lsize == lane.size() - morton_block_prefix_size - points_size,
          "invalid split block lanes");
    auto deltas = lane.subspan(morton_block_prefix_size, dsize);
    auto lengths = lane.subspan(morton_block_prefix_size + dsize, lsize);
    auto locals = lane.subspan(lane.size() - points_size, count), tags = lane.last(count);
    size_t dp = 0, lp = 0;
    uint64_t block = 0;
    for (uint32_t begin = 0; begin < count;) {
        uint32_t take = 0;
        const auto lstart = lp;
        size_t rest = 0;
        uint64_t first = 0;
        do {
            const auto d = read_key_delta(deltas, dp), n = read_key_delta(lengths, lp);
            check(((!begin && !take) || d) && d < (morton_key_limit >> morton_local_bits) - block &&
                  n && n <= count - begin - take, "invalid split block");
            block += d;
            if (!take) { first = block; rest = dp; }
            take += static_cast<uint32_t>(n);
        } while (take < target && take < count - begin);
        Bytes part(lane.begin(), lane.begin() + morton_origin_bytes);
        append32(part, 0);
        append32(part, lp - lstart);
        append_key_delta(part, first);
        part.insert(part.end(), deltas.begin() + rest, deltas.begin() + dp);
        put32(part, 12, part.size() - morton_block_prefix_size);
        part.insert(part.end(), lengths.begin() + lstart, lengths.begin() + lp);
        for (View v : {locals, tags})
            part.insert(part.end(), v.begin() + begin, v.begin() + begin + take);
        emit(part, take);
        begin += take;
    }
    check(dp == deltas.size() && lp == lengths.size(), "extra split blocks");
}
} // namespace

void split_map_update(View frame, uint32_t target, const std::function<void(View)> &emit) {
    check(target && frame_size(frame) == frame.size() && read32(frame, 8) == map_stride,
          "invalid map split request");
    const auto count = read32(frame, 12);
    const auto method = Method(frame[4]);
    if (count <= target || (method != bcc_map && !has_exact_morton(method))) {
        emit(frame);
        return;
    }
    const auto maximum = compact_rounded_maximum(count, method);
    const auto payload = frame.subspan(header_size);
    const auto data = frame[5] == 2 ? expand_entropy(payload, count, maximum) :
                      expand(payload, compact_rounded_prefix_size, maximum);
    const auto step = read32(data, 0), n = read32(data, 4), size = read32(data, 8);
    check(step && step <= grid_limit && !(step % 2) && n <= count && bool(n) == bool(size) &&
              size <= data.size() - compact_rounded_prefix_size, "invalid split grid");
    const auto tail_count = count - n;
    const bool separate = tail_count >= 2ULL * target;
    if (n <= target && !separate) { emit(frame); return; }
    auto tail = View(data).subspan(compact_rounded_prefix_size + size);
    if (n) split_keys(View(data).subspan(compact_rounded_prefix_size, size), n, target,
            [&](View lane, uint32_t take, bool last) {
        Bytes part;
        append32(part, step);
        append32(part, take);
        append32(part, lane.size());
        part.insert(part.end(), lane.begin(), lane.end());
        const auto keep = last && !separate;
        if (keep) part.insert(part.end(), tail.begin(), tail.end());
        const auto records = take + (keep ? tail_count : 0);
        const int level = keep && tail_count ? 5 : 1;
        auto piece = make_frame(compress(part, level), keep ? method : bcc_map, false,
                                map_stride, records, records);
        if (frame[5] == 2) piece = try_entropy_frame(std::move(piece), level);
        emit(piece);
    });
    if (!separate) return;
    uint32_t floats = tail_count;
    if (has_exact_morton(method)) {
        check(tail.size() >= exact_morton_prefix_size, "missing split exception prefix");
        const auto m = read32(tail, 0), bytes = read32(tail, 4);
        tail = tail.subspan(exact_morton_prefix_size);
        check(m && m <= floats && bytes <= tail.size(), "invalid split exception size");
        auto lane = tail.first(bytes);
        if (method == bcc_exceptions_map) {
            split_keys(lane, m, target, [&](View part, uint32_t take, bool) {
                emit(make_frame(compress(part, 5), morton_map, false, map_stride, take, take));
            });
        } else {
            split_blocks(lane, m, target, [&](View block, uint32_t take) {
                Bytes part;
                for (auto v : {step, 0u, 0u, take, uint32_t(block.size())}) append32(part, v);
                part.insert(part.end(), block.begin(), block.end());
                emit(make_frame(compress(part, 5), bcc_blocks_map, false, map_stride, take, take));
            });
        }
        floats -= m;
        tail = tail.subspan(bytes);
    }
    check(tail.size() == size_t(floats) * map_stride, "invalid split float lane");
    const auto raw = transform(tail, map_stride, true);
    for (uint32_t begin = 0; begin < floats;) {
        const auto take = std::min(target, floats - begin);
        auto records = View(raw).subspan(size_t(begin) * map_stride, size_t(take) * map_stride);
        Bytes part;
        append32(part, step); append32(part, 0); append32(part, 0);
        emit(make_frame(compress_exact_tail(part, records), bcc_map, false, map_stride, take, take));
        begin += take;
    }
}

Decoded decode_map_update(View frame) {
    check(frame_size(frame) == frame.size() &&
              read32(frame, 8) == MapUpdateEncoder::record_size,
          "invalid map frame layout");
    if (frame[4] == rounded_map)
        return unpack_rounded_map(frame);
    if (frame[4] == compact_rounded_map || frame[4] == bcc_map || has_exact_morton(frame[4]))
        return unpack_compact_rounded_map(frame);
    if (frame[4] == morton_map)
        return unpack_morton_map(frame);
    return MillimeterCodec{}.decode(frame);
}
} // namespace cloudbench
