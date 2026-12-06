#include "cloudbench/cloudbench.hpp"
#include <charconv>
#include <iostream>
#include <limits>
#include <stdexcept>
#include <string_view>

using namespace cloudbench;
int main(int argc, char **argv) try {
    if (argc < 3)
        throw std::invalid_argument("cloudstream encode CODEC STRIDE [BATCH] | "
                                    "cloudstream encode map-grid|map-bcc|map-bcc-compact|map-bcc-blocks STRIDE BATCH STEP_MM | "
                                    "cloudstream encode map-bcc-neighbors STRIDE BATCH STEP_MM [--site-cache-mib=N] | "
                                    "cloudstream decode CODEC | cloudstream split map GRID_POINTS");
    const auto mode_name = std::string_view(argv[2]);
    const bool bcc_compact = mode_name == "map-bcc-compact";
    const bool neighbors = mode_name == "map-bcc-neighbors";
    uint32_t cache_mib = MapUpdateEncoder::default_site_cache_mib;
    constexpr std::string_view cache_option = "--site-cache-mib=";
    const auto last = std::string_view(argv[argc - 1]);
    if (last.starts_with(cache_option)) {
        const auto value = last.substr(cache_option.size());
        const auto [end, error] = std::from_chars(value.data(), value.data() + value.size(), cache_mib);
        if (!neighbors || std::string_view(argv[1]) != "encode" || error != std::errc{} ||
            end != value.data() + value.size())
            throw std::invalid_argument("site cache needs map-bcc-neighbors and an unsigned MiB value");
        --argc;
    }
    const bool bcc_blocks = neighbors || mode_name == "map-bcc-blocks";
    const bool bcc = mode_name == "map-bcc" || bcc_compact || bcc_blocks;
    const bool grid = mode_name == "map-grid" || bcc;
    const bool morton = mode_name == "map-morton" || grid;
    const bool map = mode_name == "map" || morton;
    RawCodec raw;
    ZstdCodec zstd;
    DeltaCodec delta;
    MillimeterCodec mm;
    LivoxRayCodec ray;
    DedupCodec dedup;
    const Codec *available[] = {&raw, &zstd, &delta, &mm, &dedup, &ray};
    const Codec *codec = nullptr;
    for (auto c : available)
        if (c->name() == argv[2])
            codec = c;
    if (!(map || codec))
        throw std::invalid_argument("unknown codec");
    std::string mode = argv[1];
    bool encoding = mode == "encode";
    const bool splitting = mode == "split" && mode_name == "map" && argc == 4;
    uint32_t target = 0;
    if (splitting) {
        const std::string_view value(argv[3]);
        const auto [end, error] = std::from_chars(value.data(), value.data() + value.size(), target);
        if (error != std::errc{} || end != value.data() + value.size() || !target)
            throw std::invalid_argument("split requires a positive grid point target");
    }
    if (!(encoding ? (grid ? argc == 6 : argc == 4 || argc == 5)
                   : ((mode == "decode" && argc == 3 && !grid) || splitting)))
        throw std::invalid_argument("invalid stream arguments");
    const auto step = grid ? std::stoull(argv[5]) : 0;
    if (grid && (!step || step > std::numeric_limits<uint32_t>::max()))
        throw std::invalid_argument("invalid map grid step");
    const auto packing = neighbors ? MapPacking::morton_bcc_neighbors :
                         bcc_blocks ? MapPacking::morton_bcc_blocks :
                         bcc_compact ? MapPacking::morton_bcc_compact :
                         bcc ? MapPacking::morton_bcc :
                         morton ? MapPacking::morton : MapPacking::millimeter;
    MapUpdateEncoder map_encoder(packing, uint32_t(step), cache_mib);
    unsigned stride = 12;
    size_t read_size = 24;
    if (encoding) {
        auto width = std::stoul(argv[3]);
        auto batch = argc >= 5 ? std::stoull(argv[4]) : 8192;
        if (width < 12 || width > 4096 || !batch ||
            batch > 64u * 1024 * 1024 / width)
            throw std::invalid_argument("invalid batch layout");
        if (map && width != MapUpdateEncoder::record_size && width != 19)
            throw std::invalid_argument("map input stride must be 13 or 19");
        stride = width;
        read_size = batch * stride;
    }
    Bytes buf(read_size);
    for (;;) {
        std::cin.read(reinterpret_cast<char *>(buf.data()), read_size);
        size_t got = std::cin.gcount();
        if (std::cin.bad())
            throw std::runtime_error("input error");
        if (!got)
            break;
        Bytes result;
        if (encoding) {
            const Block block{View(buf).first(got), stride};
            result = map ? map_encoder.encode(block) : codec->encode(block);
        } else {
            if (got != 24)
                throw std::runtime_error("short frame header");
            buf.resize(frame_size(View(buf).first(24)));
            auto tail = buf.size() - 24;
            if (tail &&
                !std::cin.read(reinterpret_cast<char *>(buf.data() + 24), tail))
                throw std::runtime_error("short frame payload");
            if (splitting) {
                split_map_update(buf, target, [](View part) {
                    std::cout.write(reinterpret_cast<const char *>(part.data()), part.size()).flush();
                    if (!std::cout) throw std::runtime_error("map split output error");
                });
                buf.resize(read_size);
                continue;
            }
            result = (map ? decode_map_update(buf) : codec->decode(buf)).records;
        }
        if (map && result.empty())
            continue;
        std::cout
            .write(reinterpret_cast<const char *>(result.data()), result.size())
            .flush();
        if (!std::cout)
            throw std::runtime_error("output error");
    }
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
