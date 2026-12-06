#include "cloudbench/revisit.hpp"
#include <algorithm>
#include <charconv>
#include <chrono>
#include <exception>
#include <semaphore>
#include <thread>
#include <iostream>
#include <limits>
#include <optional>
#include <stdexcept>
#include <string_view>

#if defined(__unix__) || defined(__APPLE__)
#include <cerrno>
#include <poll.h>
#include <unistd.h>
#endif

using namespace cloudbench;

namespace {
uint32_t parse(std::string_view text) {
    uint32_t value;
    const auto [end, error] = std::from_chars(text.data(), text.data() + text.size(), value);
    if (error != std::errc{} || end != text.data() + text.size())
        throw std::invalid_argument("expected an unsigned integer argument");
    return value;
}
// A single hand-off slot. The producer can fill the next batch while the
// consumer packs and writes the current batch. No map state is duplicated.
template<class Emit>
class BatchPacker {
    RevisitEncoder &encoder;
    Emit emit;
    Bytes batch;
    uint64_t first = 0, end = 0, scan = 0;
    bool stopping = false;
    std::exception_ptr failure;
    std::binary_semaphore idle{1}, ready{0};
    std::thread worker;

    void run() noexcept {
        for (;;) {
            ready.acquire();
            if (stopping)
                return;
            try {
                emit(encoder.pack_batch(batch), first, end, scan);
            } catch (...) {
                failure = std::current_exception();
            }
            batch.clear();
            idle.release();
        }
    }

  public:
    BatchPacker(RevisitEncoder &encoder, Emit emit)
        : encoder(encoder), emit(emit), worker([this] { run(); }) {}
    ~BatchPacker() {
        idle.acquire();
        stopping = true;
        ready.release();
        worker.join();
    }
    void submit(uint64_t begin, uint64_t last, uint64_t scans) {
        idle.acquire();
        try {
            if (failure)
                std::rethrow_exception(failure);
            encoder.swap_batch(batch);
        } catch (...) {
            idle.release();
            throw;
        }
        first = begin;
        end = last;
        scan = scans;
        ready.release();
    }
    void drain() {
        idle.acquire();
        auto error = failure;
        idle.release();
        if (error)
            std::rethrow_exception(error);
    }
};
} // namespace

int main(int argc, char **argv) try {
    bool pipeline = false, entropy = false, ramp = false, flush_markers = false;
    bool align = false;
    bool align_yaw = false;
    bool frame_events = false;
    bool scan_events = false;
    bool bcc = false;
    bool bcc_compact = false;
    bool bcc_blocks = false;
    bool neighbors = false;
    uint32_t alignment_range = 0;
    uint32_t first_frame_scans = 0;
    std::optional<uint32_t> idle_flush_ms, flush_points, site_cache_mib, site_radius_mm;
    constexpr std::string_view site_radius_option = "--site-radius-mm=";
    constexpr std::string_view cache_option = "--site-cache-mib=";
    constexpr std::string_view range_option = "--align-range-mm=";
    constexpr std::string_view first_frame_option = "--first-frame-scans=";
    constexpr std::string_view idle_option = "--idle-flush-ms=";
    constexpr std::string_view flush_points_option = "--flush-points=";
    while (argc > 4) {
        const std::string_view option(argv[argc - 1]);
        if (option == "--morton-entropy" && !entropy) {
            entropy = true;
        } else if (option == "--flush-markers" && !flush_markers) {
            flush_markers = true;
        } else if (option == "--ramp-scans" && !ramp) {
            ramp = true;
        } else if (option == "--pipeline" && !pipeline) {
            pipeline = true;
        } else if (option == "--align" && !align) {
            align = true;
        } else if (option == "--align-yaw" && !align_yaw) {
            align_yaw = true;
        } else if ((option == "--frame-events" || option == "--frame-events=scan") && !frame_events) {
            frame_events = true;
            scan_events = option == "--frame-events=scan";
        } else if (option == "--bcc" && !bcc) {
            bcc = true;
        } else if (option == "--bcc-compact" && !bcc_compact) {
            bcc_compact = true;
        } else if (option == "--bcc-neighbors" && !neighbors) {
            neighbors = true;
        } else if (option == "--bcc-blocks" && !bcc_blocks) {
            bcc_blocks = true;
        } else if (option.starts_with(first_frame_option) && !first_frame_scans) {
            first_frame_scans = parse(option.substr(first_frame_option.size()));
            if (!first_frame_scans)
                throw std::invalid_argument("first-frame-scans must be positive");
        } else if (option.starts_with(idle_option) && !idle_flush_ms) {
            idle_flush_ms = parse(option.substr(idle_option.size()));
            if (!*idle_flush_ms)
                throw std::invalid_argument("idle-flush-ms must be positive");
        } else if (option.starts_with(flush_points_option) && !flush_points) {
            flush_points = parse(option.substr(flush_points_option.size()));
            if (*flush_points > RevisitEncoder::max_update_bytes / MapUpdateEncoder::record_size)
                throw std::invalid_argument("flush-points must fit in one map update");
        } else if (option.starts_with(site_radius_option) && !site_radius_mm) {
            site_radius_mm = parse(option.substr(site_radius_option.size()));
        } else if (option.starts_with(cache_option) && !site_cache_mib) {
            site_cache_mib = parse(option.substr(cache_option.size()));
        } else if (option.starts_with(range_option) && !alignment_range) {
            alignment_range = parse(option.substr(range_option.size()));
            if (!alignment_range)
                throw std::invalid_argument("alignment range must be positive");
        } else {
            break;
        }
        --argc;
    }
    if (argc < 4 || argc > 6)
        throw std::invalid_argument(
            "cloudrevisit STRIDE RADIUS_MM GRID_MM [SCANS_PER_FRAME [FLUSH_MS]] "
            "[--pipeline] [--morton-entropy] [--site-cache-mib=N] [--site-radius-mm=N] [--first-frame-scans=N|--ramp-scans] [--flush-points=N] [--idle-flush-ms=N] [--flush-markers] [--align|--align-yaw] [--align-range-mm=MM] "
            "[--frame-events[=scan]] [--bcc|--bcc-compact|--bcc-blocks|--bcc-neighbors]");
    const auto stride = parse(argv[1]);
    if (stride != 13 && stride != 19)
        throw std::invalid_argument("registered scan stride must be 13 or 19");
    const auto packing = neighbors ? MapPacking::morton_bcc_neighbors :
                         bcc_blocks ? MapPacking::morton_bcc_blocks :
                         bcc_compact ? MapPacking::morton_bcc_compact :
                         bcc ? MapPacking::morton_bcc : MapPacking::morton;
    if (site_cache_mib && !neighbors)
        throw std::invalid_argument("site cache requires --bcc-neighbors");
    RevisitEncoder encoder(parse(argv[2]), parse(argv[3]), align || align_yaw || alignment_range,
                           alignment_range, packing, align_yaw,
                           site_cache_mib.value_or(MapUpdateEncoder::default_site_cache_mib));
    if (entropy && !bcc && !bcc_compact && !bcc_blocks && !neighbors)
        throw std::invalid_argument("Morton entropy coding requires BCC");
    encoder.set_entropy_coding(entropy);
    if (site_radius_mm)
        encoder.set_neighbor_radius_mm(*site_radius_mm);
    const auto scans_per_frame = argc >= 5 ? parse(argv[4]) : 1;
    const auto flush_ms = argc == 6 ? parse(argv[5]) : 0;
    if (!scans_per_frame)
        throw std::invalid_argument("scans per frame must be positive");
    if (first_frame_scans >= scans_per_frame)
        throw std::invalid_argument("first-frame-scans must be smaller than scans per frame");
    if (ramp && first_frame_scans)
        throw std::invalid_argument("ramp-scans conflicts with first-frame-scans");
    uint32_t scan_target = ramp ? 1 : scans_per_frame;
    const auto point_target = flush_points.value_or(0);
    using Clock = std::chrono::steady_clock;
    std::optional<Clock::time_point> idle_deadline, batch_deadline;
    uint32_t queued_scans = 0;
    uint64_t observed = 0, first_observation = 0, completed_scans = 0;
    const auto emit = [frame_events, scan_events](const Bytes &frame, uint64_t first_observation,
                                                 uint64_t observed, uint64_t completed_scans) {
        if (!frame.empty()) {
            if (frame_events) {
                std::cerr << "frame " << first_observation << ' ' << observed;
                if (scan_events)
                    std::cerr << ' ' << completed_scans;
                std::cerr << '\n';
            }
            std::cout.write(reinterpret_cast<const char *>(frame.data()), frame.size()).flush();
            if (!std::cout)
                throw std::runtime_error("output error");
        }
    };
    std::optional<BatchPacker<decltype(emit)>> worker;
    if (pipeline)
        worker.emplace(encoder, emit);
    const auto flush = [&] {
        if (encoder.pending_bytes()) {
            if (worker)
                worker->submit(first_observation, observed, completed_scans);
            else
                emit(encoder.flush(), first_observation, observed, completed_scans);
        }
        queued_scans = 0;
        idle_deadline.reset();
        batch_deadline.reset();
    };

    const auto read_exact = [&](std::span<uint8_t> destination) -> size_t {
        if (destination.empty())
            return 0;
#if defined(__unix__) || defined(__APPLE__)
        size_t offset = 0;
        while (offset < destination.size()) {
            const auto now = (batch_deadline || idle_deadline) ? Clock::now() : Clock::time_point{};
            if (batch_deadline && *batch_deadline <= now) {
                flush();
                continue;
            }
            auto deadline = batch_deadline;
            if (idle_deadline && (!deadline || *idle_deadline < *deadline))
                deadline = idle_deadline;
            if (deadline) {
                const auto left = std::chrono::ceil<std::chrono::milliseconds>(*deadline - now).count();
                pollfd input{STDIN_FILENO, POLLIN, 0};
                const auto wait = static_cast<int>(
                    std::clamp<int64_t>(left, 0, std::numeric_limits<int>::max()));
                const auto available = poll(&input, 1, wait);
                if (available < 0 && errno == EINTR)
                    continue;
                if (available < 0)
                    throw std::runtime_error("registered scan input wait error");
                if (!available) {
                    // A blocked packer may return to a pipe already full of scans.
                    // Only restart the ramp after an actual wait for missing input.
                    if (idle_deadline && *idle_deadline <= Clock::now()) {
                        flush();
                        if (ramp) scan_target = 1;
                    }
                    continue;
                }
            }
            const auto received = read(STDIN_FILENO, destination.data() + offset,
                                       destination.size() - offset);
            if (received == 0)
                break;
            if (received < 0 && errno == EINTR)
                continue;
            if (received < 0)
                throw std::runtime_error("registered scan input error");
            offset += static_cast<size_t>(received);
        }
        return offset;
#else
        std::cin.read(reinterpret_cast<char *>(destination.data()), destination.size());
        if (std::cin.bad())
            throw std::runtime_error("registered scan input error");
        return std::cin.gcount();
#endif
    };
#if !defined(__unix__) && !defined(__APPLE__)
    if (flush_ms || idle_flush_ms)
        throw std::invalid_argument("flush milliseconds require POSIX input polling");
#endif
    Bytes scan;
    for (;;) {
        std::array<uint8_t, 4> prefix{};
        const auto received = read_exact(prefix);
        if (received == 0)
            break;
        if (received != prefix.size())
            throw std::runtime_error("short registered scan count");
        uint32_t count = 0;
        for (unsigned byte = 0; byte < prefix.size(); ++byte)
            count |= uint32_t(prefix[byte]) << (8 * byte);
        if (flush_markers && count == std::numeric_limits<uint32_t>::max()) {
            // Explicit sender hint. The marker has no records or scan timestamp.
            flush();
            continue;
        }
        if (count > RevisitEncoder::max_update_bytes / stride)
            throw std::invalid_argument("registered scan exceeds 64 MiB");
        scan.resize(size_t(count) * stride);
        if (read_exact(scan) != scan.size())
            throw std::runtime_error("short registered scan payload");
        const auto ready = Clock::now();
        if (count * MapUpdateEncoder::record_size >
            RevisitEncoder::max_update_bytes - encoder.pending_bytes())
            flush();
        const auto was_empty = encoder.pending_bytes() == 0;
        encoder.queue_scan({scan, stride});
        if (was_empty && encoder.pending_bytes()) {
            first_observation = observed;
            if (flush_ms)
                batch_deadline = ready + std::chrono::milliseconds(flush_ms);
        }
        observed += count;
        ++completed_scans;
        // Close both parts of the first group so subsequent groups keep their original boundaries.
        const auto first_group_boundary = first_frame_scans &&
            (completed_scans == first_frame_scans || completed_scans == scans_per_frame);
        const auto enough_points = point_target &&
            encoder.pending_bytes() / MapUpdateEncoder::record_size >= point_target;
        if (++queued_scans == scan_target || first_group_boundary || enough_points ||
            (batch_deadline && *batch_deadline <= Clock::now())) {
            if (ramp && queued_scans == scan_target)
                scan_target += std::min(scan_target, scans_per_frame - scan_target);
            flush();
        }
        if (idle_flush_ms && (ramp || encoder.pending_bytes()))
            idle_deadline = ready + std::chrono::milliseconds(*idle_flush_ms);
    }
    if (queued_scans)
        flush();
    if (worker)
        worker->drain();
} catch (const std::exception &error) {
    std::cerr << error.what() << '\n';
    return 1;
}
