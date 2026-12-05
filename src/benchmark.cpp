#include "cloudbench/cloudbench.hpp"
#include <algorithm>
#include <chrono>
#include <cmath>
#include <stdexcept>
#include <string_view>
#include <unordered_set>

namespace cloudbench {
namespace {
using Clock = std::chrono::steady_clock;
double elapsed(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration<double>(b - a).count();
}
double percentile(std::vector<double> samples, double quantile) {
    auto i = static_cast<size_t>(std::ceil(quantile * samples.size())) - 1;
    std::nth_element(samples.begin(), samples.begin() + i, samples.end());
    return samples[i];
}
std::string_view key(View data, size_t i, size_t len) {
    return {reinterpret_cast<const char *>(data.data() + i), len};
}
void verify(Block b, const Decoded &d, Fidelity fidelity, Metrics &m,
            double &forward, double &reverse) {
    const auto n = b.records.size() / b.stride;
    if (b.stride != d.stride || n != d.input_count ||
        d.records.size() % b.stride)
        throw std::runtime_error("invalid decoded record layout");
    auto k = d.records.size() / b.stride;
    if (fidelity == Fidelity::geometry) {
        auto q = compare_geometry(b, {d.records, d.stride});
        m.retained += k;
        m.lost_xyz += q.missing;
        m.new_xyz += q.introduced;
        forward += q.forward_mse * n;
        reverse += q.reverse_mse * k;
        m.hausdorff = std::max(m.hausdorff, q.hausdorff);
        return;
    }
    if (k > n ||
        (fidelity == Fidelity::ordered_subset ? n - k > n / 5 : n != k))
        throw std::runtime_error("record count guarantee failed");
    if (k == n) {
        if (!std::equal(b.records.begin(), b.records.end(), d.records.begin()))
            throw std::runtime_error("bit-exact round trip failed");
    } else {
        std::unordered_set<std::string_view> remaining;
        size_t pos = 0;
        for (size_t j = 0; j < d.records.size(); j += b.stride) {
            auto record = key(d.records, j, b.stride);
            while (pos < b.records.size() &&
                   key(b.records, pos, b.stride) != record)
                pos += b.stride;
            if (pos == b.records.size())
                throw std::runtime_error(
                    "output is not an exact input subsequence");
            remaining.insert(record.substr(0, 12));
            pos += b.stride;
        }
        std::unordered_set<std::string_view> missing;
        for (size_t j = 0; j < b.records.size(); j += b.stride) {
            auto xyz = key(b.records, j, 12);
            if (!remaining.contains(xyz))
                missing.insert(xyz);
        }
        m.lost_xyz += missing.size();
        if (!missing.empty()) {
            auto q = compare_geometry(b, {d.records, d.stride});
            forward += q.forward_mse * n;
            reverse += q.reverse_mse * k;
            m.hausdorff = std::max(m.hausdorff, q.hausdorff);
        }
        // Subsequence verification proves that no new XYZ were introduced.
    }
    m.retained += k;
}
} // namespace
Metrics benchmark(const Codec &codec, Block source, const Settings &cfg) {
    auto positive = [](double n) { return std::isfinite(n) && n > 0; };
    if (source.stride < 12 || source.stride > 4096 || source.records.empty() ||
        source.records.size() % source.stride || !cfg.batch_points ||
        !cfg.tcp_mss || !cfg.repeats ||
        cfg.batch_points > 64u * 1024 * 1024 / source.stride ||
        !positive(cfg.channel_bps) || cfg.input_rates.empty() ||
        !std::all_of(cfg.input_rates.begin(), cfg.input_rates.end(), positive))
        throw std::invalid_argument("invalid benchmark input");
    Metrics m;
    double forward = 0, reverse = 0;
    m.points = source.records.size() / source.stride;
    double arrival = 0, encoder = 0, link = 0, decoder = 0, total_enc = 0,
           total_dec = 0;
    std::vector<double> encode_ms, decode_ms, end_to_end_ms;
    for (size_t start = 0; start < m.points; start += cfg.batch_points) {
        size_t count = std::min<size_t>(cfg.batch_points, m.points - start);
        Block b = {source.records.subspan(start * source.stride,
                                          count * source.stride),
                   source.stride};
        if (!m.frames) {
            auto warm = codec.encode(b);
            (void)codec.decode(warm);
        }
        std::vector<double> enc, dec;
        size_t wire = 0;
        for (size_t r = 0; r < cfg.repeats; ++r) {
            auto t0 = Clock::now();
            auto frame = codec.encode(b);
            auto t1 = Clock::now();
            auto output = codec.decode(frame);
            auto t2 = Clock::now();
            enc.push_back(elapsed(t0, t1));
            dec.push_back(elapsed(t1, t2));
            if (!r) {
                verify(b, output, codec.fidelity(), m, forward, reverse);
                wire = frame.size();
            }
        }
        auto e = percentile(enc, .5), d = percentile(dec, .5);
        total_enc += e;
        total_dec += d;
        encode_ms.push_back(1000 * e);
        decode_ms.push_back(1000 * d);
        double first = arrival;
        arrival += count / cfg.input_rates[m.frames % cfg.input_rates.size()];
        encoder = std::max(arrival, encoder) + e;
        m.queue_peak_ms = std::max(m.queue_peak_ms, 1000 * (link - encoder));
        auto segments = (wire + cfg.tcp_mss - 1) / cfg.tcp_mss;
        auto network_bytes = wire + segments * cfg.tcp_ip_header;
        m.network_bytes += network_bytes;
        link = std::max(link, encoder) + 8. * network_bytes / cfg.channel_bps;
        decoder = std::max(link, decoder) + d;
        end_to_end_ms.push_back(1000 * (decoder - first));
        m.frame_bytes += wire;
        ++m.frames;
    }
    m.final_lag_ms = 1000 * (decoder - arrival);
    m.encode_p95_ms = percentile(encode_ms, .95);
    m.decode_p95_ms = percentile(decode_ms, .95);
    m.e2e_p95_ms = percentile(end_to_end_ms, .95);
    m.encode_mpps = m.points / (1e6 * total_enc);
    m.decode_mpps = m.retained / (1e6 * total_dec);
    m.ratio = double(source.records.size()) / m.frame_bytes;
    m.bits_per_point = 8. * m.frame_bytes / m.points;
    m.required_mbps = 8. * m.frame_bytes / (1e6 * arrival);
    m.network_mbps = 8. * m.network_bytes / (1e6 * arrival);
    m.capacity_pps = cfg.channel_bps * m.points / (8. * m.network_bytes);
    forward /= m.points;
    reverse /= m.retained;
    m.d1_rmse = std::sqrt(std::max(forward, reverse));
    m.chamfer_mse = (forward + reverse) / 2;
    return m;
}
} // namespace cloudbench
