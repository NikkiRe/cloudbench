#include "cloudbench/cloudbench.hpp"
#include <algorithm>
#include <array>
#include <bit>
#include <cmath>
#include <cstdint>

#include <limits>
#include <stdexcept>
#include <vector>

namespace cloudbench {
using Point = std::array<double, 3>;
using Points = std::vector<Point>;
namespace {
Points coordinates(Block b) {
    if (b.stride < 12 || b.records.empty() || b.records.size() % b.stride)
        throw std::invalid_argument("invalid geometry block");
    Points points;
    for (size_t pos = 0; pos < b.records.size(); pos += b.stride) {
        Point p;
        for (size_t axis = 0; axis < 3; ++axis) {
            uint32_t bits = 0;
            for (unsigned j = 0; j < 4; ++j)
                bits |= uint32_t(b.records[pos + 4 * axis + j]) << (8 * j);
            p[axis] = std::bit_cast<float>(bits);
            if (!std::isfinite(p[axis]))
                throw std::invalid_argument("nonfinite XYZ in geometry metric");
        }
        points.push_back(p);
    }
    return points;
}
class Tree {
    Points nodes;
    using It = Points::iterator;
    void build(It a, It b, unsigned axis) {
        if (a == b)
            return;
        auto mid = a + (b - a) / 2;
        std::nth_element(
            a, mid, b, [axis](auto &p, auto &q) { return p[axis] < q[axis]; });
        build(a, mid, (axis + 1) % 3);
        build(mid + 1, b, (axis + 1) % 3);
    }
    void nearest(size_t a, size_t b, unsigned axis, const Point &q,
                 double &best) const {
        if (a == b || best == 0)
            return;
        auto mid = a + (b - a) / 2;
        auto &p = nodes[mid];
        double d = 0;
        for (unsigned i = 0; i < 3; ++i)
            d += (p[i] - q[i]) * (p[i] - q[i]);
        best = std::min(best, d);
        double split = q[axis] - p[axis];
        auto next = (axis + 1) % 3;
        if (split < 0) {
            nearest(a, mid, next, q, best);
            if (split * split < best)
                nearest(mid + 1, b, next, q, best);
        } else {
            nearest(mid + 1, b, next, q, best);
            if (split * split < best)
                nearest(a, mid, next, q, best);
        }
    }

  public:
    explicit Tree(Points p) : nodes(std::move(p)) {
        std::sort(nodes.begin(), nodes.end());
        nodes.erase(std::unique(nodes.begin(), nodes.end()), nodes.end());
        build(nodes.begin(), nodes.end(), 0);
    }
    size_t size() const { return nodes.size(); }
    double nearest2(const Point &q) const {
        double best = std::numeric_limits<double>::infinity();
        nearest(0, nodes.size(), 0, q, best);
        return best;
    }
};
struct Distance {
    double mean_sq = 0, max_sq = 0;
};
Distance directed(const Points &source, const Tree &target) {
    Distance d;
    for (auto &p : source) {
        auto v = target.nearest2(p);
        d.mean_sq += v;
        d.max_sq = std::max(d.max_sq, v);
    }
    d.mean_sq /= source.size();
    return d;
}
} // namespace
GeometryMetrics compare_geometry(Block original, Block restored) {
    auto src = coordinates(original), out = coordinates(restored);
    Tree src_tree(src), out_tree(out);
    auto a = directed(src, out_tree), b = directed(out, src_tree);
    // Geometry sets ignore multiplicity and signed zero. Compare their
    // intersection independently of source order and nearest-neighbor error.
    auto unique = [](Points &p) {
        std::sort(p.begin(), p.end());
        p.erase(std::unique(p.begin(), p.end()), p.end());
    };
    unique(src);
    unique(out);
    size_t i = 0, j = 0, common = 0;
    while (i < src.size() && j < out.size()) {
        if (src[i] < out[j])
            ++i;
        else if (out[j] < src[i])
            ++j;
        else {
            ++i;
            ++j;
            ++common;
        }
    }
    return {src.size(),
            out.size(),
            src.size() - common,
            out.size() - common,
            a.mean_sq,
            b.mean_sq,
            std::sqrt(std::max(a.max_sq, b.max_sq))};
}
} // namespace cloudbench
