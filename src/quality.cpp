#include "cloudbench/cloudbench.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iostream>
#include <iterator>
#include <stdexcept>
using namespace cloudbench;
Bytes read_bytes(const char *path) {
    std::ifstream in(path, std::ios::binary);
    if (!in)
        throw std::runtime_error("cannot open XYZ file");
    return Bytes(std::istreambuf_iterator<char>(in), {});
}
int main(int argc, char **argv) try {
    if (argc != 3)
        throw std::runtime_error(
            "cloudquality ORIGINAL_XYZ_F32 DECODED_XYZ_F32");
    auto src = read_bytes(argv[1]), out = read_bytes(argv[2]);
    auto g = compare_geometry({src, 12}, {out, 12});
    std::cout
        << "input,output,unique_in,unique_out,d1_rmse,hausdorff,chamfer_mse\n"
        << src.size() / 12 << ',' << out.size() / 12 << ',' << g.unique_in
        << ',' << g.unique_out << ','
        << std::sqrt(std::max(g.forward_mse, g.reverse_mse)) << ','
        << g.hausdorff << ',' << (g.forward_mse + g.reverse_mse) / 2 << '\n';
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 1;
}
