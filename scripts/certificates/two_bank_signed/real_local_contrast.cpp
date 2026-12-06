// Exhausts the stabilizer Lagrangians in the three-bit real contrast test.
#include <algorithm>
#include <array>
#include <bitset>
#include <cstdint>
#include <iostream>
#include <string>
#include <vector>

namespace {
constexpr int logical_bits = 3;
constexpr int local_dimension = 1 << logical_bits;
constexpr int stabilizer_bits = 2 * logical_bits;
constexpr int stabilizer_dimension = 1 << stabilizer_bits;
constexpr int pauli_count = stabilizer_dimension * stabilizer_dimension;
constexpr int basis_size = stabilizer_dimension;
using permutation = std::array<int, local_dimension>;
using paulis = std::bitset<pauli_count>;

bool parity(int value) {
    return __builtin_parity(static_cast<unsigned>(value));
}

bool commute(int left, int right) {
    const int left_x = left & (stabilizer_dimension - 1);
    const int left_z = left >> stabilizer_bits;
    const int right_x = right & (stabilizer_dimension - 1);
    const int right_z = right >> stabilizer_bits;
    return !parity((left_x & right_z) ^ (left_z & right_x));
}

std::vector<permutation> tree_permutations() {
    std::vector<permutation> results;
    for (int mask = 0; mask < (1 << (local_dimension - 1)); ++mask) {
        permutation states{};
        for (int index = 0; index < local_dimension; ++index) {
            states[index] = index;
        }
        for (int level = 0; level < logical_bits; ++level) {
            for (int prefix = 0; prefix < (1 << level); ++prefix) {
                const int control = (1 << level) + prefix - 1;
                if ((mask & (1 << control)) == 0) {
                    continue;
                }
                const int left = prefix << (logical_bits - level);
                const int right = left | (1 << (logical_bits - level - 1));
                for (int& index : states) {
                    if (index == left) {
                        index = right;
                    } else if (index == right) {
                        index = left;
                    }
                }
            }
        }
        results.push_back(states);
    }
    return results;
}

paulis nonvarying_paulis(bool include_one_rotation) {
    const auto permutations = tree_permutations();
    std::array<std::array<bool, local_dimension>, local_dimension> allowed{};
    std::array<std::array<bool, local_dimension>, local_dimension> diagonal{};
    std::array<std::array<bool, local_dimension>, local_dimension> mixing{};
    for (const auto& map : permutations) {
        for (int ax = 1; ax < local_dimension; ++ax) {
            for (int x = 0; x < local_dimension; ++x) {
                allowed[map[x] ^ map[x ^ ax]][ax] = true;
            }
        }
        for (int out_z = 0; out_z < local_dimension; ++out_z) {
            for (int in_z = 0; in_z < local_dimension; ++in_z) {
                int trace = 0;
                for (int x = 0; x < local_dimension; ++x) {
                    trace += parity((out_z & map[x]) ^ (in_z & x)) ? -1 : 1;
                }
                diagonal[out_z][in_z] |= trace != (out_z == in_z ? local_dimension : 0);
            }
        }
    }
    if (include_one_rotation) {
        std::vector<std::array<int, 2>> edges;
        for (int level = 0; level < logical_bits; ++level) {
            for (int prefix = 0; prefix < (1 << level); ++prefix) {
                const int left = prefix << (logical_bits - level);
                const int right = left | (1 << (logical_bits - level - 1));
                edges.push_back({left, right});
            }
        }
        for (int mask = 0; mask < (1 << edges.size()); ++mask) {
            for (std::size_t moving = 0; moving < edges.size(); ++moving) {
                auto before = edges[moving];
                auto after = edges[moving];
                auto swap_pair = [](std::array<int, 2>& pair, std::array<int, 2> edge) {
                    for (auto& index : pair) {
                        if (index == edge[0]) {
                            index = edge[1];
                        } else if (index == edge[1]) {
                            index = edge[0];
                        }
                    }
                };
                for (std::size_t position = moving; position > 0; --position) {
                    if (mask & (1 << (position - 1))) {
                        swap_pair(before, edges[position - 1]);
                    }
                }
                for (std::size_t position = moving + 1; position < edges.size(); ++position) {
                    if (mask & (1 << position)) {
                        swap_pair(after, edges[position]);
                    }
                }
                mixing[after[0] ^ after[1]][before[0] ^ before[1]] = true;
            }
        }
    }
    paulis nonvarying;
    for (int label = 0; label < pauli_count; ++label) {
        const int xb = label & (stabilizer_dimension - 1);
        const int zb = label >> stabilizer_bits;
        const int out_x = xb >> logical_bits;
        const int in_x = xb & (local_dimension - 1);
        const int out_z = zb >> logical_bits;
        const int in_z = zb & (local_dimension - 1);
        bool variable =
            ((!out_x && !in_x) && diagonal[out_z][in_z]) ||
            ((out_x && in_x) && !parity(xb & zb) && allowed[out_x][in_x]);
        if (!parity(xb & zb) && out_x && !in_x) {
            for (int shift = 1; shift < local_dimension; ++shift) {
                variable |= mixing[out_x][shift] && parity(in_z & shift);
            }
        }
        if (!parity(xb & zb) && !out_x && in_x) {
            for (int shift = 1; shift < local_dimension; ++shift) {
                variable |= mixing[shift][in_x] && parity(out_z & shift);
            }
        }
        nonvarying[label] = !variable;
    }
    return nonvarying;
}

struct searcher {
    const paulis nonvarying;
    std::array<paulis, pauli_count> commuting_bits;
    std::array<paulis, pauli_count> nonvarying_cospheres;
    std::array<int, stabilizer_bits> basis{};
    std::array<int, basis_size> subgroup{0};
    std::array<std::uint64_t, stabilizer_bits + 1> visited{};

    explicit searcher(bool include_one_rotation) : nonvarying(nonvarying_paulis(include_one_rotation)) {
        for (int label = 0; label < pauli_count; ++label) {
            if (!nonvarying[label]) {
                continue;
            }
            for (int other = 0; other < pauli_count; ++other) {
                nonvarying_cospheres[label][other] = nonvarying[label ^ other];
                commuting_bits[label][other] = commute(label, other);
            }
        }
    }

    bool try_extend(const paulis& candidates, int depth, int min_pivot, int taken_mask) {
        ++visited[depth];
        if (depth == stabilizer_bits) {
            return true;
        }
        const int max_pivot = 2 * stabilizer_bits - (stabilizer_bits - depth);
        int max_label = pauli_count;
        for (int pivot = min_pivot; pivot <= max_pivot; ++pivot) {
            const int step = (1 << (pivot + 1));
            const int start = (1 << pivot);
            if ((taken_mask & start) != 0) {
                continue;
            }
            for (int label = start; label < max_label; label += step) {
                if (!candidates[label]) {
                    continue;
                }
                basis[depth] = label;
                auto extension = candidates & commuting_bits[label];
                for (int k = 0; k < (1 << depth); ++k) {
                    const int added = subgroup[k] ^ label;
                    subgroup[(1 << depth) + k] = added;
                    extension &= nonvarying_cospheres[added];
                }
                if (try_extend(extension, depth + 1, pivot + 1, taken_mask | label)) {
                    return true;
                }
            }
        }
        return false;
    }
};
}  // namespace

int main(int argc, char** argv) {
    const bool include_one_rotation = argc == 2 && std::string(argv[1]) == "one-rotation";
    auto* solver = new searcher(include_one_rotation);
    const bool found = solver->try_extend(solver->nonvarying, 0, 0, 0);
    std::cout << "Nonvarying Lagrangian: " << (found ? "yes" : "no") << '\n';
    if (found) {
        for (const auto v : solver->basis) {
            std::cout << v << ' ';
        }
        std::cout << '\n';
    }
    std::cout << "Visited prefix nodes by rank:";
    for (const auto n : solver->visited) {
        std::cout << ' ' << n;
    }
    std::cout << '\n';
    constexpr std::array<std::uint64_t, stabilizer_bits + 1> expected{
        1, 2352, 170393, 275402, 25368, 0, 0,
    };
    const bool verified = include_one_rotation ? !found && solver->visited == expected : found;
    delete solver;
    if (!verified) {
        std::cerr << "The contrast enumeration did not match the certificate.\n";
        return 1;
    }
    return 0;
}
