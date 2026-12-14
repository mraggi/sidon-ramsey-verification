// Standalone SR(8) upper-bound cross-check. No input files or saved catalogues.
// g++ -std=c++17 -O3 -march=native -fopenmp crosscheck.cpp -o crosscheck
// OMP_NUM_THREADS=4 ./crosscheck
#include <algorithm>
#include <array>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>

namespace {
using Mask = unsigned __int128;
using Word = std::uint64_t;
using Sets = std::vector<Mask>;
constexpr int last = 82;  // use positions 0,...,82 throughout
constexpr Mask bit(int x) { return Mask(1) << x; }
constexpr Mask board = bit(last + 1) - 1;

void require(bool ok, const char *what) {
    if (!ok) {
        std::fprintf(stderr, "Cross-check failed: %s\n", what);
        std::exit(1);
    }
}

int first(Mask m) {  // m != 0
    return Word(m) ? __builtin_ctzll(Word(m)) : 64 + __builtin_ctzll(Word(m >> 64));
}

int size_of(Mask m) {
    return __builtin_popcountll(Word(m)) + __builtin_popcountll(Word(m >> 64));
}

// Fix 0 and L and insert interior marks in ascending order. prefix includes
// 0 but excludes L. reversed is its reflection at L. used includes the
// distances to L. Since the first and last gaps differ we can insist on
// the larger gap being last, then emit both orientations.
struct Endpoints {
    int L;
    Sets tens, elevens;

    void visit(int n, int first_gap, Mask prefix, Mask reversed, Mask used, Mask possible) {
        if (n >= 10) {
            require(n < 12, "found a 12-set");
            Sets &out = n == 10 ? tens : elevens;
            out.push_back(prefix | bit(L));
            out.push_back(reversed | 1);
        }
        if (!possible) return;

        // From the trial point to L at least q gaps must fit. Compute unused
        // distances BEFORE adding the trial point. The final gap exceeds the
        // first gap, and all gaps must be distinct and unused.
        int q = std::max(1, 10 - n);
        Mask gaps = ~(used | 1);
        int lower = 0;
        for (int i = 1; i < q; ++i) {
            lower += first(gaps);
            gaps &= gaps - 1;
        }
        lower += std::max(first(gaps), first_gap + 1);
        while (possible) {
            int x = first(possible);
            if (x + lower > L) break;
            possible &= possible - 1;
            Mask left = reversed >> (L - x), right = bit(L - x);
            if ((left & right) || ((left | right) & used)) continue;
            Mask next = used | left | right;
            // A later y with y-x already used can be deleted immediately.
            visit(n + 1, first_gap ? first_gap : x, prefix | bit(x), reversed | right,
                  next, possible & ~(next << x));
        }
    }

    void generate(int span) {
        L = span;
        visit(2, 0, 1, bit(L), bit(L), bit(L) - 2);
        for (Sets *out : {&tens, &elevens}) {
            std::sort(out->begin(), out->end());
            require(std::adjacent_find(out->begin(), out->end()) == out->end(),
                    "duplicate ruler");
        }
    }
};

int cost(Mask m, bool mixed = false) {
    static constexpr int weights[] = {
        100,97,92,89,84,80,75,72,68,64,60,57,54,52,48,45,42,39,37,34,31,
        29,27,25,24,22,19,17,16,14,12,10,8,7,5,4,3,3,2,1,0,0
    };
    int total = 0;
    for (; m; m &= m - 1) {
        int x = first(m), d = std::min(x, last - x);
        total += mixed ? std::max(25 - d, 0) : weights[d];
    }
    return total;
}

Sets elevens;
std::array<Sets, 1001> uniform, mixed;  // at most 10 * 100 per ten-set
constexpr int min_ten = 267, min_mixed = 44, min_nine = 17;

// When adding x in ascending order, the distances to existing marks are
// their reflected positions shifted down by last-x.
struct Prefix {
    Mask reflected = 0, used = 0;

    bool extend(int x, Prefix &out) const {
        Mask distances = reflected >> (last - x);
        if (distances & used) return false;
        out = {reflected | bit(last - x), used | distances};
        return true;
    }
};

// Independent check of the nine-set bound. No span estimate is needed.
int cheap_nines(int start, int need, int budget, Prefix p) {
    if (!need) {
        require(budget == 0, "nine-set cheaper than 17");
        return 1;
    }
    int count = 0;
    for (int x = start; x + need <= last + 1; ++x) {
        int c = cost(bit(x), true);
        Prefix next;
        if (c <= budget && p.extend(x, next))
            count += cheap_nines(x + 1, need - 1, budget - c, next);
    }
    return count;
}

void catalogue() {
    std::array<Endpoints, last + 1> by_span;
    // Ten marks need at least 45 positive differences.
    #pragma omp parallel for schedule(dynamic, 1)
    for (int L = last; L >= 45; --L) by_span[L].generate(L);

    int tens = 0, shortest = last + 1;
    for (int L = last; L >= 45; --L) {
        for (Mask r : by_span[L].elevens) {
            shortest = L;
            for (int j = 0; j + L <= last; ++j) elevens.push_back(r << j);
        }
        for (Mask r : by_span[L].tens) {
            for (int j = 0; j + L <= last; ++j) {
                Mask m = r << j;
                int a = cost(m), b = cost(m, true);
                require(a >= min_ten && b >= min_mixed, "ten-set below cost bound");
                uniform[a].push_back(m);
                mixed[b].push_back(m);
                ++tens;
            }
        }
        Sets().swap(by_span[L].tens);
    }
    require(tens == 24751806 && elevens.size() == 15958 && shortest == 72,
            "catalogue totals or minimum span");
    require(!uniform[min_ten].empty() && !mixed[min_mixed].empty(), "ten-set minima");
    require(cheap_nines(0, 9, min_nine, {}) == 2, "nine-set minimum");
    std::printf("10-sets %d, 11-sets %zu, 12-sets 0, minimum 11-span %d\n",
                tens, elevens.size(), shortest);
    std::printf("Minimum costs for tens %d and %d, for nines %d\n",
                min_ten, min_mixed, min_nine);
}

bool split(Mask m, int a, int b, Prefix left = {}, Prefix right = {}) {
    if (!m) return !a && !b;
    int x = first(m);
    m &= m - 1;
    Prefix next;
    if (a && left.extend(x, next) && split(m, a - 1, b, next, right)) return true;
    return b && right.extend(x, next) && split(m, a, b - 1, left, next);
}

// Check the forced last class directly by sums, including doubles.
bool unique_sums(Mask m) {
    bool seen[2 * last + 1] = {};
    for (Mask a = m; a; a &= a - 1) {
        for (Mask b = a; b; b &= b - 1) {
            int s = first(a) + first(b);
            if (seen[s]) return false;
            seen[s] = true;
        }
    }
    return true;
}

// Try tens in nondecreasing cost order. At each level one of the k tens
// has cost <= budget/k. Equal-cost choices are all included.
template<int k>
bool cover(Mask m, int budget, int previous = min_ten) {
    // Above this tuning threshold a direct split is faster. It drops the
    // ordering restriction, which only broadens the set of possibilities.
    if constexpr (k == 2) {
        if (budget >= 604) return split(m, 10, 10);
    }
    for (int w = previous; w <= budget / k; ++w) {
        for (Mask a : uniform[w]) {
            if (a & ~m) continue;
            if constexpr (k == 2) {
                if (unique_sums(m ^ a)) return true;
            } else if (cover<k - 1>(m ^ a, budget - w, w)) return true;
        }
    }
    return false;
}

bool complete39(Mask m) {
    int budget = cost(m, true) - min_nine;
    for (int i = min_mixed; i <= budget / 3; ++i) {
        for (Mask a : mixed[i]) {
            if (a & ~m) continue;
            Mask rest = m ^ a;
            for (int j = i; j <= (budget - i) / 2; ++j) {
                for (Mask b : mixed[j]) {
                    if (!(b & ~rest) && split(rest ^ b, 10, 9)) return true;
                }
            }
        }
    }
    return false;
}

// Any completion of 28 points needs a ten. Generate every such subset
// directly and test both possible splits of the other 18 points.
bool complete28(Mask candidates, Mask rest, int need = 10, Prefix p = {}) {
    if (!need) return split(rest, 10, 8) || split(rest, 9, 9);
    while (size_of(candidates) >= need) {
        int x = first(candidates);
        candidates &= candidates - 1;
        Prefix next;
        if (p.extend(x, next) && complete28(candidates, rest ^ bit(x), need - 1, next))
            return true;
    }
    return false;
}

void controls() {
    // Five ten-sets from partition A, converted from one-based indices.
    int rows[5][10] = {
        {13,17,20,22,30,36,54,69,80,81}, {2,4,19,39,40,44,52,62,68,71},
        {8,12,32,34,41,47,59,64,75,78}, {10,15,24,27,35,45,51,58,73,77},
        {7,25,26,29,38,49,55,63,65,70}
    };
    Mask r[5] = {};
    for (int i = 0; i < 5; ++i)
        for (int x : rows[i]) r[i] |= bit(x - 1);
    Mask a = r[0] | r[1] | r[2];
    Mask b = a | r[3], c = b | r[4];
    require(size_of(c) == 50 && cover<5>(c, cost(c)), "five tens control");
    require(complete39(b ^ bit(12)), "three tens and a nine control");
    Mask x = a ^ bit(12) ^ bit(16), y = a ^ bit(12) ^ bit(1);
    require(complete28(x, x) && complete28(y, y), "28-point positive controls");
    require(cover<2>(r[0] | r[1], cost(r[0] | r[1])), "two tens control");
    Mask u = bit(50) - 1, v = bit(39) - 1, w = bit(28) - 1;
    require(!cover<5>(u, cost(u)) && !complete39(v) && !complete28(w, w),
            "consecutive-interval controls");
    std::puts("Residual controls passed");
}

// For each fixed first vertex, index only its later disjoint neighbors.
// A point's incidence bitset marks all neighbors containing that point.
// Removing the 11 corresponding incidence sets leaves exactly the disjoint
// neighbors. Retain later indices only, so each clique has a unique path.
struct Graph {
    std::vector<Mask> local;
    std::vector<int> fees;
    std::vector<Word> incidence, adjacency;
    int stride;
    std::uint64_t counts[7] = {}, passed = 0;

    Word *row(int a) { return adjacency.data() + a * stride; }

    void build(int n) {
        stride = (n + 63) / 64;
        incidence.assign((last + 1) * stride, 0);
        adjacency.assign(n * stride, 0);
        for (int a = 0; a < n; ++a) {
            for (Mask m = local[a]; m; m &= m - 1)
                incidence[first(m) * stride + a / 64] |= Word(1) << (a % 64);
        }
        for (int a = 0; a < n; ++a) {
            Word *out = row(a);
            std::fill(out + a / 64, out + stride, ~Word(0));
            for (Mask m = local[a]; m; m &= m - 1) {
                const Word *remove = incidence.data() + first(m) * stride;
                for (int j = a / 64; j < stride; ++j) out[j] &= ~remove[j];
            }
            out[a / 64] &= ~Word(0) << (a % 64);  // diagonal already cleared
            if (n % 64) out[stride - 1] &= (Word(1) << (n % 64)) - 1;
        }
    }

    // Unroll the one-word common-neighbor intersection for each depth.
    // Deeper cliques must be visited even if a triple fails its cost test.
    void extend(int a, int b, Mask rest) {
        const Word *A = row(a), *B = row(b);
        for (int j = b / 64; j < stride; ++j) {
            for (Word s = A[j] & B[j]; s; s &= s - 1) {
                int d = 64 * j + __builtin_ctzll(s);
                ++counts[4];
                Mask left = rest ^ local[d];
                require(!complete39(left), "completion after four elevens");
                const Word *D = row(d);
                for (int h = j; h < stride; ++h) {
                    for (Word t = A[h] & B[h] & D[h]; t; t &= t - 1) {
                        int e = 64 * h + __builtin_ctzll(t);
                        ++counts[5];
                        Mask tail = left ^ local[e];
                        require(!complete28(tail, tail), "completion after five elevens");
                        const Word *E = row(e);
                        for (int l = h; l < stride; ++l)
                            counts[6] += __builtin_popcountll(A[l] & B[l] & D[l] & E[l]);
                    }
                }
            }
        }
    }

    void anchor(int i) {
        local.clear();
        fees.clear();
        Mask x = elevens[i];
        for (int j = i + 1; j < int(elevens.size()); ++j) {
            if (x & elevens[j]) continue;
            local.push_back(elevens[j]);
            fees.push_back(cost(elevens[j]));
        }
        int n = int(local.size());
        counts[2] += n;
        if (n < 2) return;
        build(n);
        int initial = cost(board ^ x);
        for (int a = 0; a < n; ++a) {
            for (int j = a / 64; j < stride; ++j) {
                for (Word s = row(a)[j]; s; s &= s - 1) {
                    int b = 64 * j + __builtin_ctzll(s);
                    ++counts[3];
                    int budget = initial - fees[a] - fees[b];
                    Mask rest = board ^ x ^ local[a] ^ local[b];
                    if (budget >= 5 * min_ten) {
                        ++passed;
                        require(!cover<5>(rest, budget), "completion after three elevens");
                    }
                    extend(a, b, rest);
                }
            }
        }
    }
};
}  // namespace

int main() {
    catalogue();
    controls();
    std::fflush(stdout);
    std::uint64_t totals[7] = {}, passed = 0;
    #pragma omp parallel
    {
        Graph g;
        #pragma omp for schedule(dynamic, 4)
        for (int i = 0; i < int(elevens.size()); ++i) g.anchor(i);
        #pragma omp critical
        {
            for (int k = 2; k <= 6; ++k) totals[k] += g.counts[k];
            passed += g.passed;
        }
    }
    constexpr std::uint64_t expected[] = {0, 0, 9328232, 130576218, 15660345, 2142, 0};
    for (int k = 2; k <= 6; ++k) {
        std::printf("%d-cliques %llu\n", k, (unsigned long long)totals[k]);
        require(totals[k] == expected[k], "clique count");
    }
    std::printf("Triples passing initial bound %llu\n", (unsigned long long)passed);
    require(passed == 130084672, "initial cost test");
    std::puts("VERIFIED SR(8) <= 83");
}
