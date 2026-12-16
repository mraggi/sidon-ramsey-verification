// Search [82] for two classes of size 11 and six of size 10.
// Input: the normalized binary catalogues from rulers.cpp (maximum span 81).
// With no offsets, stop at the first successful pair. With offsets, try each
// requested pair and print one JSON array per success in argument order.
#include <algorithm>
#ifdef __BMI2__
#include <immintrin.h>
#endif
#include <array>
#include <atomic>
#include <charconv>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

using Mask = unsigned __int128;
using Word = std::uint64_t;
using Partition = std::array<Mask, 8>;
using Pair = std::pair<Mask, Mask>;

constexpr int N = 82;
constexpr Mask bit(int x) {
    return Mask(1) << x;
}
constexpr Mask board = bit(N) - 1;

static int first(Mask x) {
    return Word(x) ? __builtin_ctzll(Word(x)) : 64 + __builtin_ctzll(Word(x >> 64));
}

static bool sidon(Mask points) {
    Mask used = 0;
    while (points) {
        int x = first(points);
        points &= points - 1;
        Mask differences = points >> x;
        if (differences & used)
            return false;
        used |= differences;
    }
    return true;
}

static int cost(Mask m) {
    constexpr int w[] = {100, 97, 92, 89, 84, 80, 75, 72, 68, 64, 60, 57, 54, 52,
                         48,  45, 42, 39, 37, 34, 31, 29, 27, 25, 24, 22, 19, 17,
                         16,  14, 12, 10, 8,  7,  5,  4,  3,  3,  2,  1,  0};
    int total = 0;
    for (; m; m &= m - 1) {
        int x = first(m);
        total += w[std::min(x, N - 1 - x)];
    }
    return total;
}

template <int size, class Emit> static void translate(const char *path, int expected, Emit emit) {
    std::ifstream file(path, std::ios::binary);
    if (!file)
        throw std::runtime_error(std::string("cannot open ") + path);
    unsigned char r[size];
    int count = 0;
    while (file.read(reinterpret_cast<char *>(r), size)) {
        Mask m = 0;
        for (int i = 0; i < size; ++i) {
            if (r[i] >= N || (i == 0 ? r[i] != 0 : r[i] <= r[i - 1]))
                throw std::runtime_error("invalid ruler coordinates");
            m |= bit(r[i]);
        }
        if (!sidon(m))
            throw std::runtime_error("non-Sidon ruler");
        for (int shift = 0; shift + r[size - 1] < N; ++shift) {
            if (++count > expected)
                throw std::runtime_error("too many translated rulers");
            emit(m << shift);
        }
    }
    if (file.bad() || !file.eof() || file.gcount() || count != expected)
        throw std::runtime_error("truncated catalogue or unexpected translated count");
}

// The offsets refer to disjoint pairs in unsigned mask order, starting at zero.
// Of a pair and its reflection only the lexicographically smaller is needed.
static std::vector<Pair> representatives(const char *path) {
    std::vector<Mask> large, reflected;
    translate<11>(path, 8214, [&](Mask x) { large.push_back(x); });
    std::sort(large.begin(), large.end());
    if (std::adjacent_find(large.begin(), large.end()) != large.end())
        throw std::runtime_error("duplicate eleven-set");
    for (Mask x : large) {
        Mask y = 0;
        for (; x; x &= x - 1)
            y |= bit(N - 1 - first(x));
        reflected.push_back(y);
    }
    std::vector<Pair> pairs;
    int disjoint = 0;
    for (size_t i = 0; i < large.size(); ++i) {
        for (size_t j = i + 1; j < large.size(); ++j) {
            if (large[i] & large[j])
                continue;
            ++disjoint;
            Pair p(large[i], large[j]);
            Pair mirror = std::minmax(reflected[i], reflected[j]);
            if (p <= mirror)
                pairs.push_back(p);
        }
    }
    if (disjoint != 2285136 || pairs.size() != 1142922)
        throw std::runtime_error("unexpected pair count");
    std::cerr << disjoint << " disjoint pairs, " << pairs.size() << " representatives\n";
    return pairs;
}

// Sort by cost, breaking ties by catalogue order. Only the first prefix
// entries have a bitset index. All later entries remain available by a scan.
struct Tens {
    static constexpr int prefix = 262144; // cache size only, no effect on coverage
    static constexpr int groups = (N + 5) / 6;
    std::vector<Mask> sets;
    std::vector<int> fees;
    std::array<int, 1001> end{};
    // fits[g][s][b] selects the members of block b whose group g is a subset of s.
    Word fits[groups][64][prefix / 64]{};

    void load(const char *path) {
        std::vector<Mask> buckets[1001];
        translate<10>(path, 17249580, [&](Mask m) { buckets[cost(m)].push_back(m); });
        sets.reserve(17249580);
        fees.reserve(17249580);
        for (int c = 0; c <= 1000; ++c) {
            sets.insert(sets.end(), buckets[c].begin(), buckets[c].end());
            fees.insert(fees.end(), buckets[c].size(), c);
            std::vector<Mask>().swap(buckets[c]);
            end[c] = int(sets.size());
        }
        for (int i = 0; i < prefix; ++i) {
            Mask m = sets[i];
            for (int g = 0; g < groups; ++g, m >>= 6)
                fits[g][m & 63][i / 64] |= Word(1) << (i % 64);
        }
        // Start with equality on six bits, then include every submask.
        for (auto &group : fits)
            for (int d = 1; d < 64; d *= 2)
                for (int s = 0; s < 64; ++s)
                    if (s & d)
                        for (int b = 0; b < prefix / 64; ++b)
                            group[s][b] |= group[s ^ d][b];
    }

    void candidates(Mask available, std::vector<int> &out) const {
        out.clear();
        const Word *row[groups];
        for (int g = 0; g < groups; ++g, available >>= 6)
            row[g] = fits[g][available & 63];
        for (int b = 0; b < prefix / 64; ++b) {
            Word matches = row[0][b];
            for (int g = 1; g < groups; ++g)
                matches &= row[g][b];
            for (; matches; matches &= matches - 1)
                out.push_back(64 * b + __builtin_ctzll(matches));
        }
    }
};

// If the last two tens have a large budget, assigning the 20 points directly
// can be cheaper. Earlier cost order may be dropped at this step. Each class
// gains only points below its current minimum, so a shift gives all new gaps.
static bool split(Mask r, Mask a, Mask b, Mask da, Mask db, int leftA, int leftB, Partition &out) {
    if (!r) {
        out[2] = a;
        out[3] = b;
        return true;
    }
    int x = Word(r >> 64) ? 127 - __builtin_clzll(Word(r >> 64)) : 63 - __builtin_clzll(Word(r));
    r ^= bit(x);
    return (leftA && !(da & (a >> x)) &&
            split(r, a | bit(x), b, da | (a >> x), db, leftA - 1, leftB, out)) ||
           (leftB && !(db & (b >> x)) &&
            split(r, a, b | bit(x), da, db | (b >> x), leftA, leftB - 1, out));
}

// Cache candidates compatible with the two fixed elevens. With BMI2,
// packing the 60 free positions into a word makes the disjointness test
// a single AND. The original masks work identically on other targets.
#ifdef __BMI2__
using Local = Word;
static Word pack(Mask m, Mask free) {
    return _pext_u64(Word(m), Word(free)) |
           (_pext_u64(Word(m >> 64), Word(free >> 64)) << __builtin_popcountll(Word(free)));
}
#else
using Local = Mask;
static Mask pack(Mask m, Mask) {
    return m;
}
#endif

struct Cache {
    std::vector<Local> masks;
    std::vector<int> ids;
    void reset() {
        masks.clear();
        ids.clear();
    }
    void append(Local m, int i) {
        masks.push_back(m);
        ids.push_back(i);
    }

    template <class Visit> bool each(size_t from, int stop, Local taken, Visit visit) const {
        size_t j = from;
#if defined(__AVX512F__) && defined(__BMI2__)
        auto used = _mm512_set1_epi64(taken);
        for (; j + 8 <= ids.size() && ids[j] < stop; j += 8) {
            auto batch = _mm512_loadu_si512(masks.data() + j);
            unsigned matches = _mm512_testn_epi64_mask(used, batch);
            for (; matches; matches &= matches - 1) {
                size_t t = j + __builtin_ctz(matches);
                if (ids[t] >= stop)
                    return false;
                if (visit(t))
                    return true;
            }
        }
#endif
        for (; j < ids.size() && ids[j] < stop; ++j)
            if (!(masks[j] & taken) && visit(j))
                return true;
        return false;
    }
};

struct Search {
    const Tens &tens;
    Cache root, rest;
    std::vector<int> ids;
    int cached = 0;

    explicit Search(const Tens &t) : tens(t) {}

    // In a cover by k tens the cheapest costs at most floor(budget/k).
    // Removing it reduces the budget by its actual cost. Increasing the
    // index avoids permutations and still allows ties in cost.
    template <int k>
    bool cover(Mask r, int budget, int start, Local taken, size_t from, Partition &out) {
        int stop = tens.end[budget / k];
        if (start >= stop)
            return false;
        if (k == 2 && stop - std::max(start, cached) > 45000)
            return split(r, 0, 0, 0, 0, 10, 10, out);
        auto take = [&](int i, Local next, size_t pos) {
            Mask left = r ^ tens.sets[i];
            if constexpr (k == 2) {
                if (!sidon(left))
                    return false;
                out[2] = left;
            } else if (!cover<k - 1>(left, budget - tens.fees[i], i + 1, next, pos, out)) {
                return false;
            }
            out[k + 1] = tens.sets[i];
            return true;
        };
        if (start < cached &&
            rest.each(
                from, stop, taken,
                [&](size_t j) { return take(rest.ids[j], taken | rest.masks[j], j + 1); }))
            return true;
        for (int i = std::max(start, cached); i < stop; ++i)
            if (!(tens.sets[i] & ~r) && take(i, 0, 0))
                return true;
        return false;
    }

    bool solve(Pair p, Partition &out, bool report = false) {
        out[0] = p.first;
        out[1] = p.second;
        Mask r = board ^ p.first ^ p.second;
        int budget = cost(r), stop = tens.end[budget / 6];
        // In replay mode, independently count the first-step options in the
        // paper by scanning the full catalogue, including the unindexed tail.
        if (report) {
            int available = 0, eligible = 0;
            for (size_t i = 0; i < tens.sets.size(); ++i) {
                if (tens.sets[i] & ~r)
                    continue;
                ++available;
                eligible += tens.fees[i] <= budget / 6;
            }
            std::cerr << "Available tens " << available << ", budget " << budget
                      << ", cutoff " << budget / 6 << ", eligible first tens " << eligible << '\n';
        }
        tens.candidates(r, ids);
        root.reset();
        for (int i : ids)
            root.append(pack(tens.sets[i], r), i);
        for (size_t j = 0; j < root.ids.size() && root.ids[j] < stop; ++j) {
            int i = root.ids[j], c = tens.fees[i];
            // The fourth set in cost order costs <= (budget-3*c)/3.
            // Cache through this bound, and scan any extra entries in cover.
            cached = std::min(Tens::prefix, tens.end[(budget - 3 * c) / 3]);
            rest.reset();
            root.each(j + 1, cached, root.masks[j], [&](size_t t) {
                rest.append(root.masks[t], root.ids[t]);
                return false;
            });
            if (cover<5>(r ^ tens.sets[i], budget - c, i + 1, 0, 0, out)) {
                out[7] = tens.sets[i];
                return true;
            }
        }
        cached = 0;
        for (int i = Tens::prefix; i < stop; ++i) {
            Mask m = tens.sets[i];
            if (!(m & ~r) && cover<5>(r ^ m, budget - tens.fees[i], i + 1, 0, 0, out)) {
                out[7] = m;
                return true;
            }
        }
        return false;
    }
};

static void print(const Partition &rows, int offset) {
    Mask used = 0;
    for (size_t i = 0; i < rows.size(); ++i) {
        Mask m = rows[i];
        int n = __builtin_popcountll(Word(m)) + __builtin_popcountll(Word(m >> 64));
        if ((used & m) || n != (i < 2 ? 11 : 10) || !sidon(m))
            throw std::runtime_error("invalid search result");
        used |= m;
    }
    if (used != board)
        throw std::runtime_error("incomplete search result");
    std::cerr << "Found a partition at pair " << offset << '\n';
    for (size_t i = 0; i < rows.size(); ++i) {
        std::cout << (i ? ",[" : "[[");
        for (Mask m = rows[i]; m; m &= m - 1)
            std::cout << (m == rows[i] ? "" : ",") << (first(m) + 1);
        std::cout << ']';
    }
    std::cout << "]\n";
}

int main(int argc, char **argv) try {
    if (argc < 3)
        throw std::runtime_error("usage: search82 RULERS10.bin RULERS11.bin [offset ...]");
    const auto pairs = representatives(argv[2]);
    std::vector<int> requested;
    for (int j = 3; j < argc; ++j) {
        std::string s = argv[j];
        int i;
        auto parsed = std::from_chars(s.data(), s.data() + s.size(), i);
        if (parsed.ec != std::errc{} || parsed.ptr != s.data() + s.size() || i < 0 ||
            i >= int(pairs.size()))
            throw std::runtime_error("invalid pair offset: " + s);
        requested.push_back(i);
    }

    static Tens tens; // keep the bitset tables off the stack
    tens.load(argv[1]);
    if (!requested.empty()) {
        Search search(tens);
        bool found = false;
        for (int i : requested) {
            Partition rows{};
            if (search.solve(pairs[i], rows, true)) {
                print(rows, i);
                found = true;
            } else {
                std::cerr << "No completion at pair " << i << '\n';
            }
        }
        return found ? 0 : 1;
    }

    // In a parallel search allow earlier pairs to finish before reporting.
    std::atomic<int> best(int(pairs.size()));
    Partition result{};
#pragma omp parallel
    {
        Search search(tens);
#pragma omp for schedule(dynamic, 8)
        for (int i = 0; i < int(pairs.size()); ++i) {
            if (i >= best.load())
                continue;
            Partition rows{};
            if (search.solve(pairs[i], rows)) {
#pragma omp critical
                {
                    if (i < best.load()) {
                        best.store(i);
                        result = rows;
                    }
                }
            }
        }
    }
    if (best.load() == int(pairs.size()))
        return 1;
    print(result, best.load());
    return 0;
} catch (const std::exception &e) {
    std::cerr << e.what() << '\n';
    return 2;
}
