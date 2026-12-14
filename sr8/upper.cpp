// Verify SR(8) <= 83 using a translated catalogue, increasing cliques,
// and bit-parallel containment tests. No input files or cached results.
#include <algorithm>
#include <cassert>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <vector>
#ifdef NDEBUG
#error Assertions must be on
#endif
using namespace std;
namespace {
void require(bool ok, const char *what) {
    if (!ok) {
        fprintf(stderr, "Verification failed: %s\n", what);
        exit(1);
    }
}
using Board = unsigned __int128;
using Word = uint64_t;
constexpr Board bit(int i) { return Board(1) << i; }
constexpr Board full = bit(83) - 1;
int first(Board b) { return Word(b) ? __builtin_ctzll(Word(b)) : 64 + __builtin_ctzll(Word(b >> 64)); }
int pop(Board b) { return __builtin_popcountll(Word(b)) + __builtin_popcountll(Word(b >> 64)); }
constexpr int weights[] = {100, 97, 92, 89, 84, 80, 75, 72, 68, 64, 60, 57, 54, 52,
                           48,  45, 42, 39, 37, 34, 31, 29, 27, 25, 24, 22, 19, 17,
                           16,  14, 12, 10, 8,  7,  5,  4,  3,  3,  2,  1,  0,  0};
int price(Board b, bool mixed) {
    int cost = 0;
    while (b) {
        int i = first(b), d = min(i, 82 - i);
        cost += mixed ? max(25 - d, 0) : weights[d];
        b &= b - 1;
    }
    return cost;
}
bool sidon(Board b) {
    Board dif = 0;
    while (b) {
        int x = first(b);
        b &= b - 1;
        if (dif & (b >> x)) return false;
        dif |= b >> x;
    }
    return true;
}

// Process in decreasing order. Shift existing points down by x to get all
// new differences. The capacities must sum to the size of r.
bool split(Board r, int p, int q, Board a = 0, Board b = 0, Board da = 0, Board db = 0) {
    if (!r) return p == 0 && q == 0;
    int x = Word(r >> 64) ? 127 - __builtin_clzll(Word(r >> 64)) : 63 - __builtin_clzll(Word(r));
    Board k = bit(x);
    r ^= k;
    return (p && !((a >> x) & da) && split(r, p - 1, q, a | k, b, da | (a >> x), db)) ||
           (q && !((b >> x) & db) && split(r, p, q - 1, a, b | k, da, db | (b >> x)));
}

// Enumerate increasing Sidon subsets, beginning with a supplied prefix.
// rev stores mark j at position 82-j. After choosing x, any later point
// at a used distance from x can be discarded immediately. All remaining
// conflicts are checked directly when a new point is selected.
template <int goal, int maximum, class Visitor>
void generate(int size, Board options, Board picked, Board rev, Board used, Visitor &visit) {
    if (size >= goal) {
        visit(picked, size);
        if (size == maximum) return;
    }
    int limit = 82;
    Board freeGaps = ~(used | 1);
    for (int i = size + 1; i < goal; ++i) { // consecutive gaps strictly after the trial point
        limit -= first(freeGaps);
        freeGaps &= freeGaps - 1;
    }
    while (options) {
        int x = first(options);
        options &= options - 1;
        if (x > limit) return;
        Board fresh = rev >> (82 - x);
        if (fresh & used) continue;
        Board d = used | fresh;
        generate<goal, maximum>(size + 1, options & ~(d << x), picked | bit(x), rev | bit(82 - x), d,
                                visit);
    }
}

// For each block of 64 ten-sets, table[g][s] marks the sets whose six
// membership bits in group g are contained in s. Intersect 14 such masks.
struct Block {
    Word table[14][64]{};
};
struct Index {
    int cap;
    vector<vector<Board>> buckets;
    vector<Board> items;
    vector<int> fee, end;
    vector<Block> pages;
    explicit Index(int c) : cap(c), buckets(c + 1), end(c + 1) {}
    void add(Board b, int w) {
        if (w <= cap) buckets[w].push_back(b);
    }
    void build() {
        for (int w = 0; w <= cap; w++) {
            for (Board b : buckets[w]) {
                items.push_back(b);
                fee.push_back(w);
            }
            end[w] = int(items.size());
        }
        buckets.clear();
        pages.resize((items.size() + 63) / 64);
        for (size_t j = 0; j < items.size(); ++j) {
            Board r = items[j];
            for (int g = 0; g < 14; ++g, r >>= 6)
                pages[j / 64].table[g][int(r & 63)] |= Word(1) << (j % 64);
        }
        // Subset zeta transform. After all six bits, lookup s includes
        // every set with a local membership pattern contained in s.
        for (auto &page : pages)
            for (auto &row : page.table)
                for (int b = 1; b < 64; b *= 2)
                    for (int s = 0; s < 64; s++)
                        if (s & b) row[s] |= row[s ^ b];
    }

    // k tens and, if mixed, one nine. budget excludes a lower bound
    // on the price of the nine. A solution can be sorted by item index.
    // At k=2, high budgets use direct splits instead of a long table scan.
    template <int k, bool mixed> bool cover(Board r, int budget, int start = 0) const {
        if (budget < 0) return false;
        int w = budget / k;
        if constexpr (k == 2 && !mixed) {
            if (w > 350) return split(r, 10, 10);
        }
        // The caps are storage optimizations only. Refuse to certify if
        // the requested search would reach an omitted cost bucket.
        require(w <= cap, "cost index too short");
        int stop = end[w];
        if (start >= stop) return false;
        int s[14];
        Board t = r;
        for (int g = 0; g < 14; g++, t >>= 6) s[g] = int(t & 63);
        for (int j = start / 64; j * 64 < stop; j++) {
            const auto &T = pages[j].table;
            // Test the most selective groups first, then all the rest.
            Word m = T[0][s[0]] & T[13][s[13]] & T[6][s[6]] & T[7][s[7]] & T[4][s[4]] & T[9][s[9]];
            if (!m) continue;
            m &= T[1][s[1]] & T[12][s[12]] & T[5][s[5]] & T[8][s[8]];
            if (!m) continue;
            m &= T[2][s[2]] & T[11][s[11]] & T[3][s[3]] & T[10][s[10]];
            while (m) {
                int idx = 64 * j + __builtin_ctzll(m);
                m &= m - 1;
                if (idx < start || idx >= stop) continue;
                assert((items[idx] & r) == items[idx]);
                Board left = r ^ items[idx];
                if constexpr (k == 2) {
                    if (mixed ? split(left, 10, 9) : sidon(left)) return true;
                } else if (cover<k - 1, mixed>(left, budget - fee[idx], idx + 1))
                    return true;
            }
        }
        return false;
    }
};

Index uniform(420), mixedIndex(100);
vector<Board> big;
int floor9 = 1000, floor10 = 1000;
void catalogue() {
    int minSpan = 83, min10b = 1000, ten = 0, twelve = 0;
    // The two endpoints alone cost at least span-32. To improve on 17,
    // a nine-set must have span at most 48. Include span 49 as well.
    auto nine = [&](Board a, int) {
        int L = 0;
        while ((a >> L) > 1) ++L;
        for (int j = 0; j + L <= 82; j++) floor9 = min(floor9, price(a << j, true));
    };
    generate<9, 9>(1, bit(50) - 2, 1, bit(82), 0, nine);
    assert(floor9 == 17);
    auto process = [&](Board a, int n) {
        int L = 0;
        while ((a >> L) > 1) ++L;
        assert(pop(a) == n && sidon(a));
        for (int j = 0; j + L <= 82; j++) {
            Board z = a << j;
            if (n == 10) {
                ++ten;
                int u = price(z, false), v = price(z, true);
                floor10 = min(floor10, u);
                min10b = min(min10b, v);
                uniform.add(z, u);
                mixedIndex.add(z, v);
            } else if (n == 11) {
                big.push_back(z);
                minSpan = min(minSpan, L);
            } else
                ++twelve;
        }
    };
    generate<10, 12>(1, full ^ 1, 1, bit(82), 0, process);
    sort(big.begin(), big.end());
    assert(adjacent_find(big.begin(), big.end()) == big.end());
    printf("Sets of sizes 10,11,12: %d %zu %d. Minimum span of 11: %d.\n", ten, big.size(), twelve,
           minSpan);
    printf("Minimum costs (uniform 10, mixed 10, mixed 9): %d %d %d.\n", floor10, min10b, floor9);
    assert(ten == 24751806 && big.size() == 15958 && !twelve && minSpan == 72 && floor10 == 267 &&
           min10b == 44);
    uniform.build();
    mixedIndex.build();
}
int five(Board r, bool &found) {
    int count = 0;
    auto visit = [&](Board a, int n) {
        if (n != 10) return;
        ++count;
        if (split(r ^ a, 10, 8) || split(r ^ a, 9, 9)) found = true;
    };
    generate<10, 10>(0, r, 0, 0, 0, visit);
    return count;
}
void controls() {
    // Five tens from A. Trim one or two points for the mixed profiles.
    Board a[] = {0, 0, 0, 0, 0};
    int rows[5][10] = {{13, 17, 20, 22, 30, 36, 54, 69, 80, 81},
                       {2, 4, 19, 39, 40, 44, 52, 62, 68, 71},
                       {8, 12, 32, 34, 41, 47, 59, 64, 75, 78},
                       {10, 15, 24, 27, 35, 45, 51, 58, 73, 77},
                       {7, 25, 26, 29, 38, 49, 55, 63, 65, 70}};
    for (int i = 0; i < 5; i++)
        for (int x : rows[i]) a[i] |= bit(x - 1);
    Board b = a[0] | a[1] | a[2] | a[3] | a[4];
    assert(pop(b) == 50 && (uniform.cover<5, false>(b, price(b, false))));
    b ^= a[0] | bit(1);
    assert(pop(b) == 39 && (mixedIndex.cover<3, true>(b, price(b, true) - floor9)));
    bool f = false, g = false;
    five(b ^ a[2] ^ bit(3), f);
    five(b ^ a[2] ^ bit(9), g);
    assert(f && g);
    Board bad = (bit(50) - 1) << 16;
    assert((!uniform.cover<5, false>(bad, price(bad, false))));
    Board shortInterval = (bit(39) - 1) << 20;
    assert((!mixedIndex.cover<3, true>(shortInterval, price(shortInterval, true) - floor9)));
    bool impossible = false;
    five((bit(28) - 1) << 25, impossible);
    assert(!impossible);
    puts("Positive and negative controls passed.");
}
} // namespace

int main() {
    setbuf(stdout, nullptr);
    catalogue();
    controls();
    int n = int(big.size()), words = (n + 63) / 64;
    vector<vector<Word>> adj(n, vector<Word>(words));
    vector<int> a(n), b(n);
    long long pairs = 0, tri = 0, fours = 0, fives = 0, sixes = 0, passes = 0, h0 = 0, h1 = 0, h2 = 0,
              higher = 0;
    for (int i = 0; i < n; i++) {
        a[i] = price(big[i], false);
        b[i] = price(big[i], true);
        for (int j = i + 1; j < n; j++)
            if (!(big[i] & big[j])) {
                adj[i][j / 64] |= Word(1) << (j % 64);
                pairs++;
            }
    }
    int A = price(full, false), B = price(full, true);
#pragma omp parallel for schedule(dynamic, 4)                                                           \
    reduction(+ : tri, fours, fives, sixes, passes, h0, h1, h2, higher)
    for (int i = 0; i < n; i++) {
        vector<int> common, next;
        for (int j = i + 1; j < n; j++)
            if (!(big[i] & big[j])) {
                // Each index in common completes a triangle i < j < x.
                // A failed residual for three elevens never rules out using more.
                common.clear();
                for (int d = j / 64; d < words; d++)
                    for (Word w = adj[i][d] & adj[j][d]; w; w &= w - 1)
                        common.push_back(d * 64 + __builtin_ctzll(w));
                Board rem = full ^ big[i] ^ big[j];
                for (size_t k = 0; k < common.size(); k++) {
                    int x = common[k];
                    tri++;
                    int budget = A - a[i] - a[j] - a[x];
                    Board r = rem ^ big[x];
                    if (budget >= 5 * floor10) {
                        ++passes;
                        require(!uniform.cover<5, false>(r, budget), "completion after three elevens");
                    }
                    // Extend the triangle by each later neighbor of x.
                    next.clear();
                    for (size_t l = k + 1; l < common.size(); l++) {
                        int y = common[l];
                        if (big[x] & big[y]) continue;
                        ++fours;
                        require(!mixedIndex.cover<3, true>(r ^ big[y],
                                                           B - b[i] - b[j] - b[x] - b[y] - floor9),
                                "completion after four elevens");
                        next.push_back(y);
                    }
                    for (size_t l = 0; l < next.size(); l++)
                        for (size_t m = l + 1; m < next.size(); m++) {
                            if (big[next[l]] & big[next[m]]) continue;
                            ++fives;
                            Board z = r ^ big[next[l]] ^ big[next[m]];
                            bool found = false;
                            int cnt = five(z, found);
                            require(!found, "completion after five elevens");
                            if (cnt == 0)
                                h0++;
                            else if (cnt == 1)
                                h1++;
                            else if (cnt == 2)
                                h2++;
                            else
                                higher++;
                            for (size_t e = m + 1; e < next.size(); e++)
                                if ((big[next[e]] & z) == big[next[e]]) sixes++;
                        }
                }
            }
    }
    printf("Cliques of sizes 2 through 6: %lld %lld %lld %lld %lld.\n", pairs, tri, fours, fives, sixes);
    printf("Triples passing the initial price bound: %lld.\n", passes);
    printf("Five-cliques leaving 0,1,2,>2 ten-sets: %lld %lld %lld %lld.\n", h0, h1, h2, higher);
    assert(pairs == 9328232 && tri == 130576218 && fours == 15660345 && fives == 2142 && !sixes &&
           passes == 130084672);
    require(h0 == 2080 && h1 == 58 && h2 == 4 && !higher, "unexpected five-clique histogram");
    puts("VERIFIED SR(8) <= 83");
}
