// Validate one cover for real-period pinwheel scheduling.
// Compile with g++ -O3 -std=c++17 check_rates.cpp -o check_rates
// Usage: ./check_rates marker covers/marker.txt (and likewise for the other seven).
// No floating point arithmetic, external libraries or search code.
#include <algorithm>
#include <array>
#include <cstdint>
#include <fstream>
#include <iostream>
#include <numeric>
#include <set>
#include <stdexcept>
#include <string>
#include <vector>

using namespace std;
using Long = __int128_t;
constexpr int MAX_N = 10, MAX_LEN = 2048;
int N, D;   // task count, number of independent sorted coordinates

// An open upper bound sorts just before a closed bound at the same value.
struct Bound {
    int a, b;
    bool closed;
    bool operator<(const Bound &q) const {
        int diff = a*q.b - q.a*b;
        return diff ? diff < 0 : closed < q.closed;
    }
};
// On a ten-task job, the first nine coordinates are independent. In
// small, middle and large, the second smallest rate is duplicated.
// In marker, the tenth coordinate has the fixed rate 17/600.
string region;
Bound cutoff{0,1,true}, top{1,5,true};
int num = 13, den = 15;
bool strict_limit = false;
void configure(const string &key) {
    region = key;
    N = 10;
    D = 9;
    if (key == "n6" || key == "n7" || key == "n8" || key == "n9") {
        N = D = key[1] - '0';
    } else if (key == "small") {
        top = {1,30,true};
        strict_limit = true;
    } else if (key == "middle") {
        cutoff = {1,30,true};
        top = {1,16,true};
        strict_limit = true;
    } else if (key == "large") {
        cutoff = {1,16,true};
        num = 43;
        den = 50;
    } else if (key == "marker") {
        cutoff = {1,16,true};
        num = 133;
        den = 150;
        strict_limit = true;
    } else throw runtime_error("unrecognized region");
}

using Raw = array<Bound, MAX_N>;
using Pt = array<int, MAX_N>;
vector<Bound> levels;
vector<Pt> boxes;
vector<int> lengths, lower, upper;
constexpr long long unit = 1000000000;
int bottom, last_limit;
long long visits = 0, words = 0;

bool descending(Bound x, Bound y) { return y < x; }

// Find the exact endpoint for each task via circular occurrence distances.
Raw capacity(const string &word, int n) {
    if (word.size() < size_t(n) || word.size() > MAX_LEN)
        throw runtime_error("invalid word length");
    int p = int(word.size());
    vector<vector<int>> idx(n);
    for (int j = 0; j < p; ++j) {
        int i = word[j] - 'a';
        if (i < 0 || i >= n) throw runtime_error("bad symbol");
        idx[i].push_back(j);
    }
    Raw ans{};
    for (int i = 0; i < n; ++i) {
        auto &t = idx[i];
        int m = int(t.size());
        if (!m) throw runtime_error("missing symbol");
        Bound u{m, p, true};
        for (int j = 0; j < m; ++j) t.push_back(t[j] + p);
        for (int k = 1; k <= m; ++k) {
            int h = 0;
            for (int j = 0; j < m; ++j) h = max(h, t[j+k] - t[j] - 1);
            if (h) u = min(u, Bound{k, h, false});
        }
        // Second test of the claimed endpoint. The largest deficit over
        // suffixes satisfies this recurrence. Two periods include every
        // cyclic window of length at most p. Longer windows reduce to
        // these because a whole period cannot increase the deficit.
        if (p*u.a > m*u.b) throw runtime_error("invalid mean");
        int deficit = 0;
        for (int j = 0; j < 2*p; ++j) {
            deficit = max(0, deficit + u.a - (word[j%p]-'a' == i ? u.b : 0));
            if (deficit > u.b || (deficit == u.b && u.closed))
                throw runtime_error("failed two-period shortfall check");
        }
        ans[i] = u;
    }
    sort(ans.begin(), ans.begin()+n, descending);
    return ans;
}

void load(const string &name) {
    ifstream f(name);
    if (!f) throw runtime_error("missing certificate file");
    vector<Raw> raw;
    set<Bound> distinct{{1,5,true}, cutoff, top};
    string w;
    auto add = [&](Raw a) {
        sort(a.begin(), a.begin()+N, descending);
        if (region == "marker") {
            if (a[9] < Bound{17,600,true}) return;
        } else if (N == 10) {
            // Both smallest requests have to fit the smaller endpoint.
            a[8] = min(top, a[9]);
        }
        if (!(cutoff < a[D-1])) return;
        for (int j = 0; j < D; ++j) {
            a[j] = min(a[j], Bound{1,5,true});
            distinct.insert(a[j]);
        }
        raw.push_back(a);
        lengths.push_back(int(w.size()));
    };
    while (f >> w) {
        ++words;
        if (N == 10 && w.find('j') == string::npos) {
            // Alternation splits a letter of the nine-task word into two.
            // Halve before applying the 1/5 cap. Equal endpoints give duplicates.
            Raw ref = capacity(w, 9);
            for (int j = 0; j < 9; ++j) {
                if (j > 0 && !(ref[j] < ref[j-1])) continue;
                Raw x = ref;
                x[j].b *= 2;
                x[9] = x[j];
                add(x);
            }
        } else add(capacity(w, N));
    }
    if (!f.eof() || f.bad() || raw.empty()) throw runtime_error("invalid input");
    levels.assign(distinct.begin(), distinct.end());
    if (levels.size() > 1000000 || raw.size() > 10000000)
        throw runtime_error("file too large");
    auto rank = [](Bound t) {
        return int(lower_bound(levels.begin(), levels.end(), t) - levels.begin());
    };
    for (auto v : levels) {
        lower.push_back(unit*v.a/v.b);
        upper.push_back((unit*v.a+v.b-1)/v.b);
    }
    bottom = rank(cutoff) + 1;
    last_limit = rank(top);
    for (auto const &a : raw) {
        Pt v{};
        for (int j = 0; j < D; ++j) v[j] = rank(a[j]);
        boxes.push_back(v);
    }
}

// Rank r is the first accepting endpoint. A closed previous endpoint means
// the rate must be strictly larger, an open one permits equality there.
Bound low(int r) { return levels.at(r-1); }
bool feasible(const Pt &l) {
    // At most nine factors <=4096, so products fit in signed 128 bits.
    Long a = 0, b = 1;
    bool strict = false;
    for (int i = 0; i < D; ++i) {
        auto t = low(l[i]);
        strict |= t.closed;
        a = a*t.b + b*t.a;
        b *= t.b;
    }
    return den*a < num*b || (den*a == num*b && !strict && !strict_limit);
}

bool tighten(const Pt &l, Pt &h) {
    // The sum of x_j,...,x_i is at least (i+1-j) x_i. Round all other
    // rates down, the total budget and each derived upper bound up.

    long long slack = (unit*num + den-1)/den;
    array<long long,9> floor_l{};
    for (int i = 0; i < 9; ++i) {
        auto t = low(l[i]);
        floor_l[i] = unit*t.a/t.b;
        slack -= floor_l[i];
    }
    for (int i = 0; i < 9; ++i) {
        long long budget = slack, hi = unit/5;
        for (int j = i; j >= 0; --j) {
            budget += floor_l[j];
            hi = min(hi, (budget+i-j)/(i-j+1));
            if (!j || hi < floor_l[j-1]) break;
        }
        if (i > 0) h[i] = min(h[i], h[i-1]);
        // Binary search for the first endpoint accepting hi / unit.
        // Clipping the search range to the old bounds is conservative.
        int first = l[i], last = h[i];
        while (first < last) {
            int mid = (first+last)/2;
            auto t = levels[mid];
            long long gap = unit*t.a - hi*t.b;
            if (gap > 0 || (gap == 0 && t.closed)) last = mid;
            else first = mid+1;
        }
        h[i] = last;
        if (h[i] < l[i]) return false;
    }
    return true;
}

void check(const Pt &l, Pt h, const vector<int> &candidates, int changed = 0) {
    ++visits;

    if (!feasible(l) || (N == 10 && !tighten(l,h))) return;
    vector<int> possible;
    int best = -1, score = 1000000000;
    for (int id : candidates) {
        const auto &v = boxes[id];
        // The parent filtered every other lower bound. If coordinate
        // changed passes, all earlier ones now raised pass by sortedness.
        if (v[changed] < l[changed]) continue;
        possible.push_back(id);
        if (possible.size() > 25) continue;
        int cost = 0;
        for (int i = 0; i < D; ++i) {
            // The score affects only the choice of the next valid box.
            if (v[i] < h[i]) cost += 200 + 1000*(h[i]-v[i])/(h[i]-l[i]);
        }
        if (!cost) return;  // the entire node is covered
        if (cost < score) { best = id; score = cost; }
    }
    if (best < 0) {
        cerr << "Uncovered lower bounds ";
        for (int i = 0; i < D; ++i) {
            Bound q = low(l[i]);
            cerr << (q.closed ? ">" : ">=") << q.a << "/" << q.b << " ";
        }
        cerr << endl;
        throw runtime_error("incomplete cover");
    }
    // Partition the complement of the selected box by the first failure.
    // Rates are nonincreasing. Failing i forces all earlier rates high.
    const auto &v = boxes[best];
    for (int z = 0; z < D; ++z) {
        int i = z;
        if (v[i] >= h[i]) continue;
        Pt child = l;
        for (int j = 0; j <= i; ++j) child[j] = max(child[j], v[i]+1);
        check(child, h, possible, i);
        // Later children must satisfy the current coordinate limit.
        for (int j = i; j < D; ++j) h[j] = min(h[j], v[i]);
    }
}

// The middle region has an additional monotone budget. Use streamed
// candidate lists to avoid copying large lists into each child.
struct Pool {
    Pool *parent;
    int changed, limit, cursor = 0;
    vector<int> data;
    bool more(int target) {
        if (!parent) return false;
        int n = int(data.size());
        while (int(data.size()) < target) {
            if (cursor >= int(parent->data.size()) && !parent->more(cursor+48)) break;
            while (cursor < int(parent->data.size()) && int(data.size()) < target) {
                int id = parent->data[cursor++];
                if (boxes[id][changed] >= limit) data.push_back(id);
            }
        }
        return int(data.size()) > n;
    }
};

// F(t) = 3t - max(0, 1/16 - t), in fixed-point units.
long long F(long long x) { return 3*x - max(0LL, unit/16-x); }
constexpr long long FLIMIT = 129*unit/50;

void check_middle(Pt l, Pt h, Pool *parent, int changed) {
    ++visits;
    long long budget = (13*unit+14)/15, credit = FLIMIT;
    Pt low_x{}, high_x{};
    for (int i = 0; i < 9; ++i) {
        low_x[i] = lower[l[i]-1];
        budget -= low_x[i];
        credit -= F(low_x[i]);
    }
    if (credit < 0 || budget < 0 || (budget <= 10 && !feasible(l))) return;
    for (int i = 0; i < 9; ++i) {
        if (i) h[i] = min(h[i], h[i-1]);
        long long a = budget, b = credit, hi = upper[h[i]];
        for (int j = i; j >= 0; --j) {
            a += low_x[j];
            b += F(low_x[j]);
            int k = i-j+1;
            hi = min(hi, (a+k-1)/k);
            long long y = (b+k-1)/k;
            // Invert F after averaging over coordinates j through i.
            hi = min(hi, y < 3*unit/16 ? (y+unit/16+3)/4 : (y+2)/3);
            if (!j || hi < low_x[j-1]) break;
        }
        int first = l[i], last = h[i];
        while (first < last) {
            int mid = (first+last)/2;
            auto t = levels[mid];
            long long gap = unit*t.a - hi*t.b;
            if (gap > 0 || (gap == 0 && t.closed)) last = mid;
            else first = mid+1;
        }
        h[i] = last;
        if (hi < low_x[i] || h[i] < l[i]) return;
        high_x[i] = int(hi);
    }
    int best = -1, score = 1000000000, seen = 0, cursor = 0;
    Pool node{parent,changed,l[changed],0,{}};
    constexpr int sample = 16;
    do {
        while (cursor < int(node.data.size())) {
            int id = node.data[cursor++];
            const auto &v = boxes[id];
            int cost = 0;
            for (int i = 0; i < 9; ++i) {
                if (v[i] < h[i]) {
                    int d = max(0, high_x[i]-upper[v[i]]);
                    cost += 5000 + int(1024LL*d/(1+high_x[i]-low_x[i]));
                }
            }
            if (!cost) return;

            if (cost < score) { best = id; score = cost; }
            if (++seen == sample) break;
        }
    } while (seen < sample && node.more(cursor+sample));
    if (best < 0) {
        for (int i = 0; i < 9; ++i) {
            auto t = low(l[i]);
            cerr << t.a << "/" << t.b << (t.closed ? "+ " : " ");
        }
        cerr << endl;
        throw runtime_error("uncovered middle corner");
    }
    const auto &v = boxes[best];
    for (int i = 0; i < 9; ++i) {
        if (v[i] >= h[i]) continue;
        Pt child = l;
        for (int j = 0; j <= i; ++j) child[j] = max(child[j], v[i]+1);
        check_middle(child,h,&node,i);
        for (int j = i; j < 9; ++j) h[j] = min(h[j],v[i]);
    }
}

void middle(Pt l, Pt h, vector<int> &ids) {
    // Heuristic ranking only. The proof uses the actual endpoint ranks.
    vector<int> scores;
    for (int id : ids) {
        auto &v = boxes[id];
        int s = -min(150,lengths[id])*325000;
        for (int i = 0; i < 9; ++i) s += upper[v[i]];
        s += 15000000*((v[0]==h[0])+(v[8]==h[8]));
        scores.push_back(s);
    }
    sort(ids.begin(),ids.end(),[&](int a, int b) {
        return scores[a]!=scores[b] ? scores[a]>scores[b] : boxes[a]<boxes[b];
    });
    Pool root{};
    root.data.swap(ids);
    check_middle(l,h,&root,0);
}

int main(int argc, char **argv) {
    try {
        if (argc != 3) throw runtime_error("usage: check_rates region file");
        configure(argv[1]);
        load(argv[2]);
        vector<int> ids(boxes.size());
        iota(ids.begin(), ids.end(), 0);
        Pt l{}, h{};
        l.fill(bottom);
        h.fill(int(levels.size())-1);
        h[D-1] = last_limit;
        if (region == "middle") middle(l, h, ids);
        else check(l,h,ids);
        cout << "PASS  " << region << "  words=" << words << "  boxes=" << boxes.size()
             << "  nodes=" << visits << endl;
        return 0;
    } catch (const exception &e) {
        cerr << "FAIL  " << e.what() << endl;
        return 1;
    }
}
