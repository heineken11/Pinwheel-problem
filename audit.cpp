// Independent exact audit of pinwheel scheduling covers.
// Build: g++ -O3 -std=c++17 audit.cpp -o audit
// Run: ./audit covers
//   or ./audit covers n6 n7 n8 n9 small middle large marker
#include <algorithm>
#include <array>
#include <cstdint>
#include <ctime>
#include <fstream>
#include <iostream>
#include <map>
#include <stdexcept>
#include <string>
#include <vector>
using namespace std;

namespace {
void require(bool cond, const string& msg) {
    if (!cond) throw runtime_error(msg);
}
struct End {
    int a, b;
    bool closed;
};
constexpr int scale = 1 << 26;
constexpr int limit = 2048;
// An endpoint represents [0,a/b] if closed, [0,a/b) otherwise. Distinct
// fractions with denominators <=4096 differ by at least 1/4096^2, so the
// integer key preserves the exact order. The low bit breaks ties by inclusion.
int code(End x) {
    return 2 * int(int64_t(x.a)*scale / x.b) + x.closed;
}

// Compute the best endpoint by successively correcting a failing window,
// independently of any formulas involving distances between occurrences.
End capacity(const string& w, char c) {
    const int p = int(w.size()), visits = count(w.begin(),w.end(),c);
    require(visits > 0, "missing letter");
    End u{visits,p,true};
    for (;;) {
        // A window of length t and count v has score t*a-v*b.
        // Find the maximum over cyclic windows by scanning twice, dropping
        // a nonpositive prefix. The mean is nonpositive, so t never exceeds p.
        int score = 0, t = 0, v = 0, best = 0, length = 0, hits = 0;
        for (int pass=0; pass<2; ++pass) for (char z: w) {
            ++t;
            v += (c==z);
            score += u.a - (c==z ? u.b : 0);
            if (score <= 0) score = t = v = 0;
            if (score > best) {
                best = score;
                length = t;
                hits = v;
            }
        }
        // Feasibility at rate r is exactly tr-v < 1 for every window.
        // If r is an excluded endpoint it suffices to have tr-v <= 1.
        if (best < u.b || (best == u.b && !u.closed)) return u;
        require(length >= 1 && length <= p, "invalid witness length");
        End next{hits+1, length, false};
        require(code(next) < code(u), "nondecreasing cap");
        u = next;
    }
}

using Row = array<int,9>;
struct Audit {
    string name;
    int n = 10, dim = 9;
    End budget{13,15,true}, lower{0,1,true}, last{1,5,true};
    map<int,End> exact;
    vector<Row> boxes;
    uint64_t words = 0, nodes = 0;
    clock_t start = clock();
    Audit(string tag) : name(tag) {
        if (tag.size()==2 && tag[0]=='n' && tag[1]>='6' && tag[1]<='9')
            n = dim = tag[1]-'0';
        else if (tag=="small") { budget.closed=false; last={1,30,true}; }
        else if (tag=="middle") {
            budget.closed=false; lower={1,30,true}; last={1,16,true};
        } else if (tag=="large") {
            lower={1,16,true}; budget={43,50,true};
        } else if (tag=="marker") {
            lower={1,16,true}; budget={133,150,false};
        } else throw runtime_error("unrecognized domain: "+tag);
        exact[code(lower)] = lower;
    }

    void emit(array<End,10> point) {
        sort(point.begin(),point.begin()+n,[](End x,End y){return code(x)>code(y);});
        if (name=="marker") {
            // The marker is strictly smaller than all 9 variable rates.
            if (code(point[9]) < code({17,600,true})) return;
        } else if (n==10) {
            // The final two requested rates are equal.
            point[8]=point[9];
        }
        if (code(point[dim-1]) <= code(lower)) return;
        Row row{};
        for (int i=0; i<dim; ++i) {
            int k=code(point[i]);
            row[i]=k;
            exact[k]=point[i];
        }
        boxes.push_back(row);
    }
    void load(const string& dir) {
        ifstream file(dir+"/"+name+".txt");
        require(bool(file),"cannot read "+name);
        string w;
        while (file>>w) {
            ++words;
            require(w.size()<=limit,"word too long");
            const int letters = *max_element(w.begin(),w.end())-'a'+1;
            require(*min_element(w.begin(),w.end())=='a' &&
                    (letters==n || (n==10 && letters==9)), "bad alphabet");
            array<End,10> p{};
            for (int i=0; i<letters; ++i) p[i]=capacity(w,char('a'+i));
            auto base=boxes.size();
            if (letters==n) emit(p);
            else for (int i=0; i<9; ++i) {
                auto split=p;
                split[i].b*=2;
                split[9]=split[i];
                emit(split);
            }
            // Remove redundant splits of one word. Here the last
            // coordinate need only be compared up to its domain ceiling.
            for (size_t j=base; j<boxes.size(); ) {
                Row t=boxes[j];
                t[dim-1]=min(t[dim-1],code(last));
                bool redundant=false;
                for (size_t k=base; k<boxes.size() && !redundant; ++k)
                    if (k!=j) {
                        redundant=true;
                        for (int i=0; i<dim; ++i)
                            if (boxes[k][i]<t[i]) { redundant=false; break; }
                    }
                if (redundant) {
                    boxes[j]=boxes.back(); boxes.pop_back();
                } else ++j;
            }
        }
        require(file.eof() && !file.bad() && words>0,"invalid file");
        sort(boxes.begin(),boxes.end());
        boxes.erase(unique(boxes.begin(),boxes.end()),boxes.end());
    }
    // A lower endpoint is the last constraint a rate must FAIL, so a
    // closed endpoint means a strict lower bound. Products fit 128 bits:
    // nine denominators <= 4096, and a budget denominator <=150.
    bool affordable(const Row& lo) const {
        __int128 val=0, den=1;
        bool strict=!budget.closed;
        for (int i=0; i<dim; ++i) {
            End z=exact.at(lo[i]);
            strict |= z.closed;
            val=val*z.b+den*z.a;
            den*=z.b;
        }
        __int128 diff = val*budget.b-den*budget.a;
        return diff<0 || (!diff && !strict);
    }

    // In the middle domain, the retained-task argument applies when
    // sum f(x_i) > 129/50, where f(x) = 3x - max(0,1/16-x).
    // For exact comparison form 16 times the sum over a common denominator.
    bool marker(const Row& lo) const {
        __int128 val=0, den=1;
        for (int i=0; i<dim; ++i) {
            End z=exact.at(lo[i]);
            val=val*z.b+den*(48*z.a-max(0,z.b-16*z.a));
            den*=z.b;
        }
        return 50*val>16*129*den;
    }

    // Round lower costs down, remaining budget up. Tighten by imagining
    // raising coordinate i and, as required by the sorted order, lifting
    // all smaller lower bounds before i. This may leave excess volume.
    bool bound(const Row& lo, Row& hi) const {
        int left=int((int64_t(budget.a)*scale+budget.b-1)/budget.b);
        for (int i=0; i<dim; ++i) left -= lo[i]/2;
        if (left<0 || (left<=dim+1 && !affordable(lo))) return false;
        if (name=="middle") {
            int extra=int((129LL*scale+49)/50);
            for (int i=0; i<dim; ++i) {
                int x=lo[i]/2;
                extra-=3*x-max(0,scale/16-x);
            }
            if (extra<0 || (extra<=37 && marker(lo))) return false;
            // Each coordinate raised by d increases f by at least 3d.
            left=min(left,(extra+2)/3);
        }
        for (int i=0; i<dim; ++i) {
            int k=i, pool=left+lo[i]/2;
            while (k>0 && pool > (i-k+1)*(lo[k-1]/2)) pool+=lo[--k]/2;
            int ceiling=(pool+i-k)/(i-k+1);
            // Any actual endpoint with code >= 2*ceiling+1 accepts
            // ceiling/scale, including equality.
            hi[i]=min(hi[i],2*ceiling+1);
            if (i) hi[i]=min(hi[i],hi[i-1]);
            if (hi[i]<=lo[i]) return false;
        }
        return true;
    }

    // A stream lists all boxes accepting a point above the lower
    // endpoints. Every right child appends a filter. The left child
    // retains the parent's lower endpoints, so it reuses its stream.
    struct Filter {
        Filter* prev=nullptr;
        int axis=0, cut=0;
        size_t used=0;
        vector<const Row*> values;
        void fetch(size_t target) {
            if (!prev) return;
            while (values.size()<target) {
                if (used==prev->values.size()) {
                    prev->fetch(used+24);
                    if (used==prev->values.size()) return;
                }
                const Row* p=prev->values[used++];
                if ((*p)[axis]>cut) values.push_back(p);
            }
        }
    };
    // If any point escapes the downwards closed cover, increasing its
    // coordinates preserves escape. Move monotonically toward the domain
    // ceiling (1/5,...,1/5,last). Before reaching it one hits the budget
    // boundary or, for middle, the marker boundary. This works by limits
    // also for a strict budget. Hence some uncovered cell would approach
    // at least one of those boundaries. Round all upper costs upwards.
    bool interior(const Row& hi) const {
        int total=0, penalty=0;
        for (int i=0; i<dim; ++i) {
            int u=hi[i]/2+1;
            total+=u;
            penalty+=max(0,scale/16-u);
        }
        return int64_t(total)*budget.b<int64_t(scale)*budget.a &&
            (name!="middle" || 50LL*(3*total-penalty)<129LL*scale);
    }
    void visit(Row lo, Row hi, Filter& stream) {
        if (!bound(lo,hi)) return;
        if (interior(hi)) return;
        stream.fetch(48);
        auto const& rows=stream.values;
        const size_t size=min<size_t>(rows.size(),48);
        for (;;) {
            ++nodes;
            // Score only decides how to split. Zero means the candidate
            // accepts every rate in the current intervals. Every other
            // node with candidates is split into two strictly smaller ones.
            int best=INT32_MAX;
            Row weight{};
            for (int i=0; i<dim; ++i)
                weight[i]=(1<<25)/(hi[i]-lo[i]);
            size_t which=0;
            // Use an initial sample to pick a cut.
            // Every candidate remains available for both child searches.
            for (size_t j=0; j<size; ++j) {
                int cost=0;
                for (int i=0; i<9; ++i) {
                    const int miss=hi[i]-(*rows[j])[i];
                    cost += (miss>0) ? (scale/8)+miss*weight[i] : 0;
                }
                if (!cost) return;
                if (cost < best) {best=cost; which=j;}
            }
            int axis=-1, cut=0, narrow=INT32_MAX;
            if (size) for (int i=0; i<dim; ++i) {
                int gap=(hi[i]-(*rows[which])[i]);
                if (gap>0) gap*=weight[i];
                if (gap>0 && gap<narrow) {
                    narrow=gap; axis=i; cut=(*rows[which])[i];
                }
            }
            if (axis<0) {
                if (!affordable(lo) || (name=="middle" && marker(lo))) return;
                for (int i=0; i<dim; ++i) {
                    End u=exact.at(lo[i]);
                    cerr << (u.closed?">":">=")<<u.a<<"/"<<u.b<<" ";
                }
                cerr<<endl;
                throw runtime_error("uncovered corner: "+name);
            }
            // Right half: failure at this endpoint also forces earlier
            // coordinates above it. A sorted box can meet this half iff
            // it accepts something beyond cut on the chosen coordinate.
            if (!(lo[axis]<cut && cut<hi[axis]))
                throw runtime_error("invalid binary partition");
            Row right=lo;
            for (int i=0; i<=axis; ++i) right[i]=max(right[i],cut);
            Filter child;
            child.prev=&stream;
            child.axis=axis;
            child.cut=cut;
            visit(right,hi,child);
            // Left half: this and all later coordinates meet the cut.
            for (int i=axis; i<dim; ++i) hi[i]=min(hi[i],cut);
            if (interior(hi)) return;
        }
    }
    double seconds()const {return double(clock()-start)/CLOCKS_PER_SEC;}
    void run(const string& dir) {
        load(dir);
        Row lo{},hi{};
        lo.fill(code(lower)); fill_n(hi.begin(),dim,code({1,5,true})); hi[dim-1]=code(last);
        // The order influences speed only. Prefer large total capacity.
        struct Entry {int sum; const Row* row;};
        vector<Entry> index;
        for (auto const& x:boxes) {
            int sum=0;
            for (int i=0; i<dim; ++i) sum+=min(x[i],hi[i]);
            index.push_back({sum,&x});
        }
        sort(index.begin(),index.end(),[](auto p,auto q){
            return p.sum>q.sum || (p.sum==q.sum && *p.row<*q.row);
        });
        Filter root;
        for (auto x:index) root.values.push_back(x.row);
        if (name!="middle") visit(lo,hi,root);
        else {
            // Three disjoint regions, split on the final and first rates.
            int b=code({1,22,true}), a=code({3,20,true});
            exact[b]={1,22,true}; exact[a]={3,20,true};
            Row cap=hi;
            cap[8]=b;
            Filter high, higher;
            high.prev=&root; high.axis=8; high.cut=b;
            higher.prev=&high; higher.axis=0; higher.cut=a;
            Row floor=lo; floor.fill(b);
            Row first=hi; first[0]=a;
            for (int i=1;i<dim;++i) first[i]=min(first[i],a);
            visit(floor,first,high);
            floor[0]=a;
            visit(floor,hi,higher);
            visit(lo,cap,root);
        }
        cout<<"PASS "<<name<<"  words "<<words<<"  boxes "<<boxes.size()
            <<"  nodes "<<nodes<<"  CPU seconds "<<seconds()<<endl;
    }
};
}
int main(int argc,char** argv) {
    try {
        require(argc>=2,"usage: audit DIRECTORY [domain ...]");
        if (argc>2) for (int i=2;i<argc;++i) Audit(argv[i]).run(argv[1]);
        else for (auto s:{"n6","n7","n8","n9","small","middle","large","marker"})
            Audit(s).run(argv[1]);
    } catch (const exception& e) {
        cerr<<"FAIL "<<e.what()<<endl; return 1;
    }
}
