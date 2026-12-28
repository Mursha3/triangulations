#pragma once

#include <algorithm>
#include <array>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <memory>
#include <mutex>
#include <thread>
#include <vector>
using namespace std;

using Vec = vector<double>;

const double UP = 1 + 4e-11;

double mu, X, Y, C;
vector<int> grid;
int Z;
vector<int> rays;
int R;
Vec star;
Vec valley, flat;

double seconds() {
    static auto start = chrono::steady_clock::now();
    return chrono::duration<double>(chrono::steady_clock::now() - start).count();
}

void parallel(int n, const function<void(int)>& f) {
    int threads = min<int>(n, max(1u, thread::hardware_concurrency()));
    if (threads < 2) {
        for (int i = 0; i < n; i++) f(i);
        return;
    }
    atomic<int> next(0);
    vector<thread> pool;
    for (int t = 0; t < threads; t++)
        pool.emplace_back([&] {
            for (int i; (i = next++) < n;) f(i);
        });
    for (auto& t : pool) t.join();
}

double dot(const double* a, const double* b, int n) {
    double s = 0;
    for (int i = 0; i < n; i++) s += a[i] * b[i];
    return s;
}

const double* row(const Vec& table, int k, int p) { return &table[((size_t)k * Z + p) * Z]; }

void make_grid(int N, double q) {
    for (int k = 1; k <= N; k += max(1, (int)(k * min(.04, q * pow(k / 100., .75)) + .5))) grid.push_back(k);
    Z = grid.size();

    for (int j = 0; j < Z;) {
        rays.push_back(j);
        int i = j + 1;
        while (i < Z && grid[i] <= grid[j] * 1.17) i++;
        if (i < Z && i > j + 1) i--;
        j = i;
    }
    if (rays.back() != Z - 1) rays.push_back(Z - 1);
    rays.push_back(Z);
    R = rays.size();

    double sum = 1, power = 1;
    for (int i = 1, j = 0; j < Z; i++) {
        power /= X - 1;
        sum += power;
        if (grid[j] == i) star.push_back(sum * UP), j++;
    }
}

void make_tables() {
    const int LANES = 8, M = grid.back();
    valley.assign((size_t)(Z + 1) * Z * Z, 0);
    flat = valley;
    parallel(Z / LANES + 1, [&](int block) {
        int first = block * LANES, lanes = min(LANES, Z + 1 - first);
        array<int, LANES> k;
        k.fill(1 << 29);
        for (int r = 0; r < lanes; r++)
            if (first + r < Z) k[r] = grid[first + r];

        vector<array<double, LANES>> G(M + 1);
        for (auto& g : G) g.fill(0);
        for (int a = 1, p = 0; a <= M; a++) {
            bool keep = p < Z && grid[p] == a;
            array<double, LANES> g;
            g.fill(0);
            for (int b = 1, q = 0; b <= M; b++) {
                for (int r = 0; r < LANES; r++) g[r] = min(a + b - 1, k[r]) + 1. + Y * (G[b][r] + g[r]);
                G[b] = g;
                if (!keep || grid[q] != b) continue;
                for (int r = 0; r < lanes; r++) {
                    size_t at = ((size_t)(first + r) * Z + p) * Z + q;
                    flat[at] = min(a + b, k[r]) + 1.;
                    valley[at] = (flat[at] + Y * g[r]) * UP;
                }
                if (q < Z - 1) q++;
            }
            if (keep) p++;
        }
    });
}

struct Pair {
    Vec a[2];
    Vec ray[2], inv[2];
    Vec valley[2], flat[2];
    double one[2], star[2];
    int edges;
};

void set_values(Pair& c) {
    for (int e = 0; e < 2; e++) {
        c.one[e] = c.star[e] = 0;
        for (size_t i = 0; i < c.a[e].size(); i++) {
            c.one[e] += c.a[e][i];
            c.star[e] += c.a[e][i] * star[i];
        }
        c.one[e] *= UP;
        c.star[e] *= UP;
    }
}

void set_rays(Pair& c) {
    set_values(c);
    for (int e = 0; e < 2; e++) {
        int n = c.a[e].size();
        Vec tail(Z + 1, 0);
        for (int i = n - 1; i >= 0; i--) tail[i] = tail[i + 1] + c.a[e][i];
        c.ray[e].assign(Z, 2 * tail[0]);
        for (int k = 1; k < Z; k++) c.ray[e][k] = c.ray[e][k - 1] + tail[k] * (grid[k] - grid[k - 1]);
        c.inv[e].resize(Z);
        for (int k = 0; k < Z; k++) c.inv[e][k] = UP / c.ray[e][k];
    }
}

void set_tables(Pair& c) {
    for (int e = 0; e < 2; e++) {
        int n = c.a[e].size();
        c.valley[e].resize((size_t)R * Z);
        c.flat[e].resize((size_t)R * Z);
        for (int r = 0; r < R; r++)
            for (int p = 0; p < Z; p++) {
                c.valley[e][(size_t)r * Z + p] = UP * dot(&c.a[e][0], row(valley, rays[r], p), n);
                c.flat[e][(size_t)r * Z + p] = UP * dot(&c.a[e][0], row(flat, rays[r], p), n);
            }
    }
}

Vec on_grid(Vec t, double cut) {
    double excess = 0, before = t[0] / 2, slope = (t[1] - t[0]) / (grid[1] - grid[0]);
    for (int j = 0; j + 1 < Z; j++) {
        int d = grid[j + 1] - grid[j];
        double after = j + 2 < Z ? max(0., (t[j + 2] - t[j + 1]) / (grid[j + 2] - grid[j + 1])) : 0;
        if (d > 1 && before > after) {
            double left = max(0., before - slope), right = max(0., slope - after);
            excess = max(excess, d * left * right / (before - after) / t[j]);
        }
        before = slope;
        slope = after;
    }
    t[Z - 1] = max(t[Z - 1], t[Z]);

    vector<pair<double, double>> hull = {{-1., 0.}};
    vector<int> at = {-1};
    auto slope_of = [](pair<double, double> p, pair<double, double> q) { return (q.second - p.second) / (q.first - p.first); };
    for (int j = 0; j < Z; j++) {
        pair<double, double> p(grid[j], t[j]);
        while (hull.size() > 1 && slope_of(hull[hull.size() - 2], hull.back()) <= slope_of(hull.back(), p)) {
            hull.pop_back();
            at.pop_back();
        }
        hull.push_back(p);
        at.push_back(j);
    }
    Vec a(Z, 0);
    for (size_t i = 1; i < hull.size(); i++) {
        double next = i + 1 < hull.size() ? slope_of(hull[i], hull[i + 1]) : 0;
        a[at[i]] = max(0., slope_of(hull[i - 1], hull[i]) - next);
    }

    double all = 0, moved = 0;
    for (double v : a) all += v;
    int n = Z - 1;
    for (; n > 1; n--) {
        double v = a[n] * (grid[n] + 1) / 2;
        if (moved + v > cut * all) break;
        moved += v;
    }
    a.resize(n + 1);
    a[0] += moved;
    for (double& v : a) v *= (1 + excess * 1.0001 + 2e-10) * UP;
    return a;
}

unique_ptr<Pair> join(const Pair& A, int flipA, const Pair& B, int flipB, double cut) {
    const Vec &a = A.a[flipA], &b = B.a[flipB], &c = A.a[1 - flipA], &d = B.a[1 - flipB];
    Vec upper(Z + 1, 0), lower(Z + 1, 0);
    for (int k = 0; k <= Z; k++) {
        for (size_t p = 0; p < a.size(); p++) upper[k] += a[p] * dot(&b[0], row(valley, k, p), b.size());
        for (size_t p = 0; p < c.size(); p++) lower[k] += c[p] * dot(&d[0], row(flat, k, p), d.size());
        upper[k] *= UP;
        lower[k] *= UP;
    }
    auto o = make_unique<Pair>();
    o->a[0] = on_grid(upper, cut);
    o->a[1] = on_grid(lower, cut);
    set_values(*o);
    double balance = sqrt(o->one[1] / o->one[0]);
    for (double& v : o->a[0]) v *= balance * UP;
    for (double& v : o->a[1]) v *= UP / balance;
    set_rays(*o);
    return o;
}

const int SAMPLES = 8;
int test_ray[SAMPLES];

struct Logs { float v[2][SAMPLES]; };

vector<Pair*> members;
vector<Logs> member_logs;
vector<vector<unique_ptr<Pair>>> by_edges;

double largest_ratio(const Vec& t, const Vec& inv) {
    double m = 0;
    for (int k = 0; k < Z; k++) m = max(m, t[k] * inv[k]);
    return m;
}

bool covers(const Pair& r, const Vec& u, const Vec& l) {
    return largest_ratio(u, r.inv[0]) * largest_ratio(l, r.inv[1]) <= 1 ||
           largest_ratio(u, r.inv[1]) * largest_ratio(l, r.inv[0]) <= 1;
}

bool may_cover(const Logs& r, const Logs& q, int flip) {
    float u = -1e9f, l = -1e9f;
    for (int i = 0; i < SAMPLES; i++) u = max(u, q.v[0][i] - r.v[flip][i]);
    for (int i = 0; i < SAMPLES; i++) l = max(l, q.v[1][i] - r.v[1 - flip][i]);
    return u + l <= 2e-6f;
}

Logs logs_of(const Vec& u, const Vec& l) {
    Logs q;
    for (int i = 0; i < SAMPLES; i++) {
        int k = min(rays[test_ray[i]], Z - 1);
        q.v[0][i] = log(u[k]);
        q.v[1][i] = log(l[k]);
    }
    return q;
}

bool covered(const Vec& u, const Vec& l, const Logs& q, size_t from) {
    for (size_t k = members.size(); k-- > from;)
        if ((may_cover(member_logs[k], q, 0) || may_cover(member_logs[k], q, 1)) && covers(*members[k], u, l)) return true;
    return false;
}

void add_member(Pair* r) {
    members.push_back(r);
    member_logs.push_back(logs_of(r->ray[0], r->ray[1]));
}

struct Sum {
    double value;
    int edges, a, b;
    int flipA, flipB;
};

vector<Sum> open_sums(int m, const vector<int>& sizes, long long& tried) {
    struct Job { int edges, b, flipB; };
    vector<Job> jobs;
    for (int e : sizes) {
        if (2 * e > m) break;
        for (int b = 0; b < (int)by_edges[m - e].size(); b++)
            for (int flip = 0; flip < 2; flip++) jobs.push_back({e, b, flip});
    }
    vector<Sum> open;
    mutex lock;
    const int BLOCK = 64;
    parallel((jobs.size() + BLOCK - 1) / BLOCK, [&](int block) {
        vector<Sum> found;
        long long n = 0;
        for (size_t j = block * BLOCK; j < min(jobs.size(), (size_t)(block + 1) * BLOCK); j++) {
            auto [e, b, flipB] = jobs[j];
            const Pair& B = *by_edges[m - e][b];
            int count = 2 * e == m ? b + 1 : by_edges[e].size();
            for (int a = 0; a < count; a++)
                for (int flipA = 0; flipA < 2; flipA++) {
                    const Pair& A = *by_edges[e][a];
                    double upper = dot(&A.a[flipA][0], &B.valley[flipB][0], A.a[flipA].size()) / 2 * UP;
                    double value = upper * A.one[1 - flipA] * B.one[1 - flipB];
                    if (value * C > 1) found.push_back({value, e, a, b, flipA, flipB});
                    n++;
                }
        }
        lock_guard<mutex> guard(lock);
        tried += n;
        open.insert(open.end(), found.begin(), found.end());
    });
    return open;
}

Vec between(const Vec& t) {
    Vec u(Z);
    u[0] = t[0];
    for (int g = 0; g + 2 < R; g++) {
        int a = rays[g], b = rays[g + 1];
        double left = g ? (t[g] - t[g - 1]) / (grid[a] - grid[rays[g - 1]]) : 1e300;
        double right = g + 3 < R ? max(0., (t[g + 2] - t[g + 1]) / (grid[rays[g + 2]] - grid[b])) : 0;
        auto from_left = [&](int j) { return j == a ? t[g] : t[g] + (grid[j] - grid[a]) * left; };
        auto from_right = [&](int j) { return t[g + 1] - (grid[b] - grid[j]) * right; };
        for (int j = a + 1; j <= b; j++) {
            if (grid[j] - grid[j - 1] == 1) u[j] = min(from_left(j), from_right(j));
            else u[j] = g && from_left(j - 1) <= from_right(j - 1) ? from_left(j) : from_right(j);
        }
    }
    u[Z - 1] = max(u[Z - 1], t[R - 1]);
    for (double& v : u) v *= UP;
    return u;
}

unique_ptr<Pair> new_pair(const Sum& s, int m, size_t from, double cut) {
    const Pair &A = *by_edges[s.edges][s.a], &B = *by_edges[m - s.edges][s.b];
    const Vec &a = A.a[s.flipA], &c = A.a[1 - s.flipA];
    Vec u(R), l(R);
    for (int r = 0; r < R; r++) {
        u[r] = dot(&a[0], &B.valley[s.flipB][(size_t)r * Z], a.size()) * UP;
        l[r] = dot(&c[0], &B.flat[1 - s.flipB][(size_t)r * Z], c.size()) * UP;
    }
    Logs q;
    for (int i = 0; i < SAMPLES; i++) {
        q.v[0][i] = log(u[test_ray[i]]);
        q.v[1][i] = log(l[test_ray[i]]);
    }
    if (covered(between(u), between(l), q, from)) return nullptr;

    auto o = join(A, s.flipA, B, s.flipB, cut);
    o->edges = m;
    if (covered(o->ray[0], o->ray[1], logs_of(o->ray[0], o->ray[1]), from)) return nullptr;
    return o;
}

void cover_sums(vector<Sum>& open, int m, double raise, vector<unique_ptr<Pair>>& added) {
    double cut = max(1e-12, .02 * raise);
    size_t from = 0;
    while (from < members.size() && members[from]->edges * 4 < m) from++;
    sort(open.begin(), open.end(), [](const Sum& p, const Sum& q) { return p.value > q.value; });

    size_t block = 1;
    for (size_t begin = 0; begin < open.size(); begin += block, block = min<size_t>(block * 4, 16384)) {
        size_t n = min(open.size() - begin, block), batch = block < 256 ? 4 : 64;
        vector<unique_ptr<Pair>> found(n);
        parallel((n + batch - 1) / batch, [&](int b) {
            for (size_t i = b * batch; i < min(n, (b + 1) * batch); i++) found[i] = new_pair(open[begin + i], m, from, cut);
        });
        size_t old = members.size();
        for (auto& o : found) {
            if (!o) continue;
            bool done = false;
            for (size_t k = old; k < members.size() && !done; k++) done = covers(*members[k], o->ray[0], o->ray[1]);
            if (done) continue;
            for (Vec& a : o->a)
                for (double& v : a) v *= exp(raise / 2) * UP;
            set_rays(*o);
            add_member(o.get());
            added.push_back(move(o));
        }
    }
}

void write_list(const char* name) {
    FILE* f = fopen(name, "w");
    fprintf(f, "%.17g %.17g %zu %d\n", mu, X, members.size(), Z);
    for (int k : grid) fprintf(f, "%d ", k);
    fprintf(f, "\n");
    for (Pair* r : members) {
        fprintf(f, "%d", r->edges);
        for (const Vec& a : r->a) {
            fprintf(f, " %zu", a.size());
            for (double v : a) fprintf(f, " %.17g", v);
        }
        fprintf(f, "\n");
    }
    fclose(f);
}

using Small_sets = function<void(int, double, vector<unique_ptr<Pair>>&)>;

int build_list(char** argv, int small, const Small_sets& cover_small_sets) {
    seconds();
    mu = atof(argv[1]);
    X = atof(argv[2]);
    double delta = atof(argv[3]), limit = atof(argv[6]);
    Y = 1 / X * (1 + 3e-16);
    C = (X - 1) / (X - 2) * (1 + 1e-11);
    make_grid(atoi(argv[4]), atof(argv[5]));
    make_tables();
    for (int i = 0; i < SAMPLES; i++) test_ray[i] = i == SAMPLES - 1 ? R - 1 : (int)(i * (R - 2) / 7. + .5);
    printf("mu %.6f, x %.6f, %d places up to %d [%.0f s]\n", mu, X, Z, grid.back(), seconds());

    by_edges.resize(2);
    auto edge = make_unique<Pair>();
    edge->edges = 1;
    edge->a[0] = edge->a[1] = {X / sqrt(mu) * (1 + 1e-15)};
    set_rays(*edge);
    set_tables(*edge);
    add_member(edge.get());
    by_edges[1].push_back(move(edge));

    vector<int> sizes = {1};
    long long tried = 0, not_settled = 0;
    double next_report = 0;
    for (int m = 2; m <= max(2 * sizes.back(), small); m++) {
        by_edges.resize(m + 1);
        vector<unique_ptr<Pair>> added;
        vector<Sum> open = open_sums(m, sizes, tried);
        not_settled += open.size();
        cover_sums(open, m, delta * m, added);
        if (m <= small) cover_small_sets(m, delta * m, added);

        for (auto& r : added)
            if (max(r->star[0] * r->one[1], r->one[0] * r->star[1]) > 1) {
                printf("FAILED: a member with %d edges is not good\n", m);
                return 1;
            }
        parallel(added.size(), [&](int i) { set_tables(*added[i]); });
        if (added.size()) sizes.push_back(m);
        by_edges[m] = move(added);

        if (seconds() > next_report) {
            printf("%d edges, %zu members [%.0f s]\n", m, members.size(), seconds());
            fflush(stdout);
            next_report = seconds() + 60;
        }
        if (seconds() > limit) {
            puts("out of time");
            return 1;
        }
    }
    write_list(argv[7]);
    printf("CLOSED: mu %.6f, %zu members, the longest with %d edges, %lld sums, %lld not settled [%.0f s]\n",
           mu, members.size(), sizes.back(), tried, not_settled, seconds());
    return 0;
}
