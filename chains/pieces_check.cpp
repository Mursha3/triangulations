#include <algorithm>
#include <array>
#include <atomic>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <functional>
#include <mutex>
#include <thread>
#include <vector>
using namespace std;

const int MAX = 8;
const double UP = 1 + 1e-9;

using Row = array<long long, MAX>;
using Square = array<array<double, MAX>, MAX>;

struct Member { double ray[2][MAX]; };

struct Set {
    int n;
    bool below[MAX][MAX][MAX];
};

struct Step { int first, last, change; };

double mu, x, c;
vector<Member> members;

bool read_list(const char* name) {
    FILE* f = fopen(name, "r");
    int count, places;
    if (!f || fscanf(f, "%lf %lf %d %d", &mu, &x, &count, &places) != 4) return false;
    vector<int> grid(places);
    for (int& k : grid)
        if (fscanf(f, "%d", &k) != 1) return false;
    members.assign(count, Member{});
    for (Member& r : members) {
        int edges, n;
        if (fscanf(f, "%d", &edges) != 1) return false;
        for (auto& ray : r.ray) {
            if (fscanf(f, "%d", &n) != 1) return false;
            for (int i = 0; i < n; i++) {
                double value;
                if (fscanf(f, "%lf", &value) != 1) return false;
                for (int k = 1; k < MAX; k++) ray[k] += value * (min(grid[i], k) + 1);
            }
        }
    }
    fclose(f);
    return true;
}

vector<int> corners(int n, int path) {
    vector<int> v = {0};
    for (int i = 1; i < n - 1; i++)
        if (path >> (i - 1) & 1) v.push_back(i);
    v.push_back(n - 1);
    return v;
}

bool others_on_side(const Set& s, const vector<int>& v, bool below) {
    for (size_t i = 0; i + 1 < v.size(); i++)
        for (int d = v[i] + 1; d < v[i + 1]; d++)
            if (s.below[v[i]][d][v[i + 1]] != below) return false;
    return true;
}

bool empty_triangle(const Set& s, int a, int b, int c) {
    bool side = s.below[a][b][c];
    for (int d = a + 1; d < c; d++) {
        if (d == b || s.below[a][d][c] != side) continue;
        if ((d < b ? s.below[a][d][b] : s.below[b][d][c]) != side) return false;
    }
    return true;
}

struct Counter {
    const Set& s;
    Row memo[1 << (MAX - 2)];
    bool known[1 << (MAX - 2)] = {};

    explicit Counter(const Set& set) : s(set) {}

    const Row& above(int path) {
        if (known[path]) return memo[path];
        vector<int> v = corners(s.n, path);
        vector<Step> steps;
        for (int i = 0; i + 1 < (int)v.size(); i++) {
            int a = v[i], b = v[i + 1];
            for (int d = a + 1; d < b; d++)
                if (!s.below[a][d][b] && empty_triangle(s, a, d, b)) steps.push_back({i, i, 1 << (d - 1)});
            if (i + 2 < (int)v.size() && s.below[a][b][v[i + 2]] && empty_triangle(s, a, b, v[i + 2]))
                steps.push_back({i, i + 1, 1 << (b - 1)});
        }
        Row sum{};
        if (others_on_side(s, v, true)) sum[v.size() - 1] = 1;
        add_steps(steps, 0, 0, path, 1, sum);
        known[path] = true;
        return memo[path] = sum;
    }

    void add_steps(const vector<Step>& steps, size_t from, int free, int path, int sign, Row& sum) {
        for (size_t i = from; i < steps.size(); i++) {
            if (steps[i].first < free) continue;
            int next = path ^ steps[i].change;
            const Row& row = above(next);
            for (int u = 1; u < s.n; u++) sum[u] += sign * row[u];
            add_steps(steps, i + 1, steps[i].last + 1, next, -sign, sum);
        }
    }
};

double quotient(const Set& s) {
    int m = s.n - 1;
    Counter counter(s);
    Square t{};
    for (int path = 0; path < 1 << (s.n - 2); path++) {
        vector<int> v = corners(s.n, path);
        if (!others_on_side(s, v, false)) continue;
        const Row& row = counter.above(path);
        for (int u = 1; u <= m; u++) t[u][v.size() - 1] += row[u];
    }
    double value = 0;
    for (int u = 1; u <= m; u++)
        for (int l = 1; l <= m; l++) {
            t[u][l] *= pow(mu, -m) * pow(x, u + l) * UP;
            value += t[u][l];
        }
    if (value * c <= 1) return 0;

    Square ray{};
    for (int k = 1; k <= m; k++)
        for (int j = 1; j <= m; j++)
            for (int u = 1; u <= m; u++)
                for (int l = 1; l <= m; l++) ray[k][j] += t[u][l] * (min(u, k) + 1) * (min(l, j) + 1);

    double best = 1e9;
    for (const Member& r : members)
        for (int flip = 0; flip < 2; flip++) {
            double q = 0;
            for (int k = 1; k <= m && q < best; k++)
                for (int j = 1; j <= m; j++) q = max(q, ray[k][j] / (r.ray[flip][k] * r.ray[1 - flip][j]));
            best = min(best, q);
            if (best < .9) return best;
        }
    return best;
}

bool allowed(const Set& s, int a, int b, int c) {
    for (int d = 0; d < a; d++) {
        bool p = s.below[d][a][b], q = s.below[d][a][c], r = s.below[d][b][c], t = s.below[a][b][c];
        if ((p != q) + (q != r) + (r != t) > 1) return false;
    }
    return true;
}

void complete(Set& s, int a, int b, int c, int end, const function<void(const Set&)>& out) {
    if (c == end) {
        out(s);
        return;
    }
    int next_a = a + 1, next_b = b, next_c = c;
    if (next_a == next_b) next_a = 0, next_b++;
    if (next_b == next_c) next_b = 1, next_c++;
    for (bool side : {false, true}) {
        s.below[a][b][c] = side;
        if (allowed(s, a, b, c)) complete(s, next_a, next_b, next_c, end, out);
    }
}

bool check(int n) {
    int first = min(n, 6);
    vector<Set> start;
    Set empty{};
    empty.n = n;
    complete(empty, 0, 1, 2, first, [&](const Set& s) { start.push_back(s); });

    atomic<size_t> next(0);
    mutex lock;
    long long sets = 0, not_settled = 0;
    double worst = 0;
    vector<thread> pool;
    for (unsigned t = 0; t < max(1u, thread::hardware_concurrency()); t++)
        pool.emplace_back([&] {
            long long seen = 0, open = 0;
            double largest = 0;
            for (size_t i; (i = next++) < start.size();) {
                Set s = start[i];
                complete(s, 0, 1, first, n, [&](const Set& full) {
                    double q = quotient(full);
                    seen++;
                    open += q > 0;
                    largest = max(largest, q);
                });
            }
            lock_guard<mutex> guard(lock);
            sets += seen;
            not_settled += open;
            worst = max(worst, largest);
        });
    for (auto& t : pool) t.join();
    printf("%d points: %lld sets, %lld not settled, largest quotient %.9f\n", n, sets, not_settled, worst);
    fflush(stdout);
    return worst <= 1;
}

int main(int argc, char** argv) {
    if (argc != 3 || atoi(argv[2]) > MAX || !read_list(argv[1])) {
        puts("pieces_check list points");
        return 1;
    }
    c = (x - 1) / (x - 2) * UP;
    bool ok = true;
    for (int n = 3; n <= atoi(argv[2]); n++) ok = check(n) && ok;
    puts(ok ? "CONFIRMED: all these sets are settled or covered" : "FAILED");
    return !ok;
}
