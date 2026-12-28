#include "list.h"

const int MAX = 8;
using Square = array<array<double, MAX>, MAX>;

struct Set {
    int n;
    bool below[MAX][MAX][MAX];
};

void fill_in(Set& s, int a, int b, const function<void(const Set&)>& out) {
    int c = s.n - 1;
    if (b >= c) {
        out(s);
        return;
    }
    for (bool v : {true, false}) {
        s.below[a][b][c] = v;
        bool ok = true;
        for (int d = 0; d < a && ok; d++) {
            bool p = s.below[d][a][b], q = s.below[d][a][c], r = s.below[d][b][c];
            ok = (p != q) + (q != r) + (r != v) <= 1;
        }
        if (!ok) continue;
        if (a + 1 < b) fill_in(s, a + 1, b, out);
        else fill_in(s, 0, b + 1, out);
    }
}

void extend(const Set& s, const function<void(const Set&)>& out) {
    Set e = s;
    e.n++;
    fill_in(e, 0, 1, out);
}

Square count(const Set& s) {
    int n = s.n, paths = 1 << (n - 2);
    bool empty[MAX][MAX][MAX];
    for (int a = 0; a < n; a++)
        for (int b = a + 1; b < n; b++)
            for (int c = b + 1; c < n; c++) {
                bool side = s.below[a][b][c];
                empty[a][b][c] = true;
                for (int d = a + 1; d < c; d++)
                    if (d != b && s.below[a][d][c] == side && (d < b ? s.below[a][d][b] : s.below[b][d][c]) != side) empty[a][b][c] = false;
            }

    struct Path { int moves, mask, under; vector<int> v; };
    vector<Path> order;
    for (int mask = 0; mask < paths; mask++) {
        Path p{0, mask, 0, {0}};
        for (int i = 1; i < n; i++) {
            if (i < n - 1 && !(mask >> (i - 1) & 1)) continue;
            for (int d = p.v.back() + 1; d < i; d++) p.under += s.below[p.v.back()][d][i];
            p.v.push_back(i);
        }
        p.moves = 2 * p.under + p.v.size();
        order.push_back(p);
    }
    sort(order.begin(), order.end(), [](const Path& p, const Path& q) { return p.moves < q.moves; });

    Square t{};
    vector<Square> ways(paths, Square{});
    for (const Path& p : order) {
        int k = p.v.size();
        Square& w = ways[p.mask];
        if (p.under == 0) w[0][k - 1] += 1;
        for (int i = 1; i < n; i++)
            for (int l = 1; l < n; l++) w[i][l] += w[i - 1][l];
        if (p.under + k == n)
            for (int l = 1; l < n; l++) t[k - 1][l] += w[n - 1][l];
        auto move_to = [&](int mask, int start, int last) {
            for (int l = 1; l < n; l++) ways[mask][start][l] += w[last][l];
        };
        for (int e = 0; e + 2 < k; e++) {
            int a = p.v[e], b = p.v[e + 1], c = p.v[e + 2];
            if (s.below[a][b][c] && empty[a][b][c]) move_to(p.mask ^ 1 << (b - 1), a, b);
        }
        for (int e = 0; e + 1 < k; e++) {
            int a = p.v[e], c = p.v[e + 1];
            for (int b = a + 1; b < c; b++)
                if (!s.below[a][b][c] && empty[a][b][c]) move_to(p.mask | 1 << (b - 1), a, a);
        }
    }
    return t;
}

bool covers(const Pair& r, const Square& t, int m) {
    for (int flip = 0; flip < 2; flip++) {
        bool ok = true;
        for (int k = 1; k <= m && ok; k++)
            for (int j = 1; j <= m && ok; j++) ok = t[k][j] * r.inv[flip][k - 1] * r.inv[1 - flip][j - 1] <= 1;
        if (ok) return true;
    }
    return false;
}

void cover_small_sets(int m, double raise, vector<unique_ptr<Pair>>& added) {
    int n = m + 1;
    vector<Set> start(1);
    start[0].n = 1;
    while (start[0].n < min(n, 6)) {
        vector<Set> longer;
        for (auto& s : start) extend(s, [&](const Set& e) { longer.push_back(e); });
        start = longer;
    }

    struct Open { double value; Square t, ray; };
    vector<Open> open;
    mutex lock;
    long long sets = 0;
    parallel(start.size(), [&](int i) {
        vector<Open> found;
        long long seen = 0;
        function<void(const Set&)> visit = [&](const Set& s) {
            if (s.n < n) {
                extend(s, visit);
                return;
            }
            seen++;
            Open o{0, count(s), Square{}};
            for (int u = 1; u <= m; u++)
                for (int l = 1; l <= m; l++) {
                    o.t[u][l] *= pow(X, u + l) * pow(mu, -m) * (1 + 1e-13);
                    o.value += o.t[u][l];
                }
            if (o.value * C <= 1) return;
            for (int k = 1; k <= m; k++)
                for (int j = 1; j <= m; j++) {
                    for (int u = 1; u <= m; u++)
                        for (int l = 1; l <= m; l++) o.ray[k][j] += o.t[u][l] * (min(u, k) + 1) * (min(l, j) + 1);
                    o.ray[k][j] *= UP;
                }
            for (size_t k = members.size(); k-- > 0;)
                if (covers(*members[k], o.ray, m)) return;
            found.push_back(o);
        };
        visit(start[i]);
        lock_guard<mutex> guard(lock);
        sets += seen;
        open.insert(open.end(), found.begin(), found.end());
    });

    sort(open.begin(), open.end(), [](const Open& p, const Open& q) { return p.value > q.value; });
    size_t old = members.size();
    for (auto& o : open) {
        bool done = false;
        for (size_t k = old; k < members.size() && !done; k++) done = covers(*members[k], o.ray, m);
        if (done) continue;
        double corner = o.ray[1][1], factor = 1;
        for (int k = 1; k <= m; k++)
            for (int j = 1; j <= m; j++) factor = max(factor, o.ray[k][j] * corner / (o.ray[k][1] * o.ray[1][j]));
        double scale = 2 * sqrt(factor / corner) * exp(raise / 2) * UP * UP;
        auto r = make_unique<Pair>();
        r->edges = m;
        r->a[0].assign(m, 0);
        r->a[1].assign(m, 0);
        for (int u = 1; u <= m; u++)
            for (int l = 1; l <= m; l++) {
                r->a[0][u - 1] += o.t[u][l] * scale;
                r->a[1][l - 1] += o.t[u][l] * scale;
            }
        set_rays(*r);
        if (!covers(*r, o.ray, m)) {
            puts("a new member does not cover its own set");
            exit(1);
        }
        add_member(r.get());
        added.push_back(move(r));
    }
    printf("%d points: %lld sets, %zu not covered before, %zu new members [%.0f s]\n",
           n, sets, open.size(), members.size() - old, seconds());
    fflush(stdout);
}

int main(int argc, char** argv) {
    if (argc != 9 || atoi(argv[8]) < 2 || atoi(argv[8]) > MAX) {
        puts("pieces mu x delta N q seconds file points");
        return 1;
    }
    return build_list(argv, atoi(argv[8]) - 1, cover_small_sets);
}
