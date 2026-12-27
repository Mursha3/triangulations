// check <threads> <b> <L> <T> [part parts [core]]      b, L, T in thousandths
// Verifies charge(p,S) <= T/1000 for every order type, hence tr(n) <= (T/1000)^n. The argument is in upper_bound.pdf.
//
// Points: 0 = p, 1 2 3 = the triangle of S around p, 4+f = the new corner of flip f. A flip hangs on an edge of the
// triangle (level 1) or on one of the two new edges of its parent. Needs 1 - 2b + 2L < 0: then every set of five or
// more flips has negative weight and may be left out.
// Values are integers in units of 1e-7, and every single value is rounded up.
#include <bits/stdc++.h>
#include <thread>
using namespace std;
typedef unsigned u32; typedef long long ll;
const int N = 20, NONE = -1000000000, UNIT = 10000;
int B, L, T;

struct Signs { u32 s[N]; };                     // s[i] bit j: the new point lies left of the line i -> j
struct Known { u32 mask[N] = {0}, val[N] = {0}; // signs of the new point that are prescribed
  void set(int i, int j, bool left) { mask[i] |= 1u << j; mask[j] |= 1u << i; if (left) val[i] |= 1u << j; else val[j] |= 1u << i; } };

struct Config {
  int n, nf, F, par[N], side[N], kid[N][2], root[3];
  u32 left[N][N];                               // left[a][b] bit c: c lies left of the line a -> b
  vector<u32> sets; vector<pair<size_t,int>> undo;

  void start() {
    memset(left, 0, sizeof left); n = 4; nf = 0; root[0] = root[1] = root[2] = -1; undo.clear();
    for (auto t : {array<int,3>{0,1,2}, {0,2,3}, {0,3,1}, {1,2,3}}) for (int r = 0; r < 3; r++) left[t[r]][t[(r+1)%3]] |= 1u << t[(r+2)%3];
    sets = {0}; F = value(0);
  }
  bool ccw(int a, int b, int c) const { return left[a][b] >> c & 1; }

  // ---- all positions of a new point q = n that satisfy the axioms of (abstract) order types and the prescribed signs.
  // Around every old point i the new point falls into one of 2(n-1) gaps between the lines through i.
  u32 gap[N][2*N];
  void gaps() {
    for (int i = 0; i < n; i++) {
      int r = i ? 0 : 1, h[N], k = 0; bool plus[N];            // half lines counterclockwise after the ray i -> r
      for (int j = 0; j < n; j++) if (j != i && j != r) {
        bool up = ccw(i, r, j); int a = k++;
        while (a > 0 && (ccw(i, j, h[a-1]) == (up == plus[a-1]))) { h[a] = h[a-1]; plus[a] = plus[a-1]; a--; }
        h[a] = j; plus[a] = up;
      }
      u32 m = 1u << r; for (int j = 0; j < n; j++) if (j != i && j != r && ccw(i, j, r)) m |= 1u << j;
      int g = 0; gap[i][g++] = m;
      for (int a = 0; a < k; a++) { if (plus[a]) m |= 1u << h[a]; else m &= ~(1u << h[a]); gap[i][g++] = m; }
      m &= ~(1u << r); gap[i][g++] = m;
      for (int a = 0; a < k; a++) { if (plus[a]) m &= ~(1u << h[a]); else m |= 1u << h[a]; gap[i][g++] = m; }
    }
  }
  template<class Out> void positions(const Known& kn, Out out) {
    gaps(); Signs q; u32 all = (1u << n) - 1;
    auto rec = [&](auto& self, int i) -> void {
      if (i == n) { out(q); return; }
      u32 mask = kn.mask[i] | ((1u << i) - 1), want = kn.val[i];
      for (int a = 0; a < i; a++) { bool v = !(q.s[a] >> i & 1); if ((kn.mask[i] >> a & 1) && (kn.val[i] >> a & 1) != v) return; if (v) want |= 1u << a; else want &= ~(1u << a); }
      for (int g = 0; g < 2*(n-1); g++) {
        u32 si = gap[i][g]; if ((si ^ want) & mask) continue;
        bool ok = true;
        for (int a = 0; a < i && ok; a++) {                      // four points: none of the two impossible patterns
          u32 o = left[a][i], sa = q.s[a], bad = (sa >> i & 1) ? (~o & si & ~sa) : (o & ~si & sa);
          if (bad & all & ~(1u << a) & ~(1u << i)) ok = false;
        }
        u32 later = all & ~((2u << i) - 1);
        for (int b = 1; b < i && ok; b++) for (int a = 0; a < b; a++) {   // the lines through q are in a consistent order
          u32 sa = q.s[a], sb = q.s[b], x = (sa >> b & 1) ? si : ~si, y = (sa >> i & 1) ? ~sb : sb, z = (sb >> i & 1) ? sa : ~sa;
          if (((x & y & z) | (~x & ~y & ~z)) & later) { ok = false; break; }
        }
        if (!ok) continue;
        q.s[i] = si; self(self, i + 1);
      }
    };
    rec(rec, 0);
  }
  void place(const Signs& q) {                                   // write the signs of point n
    int c = n; u32 bit = 1u << c;
    for (int j = 1; j < c; j++) for (int i = 0; i < j; i++) {
      bool l = q.s[i] >> j & 1; int a = l ? i : j, b = l ? j : i;
      left[a][b] |= bit; left[b][a] &= ~bit; left[b][c] |= 1u << a; left[a][c] &= ~(1u << b); left[c][a] |= 1u << b; left[c][b] &= ~(1u << a);
    }
  }

  // ---- values
  int value(u32 S) const {
    int g[N], m = 0;
    auto walk = [&](auto& self, int f) -> void { if (f < 0 || !(S >> f & 1)) return; self(self, kid[f][0]); g[m++] = 4 + f; self(self, kid[f][1]); };
    for (int s = 0; s < 3; s++) { g[m++] = 1 + s; walk(walk, root[s]); }
    int w = 1000 + B*(6 - m);
    for (int i = 0; i < m; i++) { int a = g[(i + m - 1) % m], q = g[i], b = g[(i + 1) % m]; if (m == 3 || !ccw(0, a, b)) w += L; else if (!ccw(a, q, b)) w -= L; }
    ll t[N][N];                                                  // triangulations of the polygon g[i..j]
    for (int j = 1; j < m; j++) { t[j-1][j] = 1; for (int i = j - 2; i >= 0; i--) { ll z = 0; for (int k = i + 1; k < j; k++) if (ccw(g[i], g[k], g[j])) z += t[i][k]*t[k][j]; t[i][j] = z; } }
    ll c = t[0][m-1], v = (ll)w*UNIT; return v > 0 ? (v + c - 1)/c : -((-v)/c);
  }
  void ends(int f, int s, int& u, int& v) const { if (f < 0) { u = 1 + s; v = 1 + (s + 1) % 3; } else { ends(par[f], side[f], u, v); (s ? u : v) = 4 + f; } }
  void link(int f, int s, int to) { if (f < 0) root[s] = to; else kid[f][s] = to; }
  // all positions of a new corner on side s of flip f; out(signs, sum of the values of all sets with the new flip)
  template<class Out> void corner(int f, int s, Known kn, Out out, u32 need = 0) {
    int u, v; ends(f, s, u, v); kn.set(0, u, true); kn.set(0, v, false); kn.set(u, v, false);
    static thread_local vector<u32> pool[4]; static thread_local int depth = 0; vector<u32>& S = pool[depth++]; S.clear();
    for (u32 x : sets) if ((f < 0 || x >> f & 1) && (!need || x & need)) S.push_back(x | 1u << nf);
    par[nf] = f; side[nf] = s; kid[nf][0] = kid[nf][1] = -1; link(f, s, nf);
    positions(kn, [&](const Signs& q) { place(q); int z = 0; for (u32 x : S) z += value(x); out(q, z); });
    link(f, s, -1); depth--;
  }
  void add(int f, int s, const Signs& q) {
    undo.push_back({sets.size(), F}); par[nf] = f; side[nf] = s; kid[nf][0] = kid[nf][1] = -1; link(f, s, nf); place(q);
    size_t k = sets.size(); for (size_t i = 0; i < k; i++) if (f < 0 || sets[i] >> f & 1) { u32 x = sets[i] | 1u << nf; sets.push_back(x); F += value(x); }
    nf++; n++;
  }
  void drop(int k) { while (k--) { nf--; n--; link(par[nf], side[nf], -1); sets.resize(undo.back().first); F = undo.back().second; undo.pop_back(); } }
};

// A chain a, x, z of flips on levels 1, 2, 3, seen alone: best level 4 flips below z, best partner of z below x.
struct Tail { int deep, sib; };
struct Tails { unordered_map<ll, Tail> memo; Config c;
  Tail get(const Config& k, int a, int x, int z, int pz) {       // flips a, x; side z; pz = point of the third flip
    int r = k.side[a], id[7] = {0, 1 + r, 1 + (r+1)%3, 1 + (r+2)%3, 4 + a, 4 + x, pz}; ll key = k.side[x]*2 + z;
    for (int l = 4; l < 7; l++) for (int j = 1; j < l; j++) for (int i = 0; i < j; i++) key = key*2 + k.ccw(id[i], id[j], id[l]);
    auto it = memo.find(key); if (it != memo.end()) return it->second;
    auto sg = [&](int l) { Signs q; for (int i = 0; i < l; i++) { q.s[i] = 0; for (int j = 0; j < l; j++) if (j != i && k.ccw(id[i], id[j], id[l])) q.s[i] |= 1u << j; } return q; };
    c.start(); c.add(-1, 0, sg(4)); c.add(0, k.side[x], sg(5)); c.add(1, z, sg(6)); Tail t{0, 0};
    auto best = [&](int f, int s) { int b = 0; c.corner(f, s, Known(), [&](const Signs&, int) { b = max(b, c.value(15)); }); return b; };
    t.deep = best(2, 0) + best(2, 1); t.sib = best(1, 1 - z); return memo[key] = t;
  } };

// One branch = everything beyond one level 1 flip. State: level 2 completely decided, some deeper slots still open.
struct Flip { int par, side; Signs q; };                         // par = -1: the level 1 flip, else index in the state
struct Slot { int par, side, level, cap; };                      // open slot and the most it can add
struct State { vector<Flip> fl; int two = 0; vector<Slot> open; int place[2] = {-1, -1}; int own = 0, own2 = 0, g = 0, from = -1; bool same = false; };

struct Core { int na; vector<Signs> a; };
atomic<ll> nPairs{0}, nStates{0}, nTriples{0}; mutex mu; chrono::steady_clock::time_point t0;
double now() { return chrono::duration<double>(chrono::steady_clock::now() - t0).count(); }

struct Solver {
  Config c; Tails tails; int na, m, base, rounds; vector<State> S[3]; vector<int> U[3]; vector<char> exact[3];
  const int P[3][2] = {{0,1},{0,2},{1,2}};

  void put(int i, const State& s) { for (auto& f : s.fl) c.add(f.par < 0 ? i : na + f.par, f.side, f.q); }
  u32 code(const Signs& q) const { u32 k = 0; for (int j = 1; j < m; j++) for (int i = 0; i < j; i++) k = k*2 + (q.s[i] >> j & 1); return k; }
  bool sibling(const State& s, const Slot& o) const { for (auto& t : s.open) if (t.par == o.par && t.side != o.side) return true; return false; }

  void finish(int i, State& s) {                                 // own value and the caps of the open slots
    put(i, s); s.own = c.F - base; s.g = s.own; int most = 3*(1000 - B + 2*L)*UNIT;
    for (auto& o : s.open) { bool sib = sibling(s, o); int x = na + o.par, best = 0;
      c.corner(x, o.side, Known(), [&](const Signs&, int z) { if (o.level == 3) { if (z + most <= best) return; Tail t = tails.get(c, i, x, o.side, c.n); z += t.deep + (sib ? (t.sib + 1)/2 : 0); } best = max(best, z); });
      o.cap = best; s.g += best; }
    c.drop(s.fl.size()); nStates++;
  }
  // best joint order type of state s of branch i (all its points) and the level 2 points of state t of branch j; only sets that reach level 2 in both
  int joint(int i, const State& s, int j, const State& t) {
    nPairs++; put(i, s); int best = NONE; Known k1; for (int b = 1; b < m; b++) for (int a = 0; a < b; a++) k1.set(a, b, t.fl[0].q.s[a] >> b & 1);
    if (t.two == 1) c.corner(j, t.fl[0].side, k1, [&](const Signs&, int z) { best = max(best, c.F + z); });
    else {
      vector<Signs> first; { int u, v; c.ends(j, t.fl[0].side, u, v); Known k = k1; k.set(0, u, true); k.set(0, v, false); k.set(u, v, false); c.positions(k, [&](const Signs& q) { first.push_back(q); }); }
      Known k2; for (int b = 1; b < m; b++) for (int a = 0; a < b; a++) k2.set(a, b, t.fl[1].q.s[a] >> b & 1);
      for (int a = 0; a < m; a++) k2.set(a, c.n, t.fl[1].q.s[a] >> m & 1);
      for (auto& q : first) { c.add(j, t.fl[0].side, q); c.corner(j, t.fl[1].side, k2, [&](const Signs&, int z) { best = max(best, c.F + z); }); c.drop(1); }
    }
    c.drop(s.fl.size()); return best == NONE ? NONE : best - base - s.own - t.own2;
  }
  int pairBound(int k, int a, int b) { int i = P[k][0], j = P[k][1]; const State &s = S[i][a], &t = S[j][b]; bool ds = (int)s.fl.size() > s.two, dt = (int)t.fl.size() > t.two;
    int v = NONE; if (!dt || ds) v = joint(i, s, j, t); if (dt) { int w = joint(j, t, i, s); v = ds ? min(v, w) : w; } return v; }

  void children(int i, const State& s, vector<State>& out) {     // decide the open slot with the largest cap
    int w = 0; for (size_t q = 0; q < s.open.size(); q++) if (s.open[q].cap > s.open[w].cap) w = q;
    Slot o = s.open[w]; bool sib = sibling(s, o); State r = s; r.open.erase(r.open.begin() + w); vector<State> v{r};
    put(i, s); int x = na + o.par; c.corner(x, o.side, Known(), [&](const Signs& q, int z) {
      if (o.level == 3) { Tail t = tails.get(c, i, x, o.side, c.n); z += t.deep + (sib ? t.sib : 0); }
      if (z <= 0) return;                                        // leaving the point out is at least as good
      State k = r; k.fl.push_back({o.par, o.side, q}); if (o.level == 3) { int f = k.fl.size() - 1; k.open.push_back({f, 0, 4, 0}); k.open.push_back({f, 1, 4, 0}); } v.push_back(k); });
    c.drop(s.fl.size()); for (auto& k : v) { finish(i, k); out.push_back(k); }
  }

  string solve(const Core& core) {
    c.start(); na = core.na; m = 4 + na; for (int f = 0; f < na; f++) c.add(-1, f, core.a[f]); base = c.F;
    // all states with level 2 decided and level 3 open
    vector<map<u32,int>> spot(6);                                // position of a level 2 point relative to the core -> number
    for (int i = 0; i < 3; i++) { S[i].assign(1, State()); if (i >= na) continue;
      vector<Signs> v[2]; for (int d = 0; d < 2; d++) c.corner(i, d, Known(), [&](const Signs& q, int) { v[d].push_back(q); int k = spot[2*i+d].size(); spot[2*i+d].emplace(code(q), k); });
      auto make = [&](vector<Flip> fl) { State s; s.fl = fl; s.two = fl.size(); for (int q = 0; q < s.two; q++) { s.place[fl[q].side] = spot[2*i+fl[q].side].at(code(fl[q].q)); for (int z = 0; z < 2; z++) s.open.push_back({q, z, 3, 0}); } finish(i, s); s.own2 = s.own; S[i].push_back(s); };
      for (auto& q : v[1]) make({{-1, 1, q}});
      for (auto& q : v[0]) { make({{-1, 0, q}}); vector<Signs> w; c.add(i, 0, q); c.corner(i, 1, Known(), [&](const Signs& r, int) { w.push_back(r); }); c.drop(1); for (auto& r : w) make({{-1, 0, q}, {-1, 1, r}}); } }
    // first bound for a pair of states: one of them completely, the points of the other one by one
    vector<int> Z[3]; int off[7] = {0}; for (int s = 0; s < 6; s++) off[s+1] = off[s] + spot[s].size();
    for (int i = 0; i < na; i++) { Z[i].assign(S[i].size()*(size_t)off[6], NONE); for (size_t a = 1; a < S[i].size(); a++) { put(i, S[i][a]); u32 deep = ((1u << c.nf) - 1) & ~((1u << na) - 1);
      for (int s = 0; s < 2*na; s++) if (s/2 != i) c.corner(s/2, s%2, Known(), [&](const Signs& q, int z) { int& r = Z[i][a*off[6] + off[s] + spot[s].at(code(q))]; r = max(r, z); }, deep);
      c.drop(S[i][a].fl.size()); } }
    auto single = [&](int i, size_t a, int j, const State& t) { ll z = 0; for (int d = 0; d < 2; d++) if (t.place[d] >= 0) z += Z[i][a*off[6] + off[2*j+d] + t.place[d]]; return max<ll>(z, NONE); };
    for (int k = 0; k < 3; k++) { int i = P[k][0], j = P[k][1]; size_t p = S[i].size(), q = S[j].size(); U[k].assign(p*q, 0); exact[k].assign(p*q, 1);
      for (size_t a = 1; a < p; a++) for (size_t b = 1; b < q; b++) { U[k][a*q+b] = min(single(i, a, j, S[j][b]), single(j, b, i, S[i][a])); exact[k][a*q+b] = 0; } }
    // refine until no triple of states is left above T
    const ll top = (ll)T*UNIT;
    for (rounds = 1; ; rounds++) {
      size_t n[3]; vector<char> alive[3], split[3]; vector<int> g[3]; for (int i = 0; i < 3; i++) { n[i] = S[i].size(); alive[i].assign(n[i], 0); split[i].assign(n[i], 0); for (auto& s : S[i]) g[i].push_back(s.g); }
      bool any = false; size_t nc = n[2]; const int* gc = g[2].data();
      for (size_t a = 0; a < n[0]; a++) for (size_t b = 0; b < n[1]; b++) {
        size_t ab = a*n[1] + b; const int *u = &U[1][a*nc], *v = &U[2][b*nc]; int most = INT_MIN; for (size_t e = 0; e < nc; e++) { int z = gc[e] + u[e] + v[e]; most = max(most, z); }
        auto two = [&] { return (ll)base + g[0][a] + g[1][b] + U[0][ab]; }; if (two() + most <= top) continue;
        for (size_t e = 0; e < nc; e++) {
          auto over = [&] { return two() + gc[e] + u[e] + v[e] > top; }; if (!over()) continue;
          if (alive[0][a] && alive[1][b] && alive[2][e] && (split[0][a] || split[1][b] || split[2][e])) continue;   // comes back in the next round
          bool left = true; const size_t at[3] = {ab, a*nc + e, b*nc + e}, w[3][2] = {{a,b},{a,e},{b,e}};
          for (int k = 0; k < 3 && left; k++) if (!exact[k][at[k]]) { int z = pairBound(k, w[k][0], w[k][1]); if (z < U[k][at[k]]) U[k][at[k]] = z; exact[k][at[k]] = 1; left = over(); }
          if (!left) { if (two() + most <= top) break; continue; }
          any = true; nTriples++; const size_t id[3] = {a, b, e}; bool has = false; int who = -1, cap = 0;
          for (int i = 0; i < 3; i++) { alive[i][id[i]] = 1; if (split[i][id[i]]) has = true; for (auto& o : S[i][id[i]].open) if (o.cap > cap) { cap = o.cap; who = i; } }
          if (!has) { if (who < 0) return "NOT PROVED: a triple of states without open slots reaches " + to_string((two() + gc[e] + u[e] + v[e])/1e7); split[who][id[who]] = 1; }
        }
      }
      if (!any) return "";
      vector<State> R[3]; for (int i = 0; i < 3; i++) for (size_t a = 0; a < n[i]; a++) if (alive[i][a]) { size_t k = R[i].size(); if (split[i][a]) children(i, S[i][a], R[i]); else R[i].push_back(S[i][a]); for (; k < R[i].size(); k++) { R[i][k].from = a; R[i][k].same = !split[i][a]; } }
      if (now() > 60) { lock_guard<mutex> l(mu); printf("  round %d: %zu %zu %zu -> %zu %zu %zu states (%.0f s)\n", rounds, n[0], n[1], n[2], R[0].size(), R[1].size(), R[2].size(), now()); fflush(stdout); }
      for (int k = 0; k < 3; k++) { int i = P[k][0], j = P[k][1]; size_t p = R[i].size(), q = R[j].size(); if (p*q > 600000000) return "NOT PROVED: too many states"; vector<int> nu(p*q); vector<char> ne(p*q);
        for (size_t a = 0; a < p; a++) for (size_t b = 0; b < q; b++) { size_t o = R[i][a].from*n[j] + R[j][b].from; nu[a*q+b] = U[k][o]; ne[a*q+b] = exact[k][o] && ((R[i][a].same && R[j][b].same) || R[i][a].fl.empty() || R[j][b].fl.empty()); }
        U[k].swap(nu); exact[k].swap(ne); }
      for (int i = 0; i < 3; i++) S[i].swap(R[i]);
    }
  }
};

vector<Core> cores(int na) {                                     // level 1 flips on the first na sides, up to rotation and reflection
  Config c; c.start(); vector<Core> out; set<string> seen; vector<Signs> a; int all = 0;
  auto image = [&](int r, bool mirror) { int id[7] = {0}; for (int s = 0; s < 3; s++) { id[1+s] = mirror ? 1 + (r + 3 - s)%3 : 1 + (r + s)%3; id[4+s] = mirror ? 4 + (r + 5 - s)%3 : 4 + (r + s)%3; }
    string t; for (int s = 0; s < na; s++) if (id[4+s] >= 4 + na) return t; for (int l = 2; l < 4 + na; l++) for (int j = 1; j < l; j++) for (int i = 0; i < j; i++) t += c.ccw(id[i], id[j], id[l]) != mirror ? '1' : '0'; return t; };
  auto rec = [&](auto& self, int f) -> void {
    if (f == na) { all++; if (seen.count(image(0, false))) return; for (int r = 0; r < 3; r++) for (bool w : {false, true}) seen.insert(image(r, w)); out.push_back({na, a}); return; }
    vector<Signs> v; c.corner(-1, f, Known(), [&](const Signs& q, int) { v.push_back(q); }); for (auto& q : v) { c.add(-1, f, q); a.push_back(q); self(self, f + 1); a.pop_back(); c.drop(1); } };
  rec(rec, 0); printf("%d flips on level 1: %d order types, %zu up to symmetry\n", na, all, out.size()); return out;
}

int main(int argc, char** argv) {
  int th = atoi(argv[1]); B = atoi(argv[2]); L = atoi(argv[3]); T = atoi(argv[4]); int part = argc > 5 ? atoi(argv[5]) : 0, parts = argc > 6 ? atoi(argv[6]) : 1, only = argc > 7 ? atoi(argv[7]) : -1;
  if (1000 - 2*B + 2*L >= 0) { puts("needs 1 - 2b + 2L < 0"); return 1; } t0 = chrono::steady_clock::now();
  vector<Core> all; for (int na = 0; na <= 3; na++) for (auto& k : cores(na)) all.push_back(k); vector<int> todo; for (int i = 0; i < (int)all.size(); i++) if (only >= 0 ? i == only : i % parts == part) todo.push_back(i); reverse(todo.begin(), todo.end());
  atomic<size_t> next{0}; int good = 0; vector<thread> W;
  for (int w = 0; w < th; w++) W.emplace_back([&] { auto s = make_unique<Solver>(); for (size_t i; (i = next++) < todo.size(); ) { double t = now(); string r = s->solve(all[todo[i]]); lock_guard<mutex> l(mu); if (r.empty()) good++; printf("core %d (%d flips): %s, %d rounds, %.0f s\n", todo[i], all[todo[i]].na, r.empty() ? "ok" : r.c_str(), s->rounds, now() - t); fflush(stdout); } });
  for (auto& x : W) x.join();
  printf("b %.3f L %.3f: charge <= %.3f %s for %d of %zu cores; %.0f s, %lld joint order types, %lld states, %lld triples\n", B/1e3, L/1e3, T/1e3, good == (int)todo.size() ? "PROVED" : "NOT PROVED", good, todo.size(), now(), (ll)nPairs, (ll)nStates, (ll)nTriples);
}
