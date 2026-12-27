// Real point sets from gen.py: the check must refuse every T below their charge.
#define main check_main
#include "check.cpp"
#undef main
int main(int argc, char** argv) {
  B = atoi(argv[1]); L = atoi(argv[2]); int th = atoi(argv[3]); double limit = atof(argv[4]); t0 = chrono::steady_clock::now();
  struct Case { int n, q[16], s[16]; string g; double c; }; vector<Case> v; Case k; char bf[4000];
  while (scanf("%d", &k.n) == 1) { for (int i = 0; i < k.n; i++) if (scanf("%d %d", &k.q[i], &k.s[i]) != 2) return 1; if (scanf("%3999s %lf", bf, &k.c) != 2) return 1; k.g = bf; v.push_back(k); }
  sort(v.begin(), v.end(), [](const Case& a, const Case& b) { return a.c < b.c; });
  int same = 0, refused = 0, full = 0, wrong = 0, tried = 0; double top = 0;
  for (auto& x : v) {
    vector<array<int,3>> tr; for (int l = 0; l < 4 + x.n; l++) for (int j = 0; j < l; j++) for (int i = 0; i < j; i++) tr.push_back({i, j, l});
    vector<Signs> sg(x.n); for (auto& q : sg) memset(&q, 0, sizeof q); for (size_t e = 0; e < tr.size(); e++) if (tr[e][2] >= 4 && x.g[e] == '1') sg[tr[e][2]-4].s[tr[e][0]] |= 1u << tr[e][1]; else if (tr[e][2] >= 4) sg[tr[e][2]-4].s[tr[e][1]] |= 1u << tr[e][0];
    Config c; c.start(); for (int f = 0; f < x.n; f++) c.add(x.q[f], x.s[f], sg[f]); if (fabs(c.F/1e7 - x.c) < 1e-4) same++;
    if (now() > limit) continue;
    Core core; core.na = 0; while (core.na < x.n && x.q[core.na] < 0) core.a.push_back(sg[core.na++]);
    T = (int)floor(x.c*1000) - 1; auto s = make_unique<Solver>(); string r = s->solve(core); tried++; top = max(top, x.c);
    if (r.empty()) { wrong++; printf("WRONG: charge %.4f but T %d accepted\n", x.c, T); } else if (r.find("without open slots") != string::npos) { refused++; double z = atof(r.substr(r.rfind(' ')).c_str()); if (z < x.c - 1e-6 && z < T/1e3) wrong++; } else full++;
  }
  printf("%zu real point sets, %d with the same charge; %d tried just below their charge (largest %.4f): %d refused with a closed triple, %d too large to finish, %d WRONG; %.0f s\n", v.size(), same, tried, top, refused, full, wrong, now());
}
