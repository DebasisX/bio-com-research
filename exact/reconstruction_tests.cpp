// reconstruction tests (c++17)
//
// g++ -std=c++17 -O2 reconstruction_tests.cpp -o check && ./check
// g++ -std=c++17 -O2 -DREPRODUCE_ORIGINAL reconstruction_tests.cpp -o before && ./before
//
// the default build isolates the tree assignments for each active column.
// the second build shows the original error and exits with status 1 on mismatches.
// the counts use valid inputs only. the tree tests are for small instances.
// each solution is in a separate namespace so the signatures can stay unchanged.

#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdlib>
#include <functional>
#include <iomanip>
#include <iostream>
#include <limits>
#include <string>
#include <unordered_map>
#include <utility>
#include <vector>

using namespace std;

namespace basic {
class Solution {
public:
    string reconstruct(vector<string>& copies, int k) {
        int n = static_cast<int>(copies.size());
        if (n == 0) return "IMPOSSIBLE";
        int m = static_cast<int>(copies[0].size());

        vector<array<int, 4>> counts(m, {0, 0, 0, 0});
        for (int i = 0; i < n; ++i) {
            for (int j = 0; j < m; ++j) {
                switch (copies[i][j]) {
                    case 'A': ++counts[j][0]; break;
                    case 'T': ++counts[j][1]; break;
                    case 'G': ++counts[j][2]; break;
                    case 'C': ++counts[j][3]; break;
                    default:  return "IMPOSSIBLE";
                }
            }
        }

        static constexpr char BASES[4] = {'A', 'T', 'G', 'C'};
        const int min_support = n - k;
        string result(m, 'A');

        for (int j = 0; j < m; ++j) {
            int chosen = -1;
            int valid_candidates = 0;
            for (int b = 0; b < 4; ++b) {
                if (counts[j][b] >= min_support) {
                    chosen = b;
                    ++valid_candidates;
                }
            }
            if (valid_candidates != 1) return "IMPOSSIBLE";
            result[j] = BASES[chosen];
        }

        return result;
    }
};
} // namespace basic

namespace tree {
class Solution {
    static constexpr int INF = 1e8;
    static constexpr char BASES[4] = {'A', 'T', 'G', 'C'};

    enum Status { NONE = 0, UNIQUE = 1, MULTIPLE = 2 };

    struct Result {
        Status status = NONE;
        string suffix;
    };

    struct StateKey {
        int col;
        int slack;
        vector<int> rem;

        bool operator==(const StateKey& other) const {
            return col == other.col && slack == other.slack && rem == other.rem;
        }
    };

    struct StateKeyHash {
        size_t operator()(const StateKey& s) const {
            size_t h = hash<int>{}(s.col) ^ (hash<int>{}(s.slack) * 0x9e3779b9U);
            for (int x : s.rem) {
                h ^= hash<int>{}(x) + 0x9e3779b9U + (h << 6) + (h >> 2);
            }
            return h;
        }
    };

    struct PairConstraint {
        vector<int> path_edges;
        vector<int> suf_diff;
    };

    static int char_to_id(char c) {
        switch (c) {
            case 'A': return 0;
            case 'T': return 1;
            case 'G': return 2;
            case 'C': return 3;
            default:  return -1;
        }
    }

public:
    string reconstruct(vector<string>& copies, vector<int>& parent, int k) {
        int n = static_cast<int>(copies.size());
        if (n == 0) return "IMPOSSIBLE";

        int root = -1;
        vector<vector<int>> raw_adj(n);
        for (int i = 0; i < n; ++i) {
            if (parent[i] == -1) root = i;
            else raw_adj[parent[i]].push_back(i);
        }
        if (root == -1) return "IMPOSSIBLE";

        int m = -1;
        for (int i = 0; i < n; ++i) {
            if (!copies[i].empty()) {
                if (m == -1) m = static_cast<int>(copies[i].size());
                else if (static_cast<int>(copies[i].size()) != m) return "IMPOSSIBLE";
            }
        }
        if (m == -1) return "AMBIGUOUS";
        if (m == 0) return "";

        // discard branches without observations
        vector<bool> has_obs(n, false);
        auto mark_obs = [&](auto&& self, int u) -> bool {
            bool ok = !copies[u].empty();
            for (int v : raw_adj[u]) {
                if (self(self, v)) ok = true;
            }
            has_obs[u] = ok;
            return ok;
        };
        mark_obs(mark_obs, root);

        // put each parent before its children and give the root index zero
        vector<int> new_to_old;
        vector<int> par;
        vector<int> depth;
        vector<vector<int>> children;
        auto build_preorder = [&](auto&& self, int u, int p_new, int d) -> void {
            int u_new = static_cast<int>(new_to_old.size());
            new_to_old.push_back(u);
            par.push_back(p_new);
            depth.push_back(d);
            children.emplace_back();
            if (p_new != -1) children[p_new].push_back(u_new);
            for (int v : raw_adj[u]) {
                if (has_obs[v]) self(self, v, u_new, d + 1);
            }
        };
        build_preorder(build_preorder, root, -1, 0);

        int N = static_cast<int>(new_to_old.size());
        int E = N - 1;

        vector<int> obs_nodes;
        for (int u = 0; u < N; ++u) {
            if (!copies[new_to_old[u]].empty()) obs_nodes.push_back(u);
        }

        // fix unanimous columns and retain the conflicting ones
        string base_root(m, 'A');
        vector<int> active_cols;
        for (int j = 0; j < m; ++j) {
            int first_c = char_to_id(copies[new_to_old[obs_nodes[0]]][j]);
            if (first_c == -1) return "IMPOSSIBLE";
            bool unanimous = true;
            for (size_t i = 1; i < obs_nodes.size(); ++i) {
                int c = char_to_id(copies[new_to_old[obs_nodes[i]]][j]);
                if (c == -1) return "IMPOSSIBLE";
                if (c != first_c) unanimous = false;
            }
            if (unanimous) base_root[j] = BASES[first_c];
            else active_cols.push_back(j);
        }

        int D = static_cast<int>(active_cols.size());
        if (D == 0) return base_root;
        if (static_cast<long long>(D) > static_cast<long long>(E) * k) {
            return "IMPOSSIBLE";
        }

        // check remaining path capacities between observed nodes
        vector<PairConstraint> pair_checks;
        int num_obs = static_cast<int>(obs_nodes.size());
        if (num_obs <= 128) {
            for (int i = 0; i < num_obs; ++i) {
                for (int j = i + 1; j < num_obs; ++j) {
                    int u = obs_nodes[i], v = obs_nodes[j];
                    const string& su = copies[new_to_old[u]];
                    const string& sv = copies[new_to_old[v]];

                    vector<int> suf_diff(D + 1, 0);
                    for (int col = D - 1; col >= 0; --col) {
                        int pos = active_cols[col];
                        suf_diff[col] = suf_diff[col + 1] + (su[pos] != sv[pos] ? 1 : 0);
                    }
                    if (suf_diff[0] == 0) continue;

                    vector<int> edges;
                    int a = u, b = v;
                    while (depth[a] > depth[b]) { edges.push_back(a - 1); a = par[a]; }
                    while (depth[b] > depth[a]) { edges.push_back(b - 1); b = par[b]; }
                    while (a != b) {
                        edges.push_back(a - 1); a = par[a];
                        edges.push_back(b - 1); b = par[b];
                    }

                    if (suf_diff[0] > static_cast<long long>(edges.size()) * k) {
                        return "IMPOSSIBLE";
                    }
                    pair_checks.push_back({std::move(edges), std::move(suf_diff)});
                }
            }
        }
        bool use_runtime_pair_pruning = (pair_checks.size() <= 400);

        // compute the minimum subtree cost for each possible label
        vector<vector<int>> obs_char(D, vector<int>(N, -1));
        vector<vector<array<int, 4>>> dp_col(D, vector<array<int, 4>>(N));
        vector<vector<array<int, 4>>> best_child(D, vector<array<int, 4>>(N));
        vector<int> fitch(D, 0);
        long long L0 = 0;

        for (int col = 0; col < D; ++col) {
            int pos = active_cols[col];
            for (int u = 0; u < N; ++u) {
                const string& s = copies[new_to_old[u]];
                if (!s.empty()) obs_char[col][u] = char_to_id(s[pos]);
            }

            for (int u = N - 1; u >= 0; --u) {
                for (int c = 0; c < 4; ++c) {
                    if (obs_char[col][u] != -1 && obs_char[col][u] != c) {
                        dp_col[col][u][c] = INF;
                        continue;
                    }
                    int sum = 0;
                    for (int v : children[u]) {
                        int bc = best_child[col][v][c];
                        if (bc >= INF) { sum = INF; break; }
                        sum += bc;
                    }
                    dp_col[col][u][c] = sum;
                }
                if (u > 0) {
                    for (int pc = 0; pc < 4; ++pc) {
                        int mn = INF;
                        for (int c = 0; c < 4; ++c) {
                            if (dp_col[col][u][c] < INF) {
                                mn = min(mn, dp_col[col][u][c] + (c != pc ? 1 : 0));
                            }
                        }
                        best_child[col][u][pc] = mn;
                    }
                }
            }

            int mn = INF;
            for (int c = 0; c < 4; ++c) mn = min(mn, dp_col[col][0][c]);
            if (mn >= INF) return "IMPOSSIBLE";
            fitch[col] = mn;
            L0 += mn;
        }

        if (L0 > static_cast<long long>(E) * k) return "IMPOSSIBLE";
        // share cached suffixes across slack limits
        unordered_map<StateKey, Result, StateKeyHash> memo;
#ifdef REPRODUCE_ORIGINAL
        vector<int> assigned(N, 0);
#endif

        auto solve = [&](auto&& self, int col, const vector<int>& rem, int slack) -> Result {
            if (col == D) return {UNIQUE, ""};

            StateKey key{col, slack, rem};
            auto it = memo.find(key);
            if (it != memo.end()) return it->second;

            if (use_runtime_pair_pruning) {
                for (const auto& pc : pair_checks) {
                    int need = pc.suf_diff[col];
                    if (need == 0) continue;
                    int avail = 0;
                    for (int e : pc.path_edges) avail += rem[e];
                    if (avail < need) {
                        memo.emplace(std::move(key), Result{NONE, ""});
                        return {NONE, ""};
                    }
                }
            }

            Result best{NONE, ""};
            vector<int> cur_rem = rem;
#ifndef REPRODUCE_ORIGINAL
            // each call owns its parent labels while the next column is searched
            vector<int> assigned(N, 0);
#endif

            auto assign_node = [&](auto&& rec, int u, int rem_slack, int root_c) -> void {
                if (best.status == MULTIPLE) return;
                if (u == N) {
                    int rem_cols = D - (col + 1);
                    vector<int> next_rem(E);
                    for (int e = 0; e < E; ++e) next_rem[e] = min(cur_rem[e], rem_cols);

                    Result sub = self(self, col + 1, next_rem, rem_slack);
                    if (sub.status == NONE) return;
                    if (sub.status == MULTIPLE) {
                        best = {MULTIPLE, ""};
                        return;
                    }
                    string cand;
                    cand.reserve(1 + sub.suffix.size());
                    cand.push_back(BASES[root_c]);
                    cand.append(sub.suffix);

                    if (best.status == NONE) {
                        best = {UNIQUE, std::move(cand)};
                    } else if (best.suffix != cand) {
                        best = {MULTIPLE, ""};
                    }
                    return;
                }

                struct Cand { int c, delta, mut; };
                Cand cands[4];
                int num_cands = 0;

                int fixed = obs_char[col][u];
                int c_lo = (fixed == -1) ? 0 : fixed;
                int c_hi = (fixed == -1) ? 3 : fixed;

                for (int c = c_lo; c <= c_hi; ++c) {
                    if (dp_col[col][u][c] >= INF) continue;
                    if (u == 0) {
                        int delta = dp_col[col][0][c] - fitch[col];
                        if (delta <= rem_slack) cands[num_cands++] = {c, delta, 0};
                    } else {
                        int pc = assigned[par[u]];
                        int mut = (c != pc) ? 1 : 0;
                        if (mut && cur_rem[u - 1] == 0) continue;
                        int delta = (dp_col[col][u][c] + mut) - best_child[col][u][pc];
                        if (delta <= rem_slack) cands[num_cands++] = {c, delta, mut};
                    }
                }

                sort(cands, cands + num_cands, [](const Cand& a, const Cand& b) {
                    return a.delta != b.delta ? a.delta < b.delta : a.mut < b.mut;
                });

                for (int i = 0; i < num_cands; ++i) {
                    if (best.status == MULTIPLE) break;
                    assigned[u] = cands[i].c;
                    if (u > 0) cur_rem[u - 1] -= cands[i].mut;
                    rec(rec, u + 1, rem_slack - cands[i].delta, u == 0 ? cands[i].c : root_c);
                    if (u > 0) cur_rem[u - 1] += cands[i].mut;
                }
            };

            assign_node(assign_node, 0, slack, 0);
            memo.emplace(std::move(key), best);
            return best;
        };

        // the first feasible slack level yields the minimum total cost
        int max_slack = static_cast<int>(static_cast<long long>(E) * k - L0);
        vector<int> init_rem(E, min(k, D));

        for (int s = 0; s <= max_slack; ++s) {
            Result res = solve(solve, 0, init_rem, s);
            if (res.status == MULTIPLE) return "AMBIGUOUS";
            if (res.status == UNIQUE) {
                for (int idx = 0; idx < D; ++idx) {
                    base_root[active_cols[idx]] = res.suffix[idx];
                }
                return base_root;
            }
        }

        return "IMPOSSIBLE";
    }
};
} // namespace tree

static vector<string> words(int len, const string& alphabet) {
    vector<string> result{""};
    while (len-- > 0) {
        vector<string> next;
        for (const string& prefix : result)
            for (char base : alphabet)
                next.push_back(prefix + base);
        result.swap(next);
    }
    return result;
}

// validate every possible original string directly against all columns
static string basic_truth(const vector<string>& obs, int k, const vector<string>& all) {
    string root;
    for (const string& seq : all) {
        bool ok = true;
        for (size_t j=0; j<seq.size(); ++j) {
            int errors = 0;
            for (const string& s: obs) errors += s[j] != seq[j];
            if (errors > k) {
                ok = false;
                break;
            }
        }
        if (!ok) continue;
        if (!root.empty()) return "IMPOSSIBLE";
        root = seq;
    }
    return root.empty() ? "IMPOSSIBLE" : root;
}

static void check_basic() {
    int tests = 0;
    for (int m=1; m<=2; ++m) {
        auto all = words(m,"ATGC");
        for (int n=1; n<=4; ++n) {
            int count = 1;
            for (int i=0; i<n; ++i) count *= int(all.size());
            for (int i=0; i<count; ++i) {
                int code = i;
                vector<string> obs(n);
                for (string& s: obs) {
                    s = all[code % all.size()];
                    code /= int(all.size());
                }
                for (int k=0; k<n; ++k) {
                    ++tests;
                    if (basic::Solution().reconstruct(obs,k) != basic_truth(obs,k,all)) {
                        cerr<<"basic mismatch\n";
                        exit(1);
                    }
                }
            }
        }
    }
    cout<<"V1 passed "<<tests<<" cases\n";
}

struct Answer {
    int cost = numeric_limits<int>::max();
    string root = "IMPOSSIBLE";
};

// minimize over all complete labelings and compare only distinct root strings
static void enumerate_labels(vector<string>& seq, const vector<int>& par, int k,
                             const vector<string>& all, int u, Answer& best) {
    int n = int(seq.size());
    while (u<n && !seq[u].empty()) ++u;
    if (u<n) {
        for (const string& candidate: all) {
            seq[u] = candidate;
            enumerate_labels(seq,par,k,all,u+1,best);
        }
        seq[u].clear();
        return;
    }
    int cost = 0;
    int r = -1;
    for (int i=0; i<n; ++i) {
        if (par[i] == -1) { r=i; continue; }
        int dist = 0;
        for (size_t j=0; j<seq[i].size(); ++j)
            dist += seq[i][j] != seq[par[i]][j];
        if (dist>k) return;
        cost += dist;
    }
    if (cost<best.cost) best = {cost,seq[r]};
    else if (cost == best.cost && seq[r] != best.root) best.root = "AMBIGUOUS";
}

struct Results {
    size_t cases = 0;
    size_t failures = 0;
};

static void check_tree(vector<string> obs, vector<int> par, int k,
                       const vector<string>& all, Results& stats) {
    Answer best;
    enumerate_labels(obs, par, k, all, 0, best);
    string actual = tree::Solution().reconstruct(obs, par, k);
    ++stats.cases;
    if (actual == best.root) return;
    ++stats.failures;
    if (stats.failures > 3) return;
    cout << "  copies = [";
    for (size_t i = 0; i < obs.size(); ++i)
        cout << (i ? ", " : "") << quoted(obs[i]);
    cout << "], parent = [";
    for (size_t i = 0; i < par.size(); ++i)
        cout << (i ? ", " : "") << par[i];
    cout << "], k = " << k << " | expected " << best.root
         << ", got " << actual << '\n';
}

// for each topology, exhaust all assignments of two-letter words to observed nodes.
// the oracle tries all 16 x 16 assignments to the two hidden nodes for each input.
static void run_shape(const vector<int>& par, const vector<int>& known, Results& stats) {
    auto all = words(2, "ATGC");
    int count = 1;
    for (size_t i = 0; i < known.size(); ++i) count *= int(all.size());
    for (int i = 0; i < count; ++i) {
        int code = i;
        vector<string> obs(par.size());
        for (int u : known) {
            obs[u] = all[code % all.size()];
            code /= int(all.size());
        }
        check_tree(obs, par, 1, all, stats);
    }
}

// the original six examples are separate from the exhaustive totals.
static void examples() {
    vector<string> a = {"ATGCAA", "ATGCTA", "ATGCAA", "ACGCAA", "ATGCGA"};
    vector<string> b = {"ATGC", "ATTC", "ATGC"};
    vector<string> c = {"ATGC", "ATTC"};
    basic::Solution v1;
    if (v1.reconstruct(a, 2) != "ATGCAA" || v1.reconstruct(b, 1) != "ATGC" ||
        v1.reconstruct(c, 1) != "IMPOSSIBLE") {
        cerr << "V1 example failed\n";
        exit(1);
    }
    vector<string> d = {"", "ATGC", "ATTC", "ATGC", "ATGC", "ATTC", "ATTC"};
    vector<string> e = {"", "ATGC", "ATGC", "ATTC"};
    vector<string> f = {"", "AAAA", "TTTT"};
    vector<int> p = {-1, 0, 0, 1, 1, 2, 2};
    vector<int> q = {-1, 0, 0, 0};
    vector<int> r = {-1, 0, 0};
    tree::Solution v2;
    if (v2.reconstruct(d, p, 1) != "AMBIGUOUS" || v2.reconstruct(e, q, 1) != "ATGC" ||
        v2.reconstruct(f, r, 1) != "IMPOSSIBLE") {
        cerr << "V2 example failed\n";
        exit(1);
    }
    cout << "All six examples passed.\n";
}

int main() {
#ifdef REPRODUCE_ORIGINAL
    cout << "Original build with shared assignments\n";
#else
    cout << "Corrected build with assignments local to each column\n";
#endif
    examples();
    check_basic();

    vector<string> obs = {"", "", "GA", "TA", "AT"};
    vector<int> par = {-1, 0, 1, 0, 0};
    Answer best;
    auto all = words(2, "ATGC");
    enumerate_labels(obs, par, 1, all, 0, best);
    const string actual = tree::Solution().reconstruct(obs, par, 1);
    cout << "Regression case | optimal root " << best.root << ", cost "
         << best.cost << ", returned " << actual << '\n';
    if (best.root != "AA" || best.cost != 3) return 2;

    Results stats;
    run_shape({-1, 0, 1, 0}, {2, 3}, stats);
    run_shape({-1, 0, 1, 0, 0}, {2, 3, 4}, stats);
    run_shape({-1, 0, 1, 1, 0}, {2, 3, 4}, stats);
    run_shape({-1, 0, 1, 0, 0, 0}, {2, 3, 4, 5}, stats);
    run_shape({-1, 0, 1, 1, 0, 0}, {2, 3, 4, 5}, stats);
    run_shape({-1, 0, 1, 1, 1, 0}, {2, 3, 4, 5}, stats);
    cout << "V2 | " << stats.cases << " cases, " << stats.failures << " mismatches\n";
    return stats.failures == 0 && actual == best.root ? 0 : 1;
}
