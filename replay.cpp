// Independent replay. Transform the whole table of observable linear forms.
// Use physical axes with signed components and a different diagonal basis.
#include <algorithm>
#include <array>
#include <climits>
#include <cstdint>
#include <iostream>
#include <stdexcept>
using namespace std;
using W = __int128;
using I = int64_t;
// Rows 0..23, 24..47: two spectra. Rows 48..56: p,r,q.
struct Table {
  I f[57][7]{};
};
uint64_t trials = 0, accepted = 0, visits = 0;
void init(Table &a) {
  for (int j : {0, 1}) {
    a.f[48 + 3 * j][2 * j] = 1;
    a.f[49 + 3 * j][2 * j] = -1;
    a.f[49 + 3 * j][2 * j + 1] = 1;
    a.f[50 + 3 * j][2 * j + 1] = -1;
  }
  for (int k = 0; k < 3; k++)
    a.f[54 + k][4 + k] = 1;
  int n = 0;
  array<int, 3> v = {1, 3, 6};
  do {
    for (int sy : {-1, 1})
      for (int sz : {1, -1}) {
        int d[3] = {v[0], v[1] * sy, v[2] * sz};
        for (int j = 0; j < 2; j++)
          for (int u = 0; u < 7; u++)
            for (int k = 0; k < 3; k++) {
              a.f[n + 24 * j][u] +=
                  d[k] * d[k] * a.f[48 + 3 * j + k][u] +
                  d[(k + 1) % 3] * d[(k + 2) % 3] * a.f[54 + k][u];
            }
        n++;
      }
  } while (next_permutation(v.begin(), v.end()));
}
void terminal(const Table &a, I x, I y, I scale) {
  trials++;
  auto eval = [&](int j) -> W {
    W val = W(x) * a.f[j][0] + W(y) * a.f[j][1];
    if (val % scale)
      throw runtime_error("terminal normalization");
    return val / scale;
  };
  // Necessary equality of diagonal norms. Evaluate the quadratic via its
  // factored difference.
  W delta = 0;
  for (int i = 48; i < 51; i++)
    delta += (eval(i) - eval(i + 3)) * (eval(i) + eval(i + 3));
  if (delta)
    return;
  array<W, 24> l, r;
  for (int j = 0; j < 24; j++) {
    l[j] = eval(j);
    r[j] = eval(24 + j);
  }
  sort(l.begin(), l.end());
  sort(r.begin(), r.end());
  if (l != r)
    return;
  array<pair<W, W>, 3> b, c;
  for (int j = 0; j < 3; j++) {
    W q = eval(54 + j);
    if (q < 0)
      q = -q;
    b[j] = {eval(48 + j), q};
    c[j] = {eval(51 + j), q};
  }
  sort(b.begin(), b.end());
  sort(c.begin(), c.end());
  if (b != c)
    throw runtime_error("unmatched");
  accepted++;
}
void run(const Table &a, int m, int end, unsigned busy, I scale) {
  visits++;
  int u = 0;
  for (; u < m; u++)
    if (a.f[48][u] != a.f[51][u] || a.f[49][u] != a.f[52][u])
      break;
  if (u == m)
    return;
  if (!end) {
    // If both spectra agree identically there must be a fixed permutation
    // matching the diagonal entries and absolute off-diagonal entries.
    array<int, 3> p{0, 1, 2};
    do {
      bool ok = true;
      for (int i = 0; i < 3; i++) {
        bool pos = true, neg = true;
        for (int j = 0; j < m; j++) {
          if (a.f[48 + i][j] != a.f[51 + p[i]][j])
            ok = false;
          if (a.f[54 + i][j] != a.f[54 + p[i]][j])
            pos = false;
          if (a.f[54 + i][j] != -a.f[54 + p[i]][j])
            neg = false;
        }
        if (!pos && !neg)
          ok = false;
      }
      if (ok)
        return;
    } while (next_permutation(p.begin(), p.end()));
    throw runtime_error("flat");
  }
  const auto &l = a.f[end - 1];
  for (int j = 0; j < 24; j++)
    if (!(busy & (1u << j))) {
      if (equal(l, l + m, a.f[j + 24])) {
        run(a, m, end - 1, busy | (1u << j), scale);
        return;
      }
    }
  for (int j = 0; j < 24; j++)
    if (!(busy & (1u << j))) {
      I row[7];
      int last = -1;
      for (int i = 0; i < m; i++) {
        row[i] = l[i] - a.f[24 + j][i];
        if (row[i])
          last = i;
      }
      if (last < 0)
        throw runtime_error("no restriction");
      if (m == 2) {
        terminal(a, row[1], -row[0], scale);
        continue;
      }
      Table t;
      for (int i = 0; i < 57; i++) {
        for (int j = 0, v = 0; j < m; j++)
          if (j != last) {
            W value = W(row[last]) * a.f[i][j] - W(row[j]) * a.f[i][last];
            if (value % scale)
              throw runtime_error("normalization");
            value /= scale;
            if (value < INT64_MIN || value > INT64_MAX)
              throw runtime_error("width");
            t.f[i][v++] = I(value);
          }
      }
      run(t, m - 1, end - 1, busy | (1u << j), row[last]);
    }
}
int main() {
  Table a;
  init(a);
  run(a, 7, 24, 0, 1);
  cout << "Table replay: " << visits << " nodes, " << trials
       << " final rays, " << accepted << " matching rays.\n";
}
