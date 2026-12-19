// Exhaust all real collisions after the [111] multiset fixes the off-diagonal
// orbit. Compile with -fsanitize=undefined -fno-sanitize-recover=all.
#include <algorithm>
#include <array>
#include <cstdint>
#include <iostream>
#include <limits>
#include <stdexcept>
using namespace std;
using Z = int64_t;
using Row = array<Z, 7>;
using Lines = array<Row, 24>;
Lines left_rows{}, right_rows{};
array<array<Row, 5>, 24> rel{};
uint64_t counts[8], checked, forced, skips;
Z dotprod(const Row &a, const Row &b) {
  Z s = 0;
  for (int i = 0; i < 7; i++)
    s += a[i] * b[i];
  return s;
}
// State: p0,p1,r0,r1,q0,q1,q2. Last diagonal entry is minus the other two.
void put(Row &v, int i, int offset, int c) {
  if (i < 2)
    v[offset + i] += c;
  else {
    v[offset] -= c;
    v[offset + 1] -= c;
  }
}
void setup(array<int, 3> a) {
  array<int, 3> p{0, 1, 2};
  int n = 0;
  do {
    for (int s : {1, -1})
      for (int t : {1, -1}) {
        int signs[3] = {s, t, s * t};
        int j = n / 4 + (n % 4) * 6;
        for (int i = 0; i < 3; i++) {
          put(left_rows[j], p[i], 0, a[i] * a[i]);
          put(right_rows[j], p[i], 2, a[i] * a[i]);
          left_rows[j][4 + p[i]] = right_rows[j][4 + p[i]] =
              signs[i] * a[(i + 1) % 3] * a[(i + 2) % 3];
          if (i < 2) {
            put(rel[n][i], p[i], 0, 1);
            put(rel[n][i], i, 2, -1);
          }
          rel[n][i + 2][4 + p[i]] += signs[i];
          rel[n][i + 2][4 + i]--;
        }
        n++;
      }
  } while (next_permutation(p.begin(), p.end()));
}
template <int k> using Basis = array<Row, k>;
template <int k> bool equivalent(const Basis<k> &basis) {
  for (const auto &g : rel) {
    bool ok = true;
    for (auto &r : g) {
      for (auto &v : basis)
        if (dotprod(v, r)) {
          ok = false;
          break;
        }
      if (!ok)
        break;
    }
    if (ok)
      return true;
  }
  return false;
}
// A one-dimensional real solution space needs just one nonzero representative.
void finish(Row v) {
  auto norm = [&](int i) -> __int128 {
    __int128 p = v[i], q = v[i + 1];
    return p * p + q * q + p * q;
  };
  if (v == Row{})
    throw runtime_error("zero line");
  checked++;
  if (norm(0) != norm(2))
    return;
  array<Z, 24> a, b;
  for (int i = 0; i < 24; i++) {
    a[i] = dotprod(v, left_rows[i]);
    b[i] = dotprod(v, right_rows[i]);
  }
  sort(a.begin(), a.end());
  sort(b.begin(), b.end());
  if (a != b)
    return;
  if (!equivalent<1>({v})) {
    for (Z x : v)
      cout << x << " ";
    cout << endl;
    throw runtime_error("inequivalent line");
  }
  forced++;
}
template <int k> void visit(const Basis<k> &B, Z div, int d, unsigned mask) {
  counts[k]++;
  if (k <= 5) {
    bool same = true;
    for (auto &v : B)
      if (v[0] != v[2] || v[1] != v[3]) {
        same = false;
        break;
      }
    if (same)
      return;
  }
  while (d < 24) {
    // Identical functions on the subspace cancel before sorting.
    array<Z, k> l;
    for (int i = 0; i < k; i++)
      l[i] = dotprod(B[i], left_rows[d]);
    array<array<Z, k>, 24> diff;
    bool skip = false;
    for (int j = 0; j < 24; j++)
      if (mask >> j & 1u) {
        bool zero = true;
        for (int i = 0; i < k; i++) {
          diff[j][i] = l[i] - dotprod(B[i], right_rows[j]);
          if (diff[j][i])
            zero = false;
        }
        if (zero) {
          d++;
          mask ^= 1u << j;
          skips++;
          skip = true;
          break;
        }
      }
    if (skip)
      continue;
    for (int j = 0; j < 24; j++)
      if (mask >> j & 1u) {
        const auto &a = diff[j];
        if constexpr (k == 2) {
          Row z;
          for (int i = 0; i < 7; i++) {
            __int128 tmp = __int128(a[0]) * B[1][i] - __int128(a[1]) * B[0][i];
            if (tmp % div)
              throw runtime_error("line");
            tmp /= div;
            if (tmp < numeric_limits<Z>::min() ||
                tmp > numeric_limits<Z>::max())
              throw runtime_error("range");
            z[i] = static_cast<Z>(tmp);
          }
          finish(z);
        } else {
          // Restrict to the kernel of the nonzero difference; div is a common
          // scale.
          int p = 0;
          while (p < k && !a[p])
            p++;
          if (p == k)
            throw runtime_error("zero pivot");
          Basis<k - 1> next;
          for (int i = 0, u = 0; i < k; i++)
            if (i != p) {
              for (int w = 0; w < 7; w++) {
                Z value = a[p] * B[i][w] - a[i] * B[p][w];
                if (value % div)
                  throw runtime_error("division");
                next[u][w] = value / div;
              }
              u++;
            }
          visit<k - 1>(next, a[p], d + 1, mask ^ (1u << j));
        }
      }
    return;
  }
  if (!equivalent<k>(B))
    throw runtime_error("inequivalent subspace");
}
int main() {
  setup({6, 3, 1});
  Basis<7> b{};
  for (int i = 0; i < 7; i++)
    b[i][i] = 1;
  visit<7>(b, 1, 0, (1u << 24) - 1);
  for (int i = 7; i >= 2; i--)
    cout << i << " free: " << counts[i] << " nodes\n";
  cout << checked << " lines, " << forced << " orbit matches, " << skips
       << " cancellations\n";
}
