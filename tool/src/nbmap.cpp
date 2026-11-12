// nbmap: minimizer-seeded read mapper for paired Illumina reads and single-end long reads.
//
// Index: (w,k) minimizers of the forward reference, bucketed by hash prefix.
// Seeds: minimizers of each read and of its reverse complement, looked up in the index.
// Chains: minimap2-style DP over sorted anchors, with a gap cost on diagonal drift.
// Short reads: banded local Smith-Waterman around every good chain; pairs are chosen by
//   summed alignment score with an insert-size window; a mate that has no consistent
//   partner is rescued by Smith-Waterman over the window the other mate predicts.
// Long reads: CIGAR built from chain anchors (no DP); MAPQ from the chain score ratio.
#include <algorithm>
#include <atomic>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <string>
#include <thread>
#include <vector>

#include <sys/types.h>

typedef uint64_t u64;
typedef uint32_t u32;
typedef int64_t i64;
typedef int32_t i32;

// Scoring: match +1, mismatch -4, gap of length n costs GO + n * GE.
static const i32 MA = 1, MI = -4, GO = 6, GE = 1;
static const i32 NEG = -(1 << 28);
static const i64 PAD = 1000;          // N bases between contigs in the global coordinate space
static const i32 UNPAIR_PEN = 17;     // score cost of a mate pair that is not a proper pair

[[noreturn]] static void die(const char* msg, const char* what) {
  fprintf(stderr, "nbmap: %s: %s\n", msg, what ? what : "");
  exit(1);
}

// ---------------------------------------------------------------- reference

struct Ref {
  std::vector<std::string> name;
  std::vector<i64> len, off;
  std::vector<uint8_t> seq;  // codes 0..3, 4 = N; contigs separated by PAD N bases
  u32 ctg_of(i64 g) const {
    auto it = std::upper_bound(off.begin(), off.end(), g);
    return (u32)(it - off.begin()) - 1;
  }
};

static inline uint8_t base_code(unsigned char c) {
  switch (c) {
    case 'A': case 'a': return 0;
    case 'C': case 'c': return 1;
    case 'G': case 'g': return 2;
    case 'T': case 't': return 3;
    default: return 4;
  }
}

static void load_ref(const char* path, Ref& R) {
  FILE* f = fopen(path, "rb");
  if (!f) die("cannot open reference", path);
  char* line = nullptr;
  size_t cap = 0;
  ssize_t n;
  while ((n = getline(&line, &cap, f)) > 0) {
    if (line[0] == '>') {
      std::string nm(line + 1, (size_t)(n - 1));
      size_t e = nm.find_first_of(" \t\r\n");
      if (e != std::string::npos) nm.resize(e);
      if (!R.seq.empty()) R.seq.insert(R.seq.end(), PAD, (uint8_t)4);
      R.name.push_back(nm);
      R.off.push_back((i64)R.seq.size());
      R.len.push_back(0);
    } else {
      if (R.name.empty()) die("sequence before the first header", path);
      for (ssize_t t = 0; t < n; t++) {
        unsigned char c = (unsigned char)line[t];
        if (c == '\n' || c == '\r' || c == ' ' || c == '\t') continue;
        R.seq.push_back(base_code(c));
        R.len.back()++;
      }
    }
  }
  free(line);
  fclose(f);
  if (R.name.empty()) die("reference has no contigs", path);
}

// ---------------------------------------------------------------- minimizers

static inline u64 hash64(u64 x) {
  x ^= x >> 33;
  x *= 0xff51afd7ed558ccdULL;
  x ^= x >> 33;
  x *= 0xc4ceb9fe1a85ec53ULL;
  x ^= x >> 33;
  return x;
}

// Calls emit(hash, end) for every minimizer of s[0..n). Bases >= 4 break k-mers.
template <class F>
static void minimizers(const uint8_t* s, i64 n, int k, int w, F&& emit) {
  const int cap = w + 1;
  std::vector<u64> hb(cap), pb(cap);
  int head = 0, cnt = 0;
  const u64 mask = (k >= 32) ? ~0ULL : ((1ULL << (2 * k)) - 1);
  u64 km = 0;
  int l = 0;
  u64 lastp = ~0ULL;
  for (i64 i = 0; i < n; i++) {
    int c = s[i];
    if (c > 3) {
      l = 0;
      cnt = 0;
      head = 0;
      continue;
    }
    km = ((km << 2) | (u64)c) & mask;
    l++;
    if (l < k) continue;
    u64 h = hash64(km);
    u64 p = (u64)i;
    while (cnt > 0 && hb[(head + cnt - 1) % cap] >= h) cnt--;
    hb[(head + cnt) % cap] = h;
    pb[(head + cnt) % cap] = p;
    cnt++;
    while (cnt > 0 && pb[head] + (u64)w <= p) {
      head = (head + 1) % cap;
      cnt--;
    }
    if (l >= k + w - 1 && cnt > 0 && pb[head] != lastp) {
      emit(hb[head], pb[head]);
      lastp = pb[head];
    }
  }
}

struct Index {
  int k = 0, w = 0, B = 0;
  u32 maxocc = 0;
  std::vector<u32> start;  // bucket offsets, size 2^B + 1
  std::vector<u64> ent;    // (low 32 bits of hash) << 32 | end position
};

static void build_index(const Ref& R, int k, int w, u32 maxocc, Index& I) {
  i64 n = (i64)R.seq.size();
  double est = (double)n * 2.0 / (w + 1) + 1;
  int B = 10;
  while ((double)(1ULL << B) < est) B++;
  I.k = k;
  I.w = w;
  I.B = B;
  I.maxocc = maxocc;
  size_t nb = (size_t)1 << B;
  I.start.assign(nb + 1, 0);
  minimizers(R.seq.data(), n, k, w, [&](u64 h, u64) { I.start[(h >> (64 - B)) + 1]++; });
  for (size_t b = 0; b < nb; b++) I.start[b + 1] += I.start[b];
  I.ent.resize(I.start[nb]);
  minimizers(R.seq.data(), n, k, w, [&](u64 h, u64 p) {
    size_t b = (size_t)(h >> (64 - B));
    I.ent[I.start[b]++] = ((u64)(u32)h << 32) | (u32)p;
  });
  for (size_t b = nb; b > 0; b--) I.start[b] = I.start[b - 1];
  I.start[0] = 0;
}

// ---------------------------------------------------------------- seeds and chains

struct Anchor {
  u32 r;    // global reference end position of the seed (inclusive)
  u32 q;    // end position of the seed in the oriented read
  u32 ctg;
};

struct ChainP {
  int k, maxgap, bw, H;
  double minscore;
  int minanch;
};

struct Chain {
  double score = 0;
  u32 ctg = 0;
  bool rev = false;
  std::vector<Anchor> a;  // sorted by reference position
};

static void gather(const Ref& R, const Index& I, const uint8_t* q, int L, std::vector<Anchor>& out) {
  out.clear();
  minimizers(q, L, I.k, I.w, [&](u64 h, u64 p) {
    size_t b = (size_t)(h >> (64 - I.B));
    u32 s = I.start[b], e = I.start[b + 1];
    if (s == e || e - s > I.maxocc) return;
    u32 hk = (u32)h;
    for (u32 t = s; t < e; t++) {
      u64 x = I.ent[t];
      if ((u32)(x >> 32) == hk) {
        u32 rp = (u32)x;
        out.push_back(Anchor{rp, (u32)p, R.ctg_of(rp)});
      }
    }
  });
}

struct ChainBuf {
  std::vector<double> f;
  std::vector<int> p;
  std::vector<char> used;
  std::vector<int> ord;
};

// Appends up to maxchains chains of anchors A (sorted in place) to out.
static void chain_anchors(std::vector<Anchor>& A, const ChainP& P, bool rev, int maxchains,
                          ChainBuf& cb, std::vector<Chain>& out) {
  std::sort(A.begin(), A.end(), [](const Anchor& x, const Anchor& y) {
    return x.r != y.r ? x.r < y.r : x.q < y.q;
  });
  const int n = (int)A.size();
  if (n == 0) return;
  cb.f.assign(n, 0.0);
  cb.p.assign(n, -1);
  cb.used.assign(n, 0);
  for (int i = 0; i < n; i++) {
    double best = P.k;
    int bp = -1;
    for (int j = i - 1; j >= 0 && j >= i - P.H; j--) {
      if (A[j].ctg != A[i].ctg) break;
      i64 dr = (i64)A[i].r - (i64)A[j].r;
      if (dr > P.maxgap) break;
      if (dr <= 0) continue;
      i64 dq = (i64)A[i].q - (i64)A[j].q;
      if (dq <= 0 || dq > P.maxgap) continue;
      i64 diff = dr > dq ? dr - dq : dq - dr;
      if (diff > P.bw) continue;
      double gain = (double)std::min<i64>(std::min(dr, dq), P.k);
      double cost = diff ? 0.01 * P.k * (double)diff + 0.5 * std::log2((double)diff) : 0.0;
      double s = cb.f[j] + gain - cost;
      if (s > best) {
        best = s;
        bp = j;
      }
    }
    cb.f[i] = best;
    cb.p[i] = bp;
  }
  cb.ord.resize(n);
  for (int i = 0; i < n; i++) cb.ord[i] = i;
  std::sort(cb.ord.begin(), cb.ord.end(), [&](int x, int y) { return cb.f[x] > cb.f[y]; });
  int made = 0;
  for (int idx : cb.ord) {
    if (made >= maxchains) break;
    if (cb.used[idx]) continue;
    if (cb.f[idx] < P.minscore) break;
    Chain c;
    c.score = cb.f[idx];
    int j = idx;
    while (j >= 0 && !cb.used[j]) {
      cb.used[j] = 1;
      c.a.push_back(A[j]);
      j = cb.p[j];
    }
    if ((int)c.a.size() < P.minanch) continue;
    std::reverse(c.a.begin(), c.a.end());
    c.ctg = c.a[0].ctg;
    c.rev = rev;
    out.push_back(std::move(c));
    made++;
  }
}

// ---------------------------------------------------------------- alignments

struct Aln {
  u32 ctg = 0;
  i64 gs = 0, ge = 0;  // global reference span [gs, ge)
  int qs = 0, qe = 0;  // aligned part of the oriented read [qs, qe)
  bool rev = false;
  i32 as = 0;          // alignment score (or chain score for long reads)
  int nanch = 0;
  std::string cigar;   // with clips
};

struct SW {
  std::vector<uint8_t> R, tb;
  std::vector<i32> Hp, Hc, Fp, Fc;
  std::vector<char> ops;
};

// Banded local (Smith-Waterman, affine gaps) alignment of q against the reference.
// Diagonal d = refpos - qpos is limited to [B0, B0 + 2h]. Reference bases outside the
// contig of R[ctg] count as N.
static bool banded_sw(const uint8_t* q, int L, i64 B0, int h, const Ref& R, u32 ctg, SW& S, Aln& out) {
  const int W = 2 * h + 1;
  const int YL = L + W - 1;
  const i64 cs = R.off[ctg], cl = R.len[ctg];
  S.R.resize(YL);
  for (int y = 0; y < YL; y++) {
    i64 gp = B0 + y;
    S.R[y] = (gp >= cs && gp < cs + cl) ? R.seq[(size_t)gp] : (uint8_t)4;
  }
  S.Hp.assign(W, 0);
  S.Fp.assign(W, NEG);
  S.Hc.assign(W, 0);
  S.Fc.assign(W, NEG);
  S.tb.assign((size_t)L * W, 0);
  i32 best = 0;
  int bi = -1, bu = -1;
  for (int i = 0; i < L; i++) {
    const uint8_t qc = q[i];
    i32 Ec = NEG;
    uint8_t* tbr = &S.tb[(size_t)i * W];
    for (int u = 0; u < W; u++) {
      const uint8_t rc = S.R[i + u];
      const i32 s = (qc == rc && qc < 4) ? MA : MI;
      const i32 hd = S.Hp[u] + s;
      i32 fo = NEG, fe = NEG;
      if (i > 0 && u + 1 < W) {
        fo = S.Hp[u + 1] - (GO + GE);
        fe = S.Fp[u + 1] - GE;
      }
      const i32 F = std::max(fo, fe);
      uint8_t fl = (fe > fo) ? 8 : 0;
      i32 eo = NEG, ee = NEG;
      if (u > 0) {
        eo = S.Hc[u - 1] - (GO + GE);
        ee = Ec - GE;
      }
      const i32 E = std::max(eo, ee);
      if (ee > eo) fl |= 4;
      i32 H = hd;
      uint8_t src = 1;
      if (E > H) {
        H = E;
        src = 2;
      }
      if (F > H) {
        H = F;
        src = 3;
      }
      if (H <= 0) {
        H = 0;
        src = 0;
      }
      fl |= src;
      S.Hc[u] = H;
      S.Fc[u] = F;
      Ec = E;
      tbr[u] = fl;
      if (H > best) {
        best = H;
        bi = i;
        bu = u;
      }
    }
    std::swap(S.Hp, S.Hc);
    std::swap(S.Fp, S.Fc);
  }
  if (best <= 0) return false;

  // Traceback from the best cell. st: 0 = H, 1 = deletion (E), 2 = insertion (F).
  int i = bi, u = bu, st = 0;
  S.ops.clear();
  int qs = -1, qe = -1;
  i64 gs = 0, ge = 0;
  bool gset = false;
  while (i >= 0 && u >= 0 && u < W) {
    const uint8_t f = S.tb[(size_t)i * W + u];
    const i64 refg = (i64)i + B0 + u;
    if (st == 0) {
      const uint8_t src = f & 3;
      if (src == 0) break;
      if (src == 2) {
        st = 1;
        continue;
      }
      if (src == 3) {
        st = 2;
        continue;
      }
      S.ops.push_back('M');
    } else if (st == 1) {
      S.ops.push_back('D');
      st = (f & 4) ? 1 : 0;
    } else {
      S.ops.push_back('I');
      st = (f & 8) ? 2 : 0;
    }
    // Consumes-the-query bookkeeping for the op pushed above.
    const char op = S.ops.back();
    if (op == 'M' || op == 'I') {
      if (qe < 0) qe = i + 1;
      qs = i;
    }
    if (op == 'M' || op == 'D') {
      if (!gset) {
        ge = refg + 1;
        gset = true;
      }
      gs = refg;
    }
    if (op == 'M') {
      i--;
    } else if (op == 'D') {
      u--;
    } else {
      i--;
      u++;
    }
  }
  if (qe < 0 || !gset) return false;

  std::string cig;
  auto app = [&cig](int n, char c) {
    cig += std::to_string(n);
    cig += c;
  };
  if (qs > 0) app(qs, 'S');
  char prev = 0;
  int cnt = 0;
  for (int t = (int)S.ops.size() - 1; t >= 0; t--) {
    char c = S.ops[t];
    if (c == prev) {
      cnt++;
    } else {
      if (prev) app(cnt, prev);
      prev = c;
      cnt = 1;
    }
  }
  if (prev) app(cnt, prev);
  if (L - qe > 0) app(L - qe, 'S');

  out.ctg = ctg;
  out.gs = gs;
  out.ge = ge;
  out.qs = qs;
  out.qe = qe;
  out.as = best;
  out.cigar = std::move(cig);
  return true;
}

static void dedupe(std::vector<Aln>& v) {
  std::sort(v.begin(), v.end(), [](const Aln& x, const Aln& y) { return x.as > y.as; });
  std::vector<Aln> keep;
  for (auto& a : v) {
    bool dup = false;
    for (auto& k : keep) {
      if (k.ctg != a.ctg || k.rev != a.rev) continue;
      i64 ov = std::min(k.ge, a.ge) - std::max(k.gs, a.gs);
      i64 mn = std::min(k.ge - k.gs, a.ge - a.gs);
      if (ov > 0 && 2 * ov > mn) {
        dup = true;
        break;
      }
    }
    if (!dup) keep.push_back(std::move(a));
  }
  v.swap(keep);
}

// Run-length encodes ops (in forward order) into a CIGAR with soft clips.
static std::string make_cigar(const std::vector<char>& ops, int qs, int L, int qe) {
  std::string cig;
  auto app = [&cig](i64 n, char c) {
    cig += std::to_string(n);
    cig += c;
  };
  if (qs > 0) app(qs, 'S');
  char prev = 0;
  i64 cnt = 0;
  for (char c : ops) {
    if (c == prev) {
      cnt++;
    } else {
      if (prev) app(cnt, prev);
      prev = c;
      cnt = 1;
    }
  }
  if (prev) app(cnt, prev);
  if (L - qe > 0) app(L - qe, 'S');
  return cig;
}

// ---------------------------------------------------------------- per-thread state

struct Rd {
  std::string name;
  std::vector<uint8_t> f, rc;  // codes of the read and of its reverse complement
};

struct Ins {
  i64 lo, hi;  // outer fragment length window of a proper pair
};

struct Scratch {
  std::vector<Anchor> anch;
  ChainBuf cb;
  std::vector<Chain> chains;
  SW sw;
  std::vector<Aln> c1, c2;
};

struct Worker {
  Scratch S;
  std::string out;
  std::vector<i64> inserts;
};

// ---------------------------------------------------------------- short reads

static void short_cands(const Ref& R, const Index& I, const ChainP& P, const Rd& rd, Scratch& S,
                        std::vector<Aln>& out) {
  const int L = (int)rd.f.size();
  out.clear();
  S.chains.clear();
  for (int o = 0; o < 2; o++) {
    const uint8_t* q = o ? rd.rc.data() : rd.f.data();
    gather(R, I, q, L, S.anch);
    chain_anchors(S.anch, P, o == 1, 16, S.cb, S.chains);
  }
  if (S.chains.empty()) return;
  double top = 0;
  for (auto& c : S.chains) top = std::max(top, c.score);
  std::sort(S.chains.begin(), S.chains.end(),
            [](const Chain& x, const Chain& y) { return x.score > y.score; });
  int n = 0;
  for (auto& c : S.chains) {
    if (c.score < 0.5 * top || n >= 16) break;
    n++;
    i64 dmin = INT64_MAX, dmax = INT64_MIN;
    for (auto& a : c.a) {
      i64 d = (i64)a.r - (i64)a.q;
      dmin = std::min(dmin, d);
      dmax = std::max(dmax, d);
    }
    i64 cen = dmin + (dmax - dmin) / 2;
    int h = (int)std::min<i64>((dmax - dmin) / 2 + 16, 100);
    const uint8_t* q = c.rev ? rd.rc.data() : rd.f.data();
    Aln a;
    if (banded_sw(q, L, cen - h, h, R, c.ctg, S.sw, a)) {
      a.rev = c.rev;
      a.nanch = (int)c.a.size();
      out.push_back(std::move(a));
    }
  }
  dedupe(out);
}

// Adds to dst the best Smith-Waterman placement of mate (on the strand opposite to anchor)
// inside the fragment window that anchor predicts.
static void rescue_into(const Ref& R, Scratch& S, const Aln& anchor, const Rd& mate, const Ins& ins,
                        std::vector<Aln>& dst) {
  const int L = (int)mate.f.size();
  const uint8_t* q = anchor.rev ? mate.f.data() : mate.rc.data();
  const i64 cs = R.off[anchor.ctg], ce = cs + R.len[anchor.ctg];
  const i64 lo = std::max(cs, anchor.gs - ins.hi);
  const i64 hi = std::min(ce, anchor.ge + ins.hi);
  if (hi - lo < L / 2) return;
  const i64 B0 = lo - L;
  const int h = (int)((hi - B0 + 1) / 2) + 1;
  Aln a;
  if (banded_sw(q, L, B0, h, R, anchor.ctg, S.sw, a)) {
    a.rev = !anchor.rev;
    a.nanch = 0;
    dst.push_back(std::move(a));
  }
}

static bool consistent(const Aln& a, const Aln& b, const Ins& ins) {
  if (a.ctg != b.ctg || a.rev == b.rev) return false;
  const Aln& p = a.rev ? b : a;
  const Aln& m = a.rev ? a : b;
  if (p.gs > m.ge) return false;
  i64 s = std::min(a.gs, b.gs), e = std::max(a.ge, b.ge);
  i64 d = e - s;
  return d >= ins.lo && d <= ins.hi;
}

static int mapq_of(i64 diff, i64 as, int L) {
  i64 m = diff * 3;
  i64 cap = (60 * as) / std::max(1, L);
  if (m > cap) m = cap;
  if (m > 60) m = 60;
  if (m < 0) m = 0;
  return (int)m;
}

static void app_u(std::string& o, i64 v) {
  char b[24];
  int n = snprintf(b, sizeof b, "%lld", (long long)v);
  o.append(b, n);
}

// One SAM record. mate: 0 single-end, 1 first mate, 2 second mate. a is this read's
// alignment (null if unmapped); m is the mate's alignment (null if not known or unmapped).
static void emit_rec(std::string& o, const Ref& R, const std::string& name, int mate, const Aln* a,
                     const Aln* m, int mq, bool proper, i64 tlen) {
  int flag = 0;
  if (mate) flag |= 1 | (mate == 1 ? 0x40 : 0x80);
  if (!a) flag |= 4;
  else if (a->rev) flag |= 0x10;
  if (mate) {
    if (!m) flag |= 8;
    else if (m->rev) flag |= 0x20;
  }
  if (proper) flag |= 2;
  o += name;
  o += '\t';
  app_u(o, flag);
  o += '\t';
  const Aln* p = a ? a : m;
  if (!p) {
    o += "*\t0\t0\t*\t*\t0\t0\t*\t*\n";
    return;
  }
  o += R.name[p->ctg];
  o += '\t';
  app_u(o, p->gs - R.off[p->ctg] + 1);
  o += '\t';
  app_u(o, a ? mq : 0);
  o += '\t';
  if (a) o += a->cigar;
  else o += '*';
  o += '\t';
  if (m) {
    if (!a || m->ctg == a->ctg) o += '=';
    else o += R.name[m->ctg];
    o += '\t';
    app_u(o, m->gs - R.off[m->ctg] + 1);
    o += '\t';
    app_u(o, a ? tlen : 0);
  } else {
    o += "*\t0\t0";
  }
  o += "\t*\t*\n";
}

static void map_pair(const Ref& R, const Index& I, const ChainP& P, const Ins& ins, const Rd& r1,
                     const Rd& r2, Worker& W) {
  Scratch& S = W.S;
  std::vector<Aln>& c1 = S.c1;
  std::vector<Aln>& c2 = S.c2;
  short_cands(R, I, P, r1, S, c1);
  short_cands(R, I, P, r2, S, c2);
  const int L1 = (int)r1.f.size(), L2 = (int)r2.f.size();

  bool any = false;
  for (auto& a : c1) {
    for (auto& b : c2) {
      if (consistent(a, b, ins)) any = true;
    }
  }
  if (!any) {
    const bool h1 = !c1.empty(), h2 = !c2.empty();
    Aln a1, a2;
    if (h1) a1 = c1[0];
    if (h2) a2 = c2[0];
    if (h1 && 2 * a1.as >= L1) rescue_into(R, S, a1, r2, ins, c2);
    if (h2 && 2 * a2.as >= L2) rescue_into(R, S, a2, r1, ins, c1);
    dedupe(c1);
    dedupe(c2);
  }

  const int n1 = (int)c1.size(), n2 = (int)c2.size();
  if (n1 == 0 && n2 == 0) {
    emit_rec(W.out, R, r1.name, 1, nullptr, nullptr, 0, false, 0);
    emit_rec(W.out, R, r2.name, 2, nullptr, nullptr, 0, false, 0);
    return;
  }
  if (n1 == 0 || n2 == 0) {
    const bool first = n1 > 0;
    const std::vector<Aln>& c = first ? c1 : c2;
    const int L = first ? L1 : L2;
    const Aln& b = c[0];
    i64 diff = b.as - (c.size() > 1 ? c[1].as : 0);
    int mq = mapq_of(diff, b.as, L);
    emit_rec(W.out, R, first ? r1.name : r2.name, first ? 1 : 2, &b, nullptr, mq, false, 0);
    emit_rec(W.out, R, first ? r2.name : r1.name, first ? 2 : 1, nullptr, &b, 0, false, 0);
    return;
  }

  // Pair score matrix.
  std::vector<i32> sc((size_t)n1 * n2);
  std::vector<char> cons((size_t)n1 * n2);
  i32 best = NEG;
  int bi = 0, bj = 0;
  for (int i = 0; i < n1; i++) {
    for (int j = 0; j < n2; j++) {
      bool cs = consistent(c1[i], c2[j], ins);
      i32 s = c1[i].as + c2[j].as - (cs ? 0 : UNPAIR_PEN);
      sc[(size_t)i * n2 + j] = s;
      cons[(size_t)i * n2 + j] = cs;
      if (s > best) {
        best = s;
        bi = i;
        bj = j;
      }
    }
  }
  // Alternatives: best pair score for mate 1 without bi, and for mate 2 without bj.
  i32 alt1 = 0, alt2 = 0;
  bool has1 = false, has2 = false;
  for (int i = 0; i < n1; i++) {
    if (i == bi) continue;
    for (int j = 0; j < n2; j++) {
      if (!has1 || sc[(size_t)i * n2 + j] > alt1) alt1 = sc[(size_t)i * n2 + j];
      has1 = true;
    }
  }
  for (int j = 0; j < n2; j++) {
    if (j == bj) continue;
    for (int i = 0; i < n1; i++) {
      if (!has2 || sc[(size_t)i * n2 + j] > alt2) alt2 = sc[(size_t)i * n2 + j];
      has2 = true;
    }
  }
  const bool proper = cons[(size_t)bi * n2 + bj];
  const Aln& a = c1[bi];
  const Aln& b = c2[bj];
  i64 d1 = has1 ? best - alt1 : best;
  i64 d2 = has2 ? best - alt2 : best;
  int mq1 = mapq_of(d1, a.as, L1);
  int mq2 = mapq_of(d2, b.as, L2);
  i64 s0 = std::min(a.gs, b.gs), e0 = std::max(a.ge, b.ge);
  i64 tl = e0 - s0;
  if (proper && mq1 >= 30 && mq2 >= 30) W.inserts.push_back(tl);
  // Signed TLEN: positive on the leftmost mate.
  emit_rec(W.out, R, r1.name, 1, &a, &b, mq1, proper, a.gs == s0 ? tl : -tl);
  emit_rec(W.out, R, r2.name, 2, &b, &a, mq2, proper, b.gs == s0 ? tl : -tl);
}

// ---------------------------------------------------------------- long reads

static void chain_to_aln(const Chain& c, int k, int L, Aln& a) {
  a.ctg = c.ctg;
  a.rev = c.rev;
  a.nanch = (int)c.a.size();
  a.as = (i32)c.score;
  std::vector<char> ops;
  ops.reserve((size_t)L + 16);
  const Anchor& a0 = c.a[0];
  a.qs = (int)a0.q + 1 - k;
  a.gs = (i64)a0.r + 1 - k;
  ops.insert(ops.end(), k, 'M');
  for (size_t t = 1; t < c.a.size(); t++) {
    i64 dq = (i64)c.a[t].q - (i64)c.a[t - 1].q;
    i64 dr = (i64)c.a[t].r - (i64)c.a[t - 1].r;
    i64 m = std::min(dq, dr);
    ops.insert(ops.end(), (size_t)m, 'M');
    if (dq > dr) ops.insert(ops.end(), (size_t)(dq - dr), 'I');
    else if (dr > dq) ops.insert(ops.end(), (size_t)(dr - dq), 'D');
  }
  const Anchor& al = c.a.back();
  a.qe = (int)al.q + 1;
  a.ge = (i64)al.r + 1;
  a.cigar = make_cigar(ops, a.qs, L, a.qe);
}

static void map_long(const Ref& R, const Index& I, const ChainP& P, const Rd& rd, Worker& W) {
  Scratch& S = W.S;
  const int L = (int)rd.f.size();
  S.chains.clear();
  for (int o = 0; o < 2; o++) {
    gather(R, I, o ? rd.rc.data() : rd.f.data(), L, S.anch);
    chain_anchors(S.anch, P, o == 1, 60, S.cb, S.chains);
  }
  std::vector<Aln> cands;
  cands.reserve(S.chains.size());
  for (auto& c : S.chains) {
    Aln a;
    chain_to_aln(c, P.k, L, a);
    cands.push_back(std::move(a));
  }
  dedupe(cands);
  if (cands.size() > 5) cands.resize(5);
  if (cands.empty()) {
    emit_rec(W.out, R, rd.name, 0, nullptr, nullptr, 0, false, 0);
    return;
  }
  const Aln& b = cands[0];
  double s1 = (double)b.as;
  double s2 = cands.size() > 1 ? (double)cands[1].as : 0.0;
  double m = 60.0 * (1.0 - s2 / std::max(1.0, s1));
  if (b.nanch < 10) m *= b.nanch / 10.0;
  int mq = (int)std::max(0.0, std::min(60.0, m));
  emit_rec(W.out, R, rd.name, 0, &b, nullptr, mq, false, 0);
}

// ---------------------------------------------------------------- batches and I/O

struct Fastq {
  FILE* fp = nullptr;
  char* buf = nullptr;
  size_t cap = 0;
  void open(const std::string& path) {
    if (path.size() > 3 && path.compare(path.size() - 3, 3, ".gz") == 0) {
      // gzip if it is installed, else Python's gzip module (zlib headers are not available to C++).
      std::string cmd = system("command -v gzip > /dev/null 2>&1") == 0
                            ? "gzip -dc '" + path + "'"
                            : "python3 -I -c \"import gzip, shutil, sys; "
                              "shutil.copyfileobj(gzip.open(sys.argv[1], 'rb'), sys.stdout.buffer, 1 << 20)\" '" +
                                  path + "'";
      fp = popen(cmd.c_str(), "r");
    } else {
      fp = fopen(path.c_str(), "rb");
    }
    if (!fp) die("cannot open reads", path.c_str());
  }
  bool line(std::string& s) {
    ssize_t n = getline(&buf, &cap, fp);
    if (n < 0) return false;
    while (n > 0 && (buf[n - 1] == '\n' || buf[n - 1] == '\r')) n--;
    s.assign(buf, (size_t)n);
    return true;
  }
  bool next(Rd& r) {
    std::string h, s, p, q;
    if (!line(h)) return false;
    if (h.empty() || h[0] != '@') die("bad FASTQ header", h.c_str());
    if (!line(s) || !line(p) || !line(q)) die("truncated FASTQ record", h.c_str());
    size_t e = h.find_first_of(" \t");
    r.name = h.substr(1, e == std::string::npos ? std::string::npos : e - 1);
    if (r.name.size() > 2 && r.name[r.name.size() - 2] == '/' &&
        (r.name.back() == '1' || r.name.back() == '2'))
      r.name.resize(r.name.size() - 2);
    const size_t L = s.size();
    r.f.resize(L);
    r.rc.resize(L);
    for (size_t i = 0; i < L; i++) r.f[i] = base_code((unsigned char)s[i]);
    for (size_t i = 0; i < L; i++) {
      uint8_t c = r.f[L - 1 - i];
      r.rc[i] = c < 4 ? (uint8_t)(3 - c) : (uint8_t)4;
    }
    return true;
  }
};

static void run_batch(const Ref& R, const Index& I, const ChainP& P, const Ins& ins, bool paired,
                      const std::vector<Rd>& A, const std::vector<Rd>& B, int nth,
                      std::string& out, std::vector<i64>& inserts) {
  const size_t n = A.size();
  std::atomic<size_t> next(0);
  std::vector<Worker> ws((size_t)nth);
  std::vector<std::thread> th;
  for (int t = 0; t < nth; t++) {
    th.emplace_back([&, t]() {
      Worker& W = ws[(size_t)t];
      for (;;) {
        size_t i0 = next.fetch_add(64);
        if (i0 >= n) break;
        size_t i1 = std::min(n, i0 + 64);
        for (size_t i = i0; i < i1; i++) {
          if (paired) map_pair(R, I, P, ins, A[i], B[i], W);
          else map_long(R, I, P, A[i], W);
        }
      }
    });
  }
  for (auto& t : th) t.join();
  for (auto& W : ws) {
    out += W.out;
    inserts.insert(inserts.end(), W.inserts.begin(), W.inserts.end());
  }
}

static Ins calibrate(std::vector<i64>& v) {
  if (v.size() < 500) return Ins{50, 1500};
  std::sort(v.begin(), v.end());
  size_t n = v.size();
  i64 lo = v[(size_t)(0.0005 * n)], hi = v[std::min(n - 1, (size_t)(0.9995 * n))];
  return Ins{std::max<i64>(0, lo - 10), hi + 10};
}

static std::string dirname_of(const std::string& p) {
  size_t s = p.find_last_of('/');
  if (s == std::string::npos) return ".";
  if (s == 0) return "/";
  return p.substr(0, s);
}

int main(int argc, char** argv) {
  if (argc < 5) {
    fprintf(stderr, "usage: %s <ref.fa> <manifest.tsv> <out.sam> <threads>\n", argv[0]);
    return 1;
  }
  const std::string refp = argv[1], manp = argv[2], outp = argv[3];
  int nth = atoi(argv[4]);
  if (nth < 1) nth = 1;

  // Manifest: header, then one row with sample, tech and files.
  FILE* mf = fopen(manp.c_str(), "r");
  if (!mf) die("cannot open manifest", manp.c_str());
  char* line = nullptr;
  size_t cap = 0;
  std::string tech, files;
  bool first = true;
  while (getline(&line, &cap, mf) > 0) {
    std::string s(line);
    while (!s.empty() && (s.back() == '\n' || s.back() == '\r')) s.pop_back();
    if (s.empty()) continue;
    if (first) {
      first = false;
      continue;
    }
    size_t t1 = s.find('\t');
    size_t t2 = s.find('\t', t1 + 1);
    if (t1 == std::string::npos || t2 == std::string::npos) die("bad manifest row", s.c_str());
    tech = s.substr(t1 + 1, t2 - t1 - 1);
    files = s.substr(t2 + 1);
    break;
  }
  free(line);
  fclose(mf);
  if (tech.empty()) die("manifest has no data row", manp.c_str());
  std::string dir = dirname_of(manp);
  std::vector<std::string> paths;
  {
    size_t st = 0;
    while (st <= files.size()) {
      size_t c = files.find(',', st);
      std::string p = files.substr(st, c == std::string::npos ? std::string::npos : c - st);
      if (!p.empty()) paths.push_back(p[0] == '/' ? p : dir + "/" + p);
      if (c == std::string::npos) break;
      st = c + 1;
    }
  }
  const bool paired = (tech == "illumina");
  if (paired && paths.size() < 2) die("illumina manifest needs two files", manp.c_str());
  if (!paired && paths.empty()) die("manifest names no reads", manp.c_str());

  Ref R;
  load_ref(refp.c_str(), R);

  ChainP P;
  Index I;
  if (paired) {
    P = ChainP{17, 500, 50, 30, 17.0, 1};
    build_index(R, 17, 7, 200, I);
  } else if (tech == "ont") {
    P = ChainP{15, 5000, 500, 50, 40.0, 2};
    build_index(R, 15, 10, 500, I);
  } else {
    P = ChainP{19, 5000, 500, 50, 40.0, 2};
    build_index(R, 19, 10, 500, I);
  }

  FILE* of = fopen(outp.c_str(), "w");
  if (!of) die("cannot open output", outp.c_str());
  {
    std::string h = "@HD\tVN:1.6\tSO:unsorted\n";
    for (size_t c = 0; c < R.name.size(); c++) {
      h += "@SQ\tSN:" + R.name[c] + "\tLN:" + std::to_string(R.len[c]) + "\n";
    }
    h += "@PG\tID:nbmap\tPN:nbmap\n";
    fwrite(h.data(), 1, h.size(), of);
  }

  Fastq F1, F2;
  F1.open(paths[0]);
  if (paired) F2.open(paths[1]);

  Ins ins{0, 1500};
  bool calibrated = !paired;
  const size_t BATCH = paired ? 20000 : 4000;
  for (;;) {
    std::vector<Rd> A, B;
    Rd r;
    while (A.size() < BATCH && F1.next(r)) A.push_back(r);
    if (paired) {
      while (B.size() < A.size() && F2.next(r)) B.push_back(r);
      if (B.size() != A.size()) die("mate files differ in length", "");
    }
    if (A.empty()) break;
    std::string out;
    std::vector<i64> ins_list;
    if (!calibrated) {
      run_batch(R, I, P, ins, paired, A, B, nth, out, ins_list);
      ins = calibrate(ins_list);
      calibrated = true;
      fprintf(stderr, "nbmap: insert window [%lld, %lld]\n", (long long)ins.lo, (long long)ins.hi);
      out.clear();
      ins_list.clear();
    }
    run_batch(R, I, P, ins, paired, A, B, nth, out, ins_list);
    fwrite(out.data(), 1, out.size(), of);
  }
  fclose(of);
  return 0;
}
