// Minimal self-contained BGZF (gzip) reader with an original DEFLATE decoder.
// No external compression library is used: the benchmark image has no zlib headers.
#pragma once

#include <cstdint>
#include <cstdio>
#include <cstring>
#include <stdexcept>
#include <string>
#include <vector>

namespace vc {

class Error : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

// ---------------------------------------------------------------------------
// Bit reader: reads a raw DEFLATE bit stream, least significant bit first.
// ---------------------------------------------------------------------------
struct BitR {
  const uint8_t* p;
  size_t n;
  size_t pos;
  uint32_t buf;
  int cnt;

  BitR(const uint8_t* d, size_t len) : p(d), n(len), pos(0), buf(0), cnt(0) {}

  inline void fill() {
    while (cnt <= 24 && pos < n) {
      buf |= static_cast<uint32_t>(p[pos++]) << cnt;
      cnt += 8;
    }
  }
  inline uint32_t get(int need) {  // need <= 24
    if (cnt < need) fill();
    uint32_t v = buf & ((1u << need) - 1u);
    buf >>= need;
    cnt -= need;
    return v;
  }
  inline uint32_t peek(int need) {
    if (cnt < need) fill();
    return buf & ((1u << need) - 1u);
  }
  inline void drop(int need) {
    buf >>= need;
    cnt -= need;
  }
  inline void align() {
    int r = cnt & 7;
    if (r) drop(r);
  }
};

// ---------------------------------------------------------------------------
// Canonical Huffman decoder.  Codes shorter than or equal to FBITS are
// resolved with a direct lookup table; longer ones use a bit-by-bit scan.
// ---------------------------------------------------------------------------
struct Huff {
  static constexpr int FBITS = 9;
  static constexpr int FSIZE = 1 << FBITS;

  uint16_t sym[FSIZE];
  uint8_t len[FSIZE];
  uint16_t counts[16];
  std::vector<uint16_t> ord;

  void build(const uint8_t* lens, int n) {
    memset(counts, 0, sizeof(counts));
    for (int i = 0; i < n; i++) counts[lens[i]]++;
    counts[0] = 0;
    uint16_t offs[16];
    offs[1] = 0;
    for (int l = 1; l < 15; l++) offs[l + 1] = static_cast<uint16_t>(offs[l] + counts[l]);
    ord.assign(static_cast<size_t>(n), 0);
    for (int i = 0; i < n; i++)
      if (lens[i]) ord[offs[lens[i]]++] = static_cast<uint16_t>(i);

    // canonical code values, assigned in the standard order
    std::vector<uint16_t> codes(static_cast<size_t>(n), 0);
    uint16_t code = 0;
    size_t idx = 0;
    for (int l = 1; l <= 15; l++) {
      for (int k = 0; k < counts[l]; k++)
        codes[idx++] = static_cast<uint16_t>(code + k);
      code = static_cast<uint16_t>((code + counts[l]) << 1);
    }

    memset(len, 0, sizeof(len));
    idx = 0;
    for (int l = 1; l <= 15; l++) {
      for (int k = 0; k < counts[l]; k++, idx++) {
        if (l > FBITS) continue;  // resolved by the slow path
        uint16_t c = codes[idx];
        uint16_t rev = 0;
        for (int b = 0; b < l; b++) rev = static_cast<uint16_t>((rev << 1) | ((c >> b) & 1));
        for (uint32_t j = rev; j < FSIZE; j += (1u << l)) {
          len[j] = static_cast<uint8_t>(l);
          sym[j] = ord[idx];
        }
      }
    }
  }

  inline int decode(BitR& br) const {
    uint32_t v = br.peek(FBITS);
    uint8_t l = len[v];
    if (l) {
      br.drop(l);
      return sym[v];
    }
    int code = 0, first = 0, index = 0;
    for (int l2 = 1; l2 <= 15; l2++) {
      code |= static_cast<int>(br.get(1));
      int count = counts[l2];
      if (code - first < count) return ord[index + (code - first)];
      index += count;
      first += count;
      first <<= 1;
      code <<= 1;
    }
    throw Error("invalid huffman code");
  }
};

static const uint16_t kLenBase[29] = {3,  4,  5,  6,  7,  8,  9,  10,  11,  13,  15,  17,  19, 23, 27,
                                       31, 35, 43, 51, 59, 67, 83, 99, 115, 131, 163, 195, 227, 258};
static const uint8_t kLenExtra[29] = {0, 0, 0, 0, 0, 0, 0, 0, 1, 1, 1, 1, 2, 2, 2,
                                      2, 3, 3, 3, 3, 4, 4, 4, 4, 5, 5, 5, 5, 0};
static const uint16_t kDistBase[30] = {1,    2,    3,    4,    5,    7,     9,     13,    17,   25,
                                       33,   49,   65,   97,   129,  193,   257,   385,   513,  769,
                                       1025, 1537, 2049, 3073, 4097, 6145,  8193,  12289, 16385, 24577};
static const uint8_t kDistExtra[30] = {0, 0, 0,  0,  1,  1,  2,  2,  3,  3,  4,  4,  5,  5,  6,
                                        6, 7, 7,  8,  8,  9,  9, 10, 10, 11, 11, 12, 12, 13, 13};

struct Inflater {
  Huff lit, dist;
  bool fixed_ready = false;

  void build_fixed() {
    if (fixed_ready) return;
    uint8_t lens[288];
    for (int i = 0; i < 144; i++) lens[i] = 8;
    for (int i = 144; i < 256; i++) lens[i] = 9;
    for (int i = 256; i < 280; i++) lens[i] = 7;
    for (int i = 280; i < 288; i++) lens[i] = 8;
    lit.build(lens, 288);
    uint8_t dlens[30];
    for (int i = 0; i < 30; i++) dlens[i] = 5;
    dist.build(dlens, 30);
    fixed_ready = true;
  }

  // Inflates a raw DEFLATE stream.  `out_cap` bounds the output.
  size_t run(const uint8_t* in, size_t in_len, uint8_t* out, size_t out_cap) {
    BitR br(in, in_len);
    size_t op = 0;
    for (;;) {
      uint32_t bfinal = br.get(1);
      uint32_t btype = br.get(2);
      if (btype == 0) {
        br.align();
        uint32_t len = br.get(16);
        br.get(16);
        if (op + len > out_cap) throw Error("inflate: output overflow (stored)");
        for (uint32_t i = 0; i < len; i++) out[op++] = static_cast<uint8_t>(br.get(8));
      } else if (btype == 1) {
        build_fixed();
        op = block(br, out, op, out_cap);
      } else if (btype == 2) {
        uint32_t hlit = br.get(5) + 257;
        uint32_t hdist = br.get(5) + 1;
        uint32_t hclen = br.get(4) + 4;
        static const int kOrder[19] = {16, 17, 18, 0, 8,  7, 9,  6, 10, 5,
                                       11, 4,  12, 3, 13, 2, 14, 1, 15};
        uint8_t clens[19];
        memset(clens, 0, sizeof(clens));
        for (uint32_t i = 0; i < hclen; i++) clens[kOrder[i]] = static_cast<uint8_t>(br.get(3));
        Huff cl;
        cl.build(clens, 19);
        std::vector<uint8_t> lens(hlit + hdist, 0);
        uint32_t i = 0;
        while (i < hlit + hdist) {
          int sym = cl.decode(br);
          if (sym < 16) {
            lens[i++] = static_cast<uint8_t>(sym);
          } else if (sym == 16) {
            if (i == 0) throw Error("inflate: repeat with no previous length");
            uint8_t prev = lens[i - 1];
            uint32_t rep = 3 + br.get(2);
            while (rep-- && i < hlit + hdist) lens[i++] = prev;
          } else if (sym == 17) {
            uint32_t rep = 3 + br.get(3);
            while (rep-- && i < hlit + hdist) lens[i++] = 0;
          } else {
            uint32_t rep = 11 + br.get(7);
            while (rep-- && i < hlit + hdist) lens[i++] = 0;
          }
        }
        lit.build(lens.data(), static_cast<int>(hlit));
        dist.build(lens.data() + hlit, static_cast<int>(hdist));
        op = block(br, out, op, out_cap);
      } else {
        throw Error("inflate: bad block type");
      }
      if (bfinal) break;
    }
    return op;
  }

  size_t block(BitR& br, uint8_t* out, size_t op, size_t out_cap) {
    for (;;) {
      int s = lit.decode(br);
      if (s < 256) {
        if (op >= out_cap) throw Error("inflate: output overflow");
        out[op++] = static_cast<uint8_t>(s);
      } else if (s == 256) {
        return op;
      } else {
        s -= 257;
        if (s >= 29) throw Error("inflate: bad length code");
        int length = kLenBase[s] + static_cast<int>(br.get(kLenExtra[s]));
        int ds = dist.decode(br);
        if (ds >= 30) throw Error("inflate: bad distance code");
        int d = kDistBase[ds] + static_cast<int>(br.get(kDistExtra[ds]));
        if (static_cast<size_t>(d) > op) throw Error("inflate: distance too far");
        if (op + length > out_cap) throw Error("inflate: output overflow");
        uint8_t* dst = out + op;
        const uint8_t* src = out + op - d;
        for (int i = 0; i < length; i++) dst[i] = src[i];
        op += length;
      }
    }
  }
};

// ---------------------------------------------------------------------------
// BGZF block reader.  Each block is an independent gzip member.
// ---------------------------------------------------------------------------
class BgzfReader {
 public:
  explicit BgzfReader(const std::string& path) : f_(std::fopen(path.c_str(), "rb")) {
    if (!f_) throw Error("cannot open " + path);
    buf_.resize(1 << 20);
  }
  ~BgzfReader() {
    if (f_) std::fclose(f_);
  }
  BgzfReader(const BgzfReader&) = delete;
  BgzfReader& operator=(const BgzfReader&) = delete;

  // Reads the next block into `out`; returns false at end of file.
  bool next_block(std::vector<uint8_t>& out) {
    if (!ensure(18)) return false;
    const uint8_t* h = buf_.data() + pos_;
    if (h[0] != 0x1f || h[1] != 0x8b || h[2] != 8) throw Error("not a gzip member");
    uint8_t flg = h[3];
    size_t p = 10;
    uint32_t bsize = 0;
    if (flg & 4) {
      uint32_t xlen = static_cast<uint32_t>(h[10]) | (static_cast<uint32_t>(h[11]) << 8);
      size_t q = 12, end = 12 + xlen;
      while (q + 4 <= end) {
        uint8_t si1 = h[q], si2 = h[q + 1];
        uint32_t slen = static_cast<uint32_t>(h[q + 2]) | (static_cast<uint32_t>(h[q + 3]) << 8);
        if (si1 == 'B' && si2 == 'C' && slen == 2) {
          bsize = static_cast<uint32_t>(h[q + 4]) | (static_cast<uint32_t>(h[q + 5]) << 8);
          break;
        }
        q += 4 + slen;
      }
      p = 12 + xlen;
    }
    if (flg & 8) {
      while (p < len_ - pos_ && h[p]) p++;
      p++;
    }
    if (flg & 16) {
      while (p < len_ - pos_ && h[p]) p++;
      p++;
    }
    if (flg & 2) p += 2;
    if (!bsize) throw Error("gzip member without BGZF size field");
    size_t block_size = bsize + 1;
    if (!ensure(block_size)) throw Error("truncated BGZF block");
    const uint8_t* blk = buf_.data() + pos_;
    size_t deflate_len = block_size - 8 - p;
    uint32_t isize = static_cast<uint32_t>(blk[block_size - 4]) |
                     (static_cast<uint32_t>(blk[block_size - 3]) << 8) |
                     (static_cast<uint32_t>(blk[block_size - 2]) << 16) |
                     (static_cast<uint32_t>(blk[block_size - 1]) << 24);
    out.resize(isize);
    size_t got = inflater_.run(blk + p, deflate_len, out.data(), isize);
    if (got != isize) throw Error("BGZF block size mismatch");
    pos_ += block_size;
    return true;
  }

 private:
  bool ensure(size_t need) {
    if (len_ - pos_ >= need) return true;
    if (pos_ > 0) {
      std::memmove(buf_.data(), buf_.data() + pos_, len_ - pos_);
      len_ -= pos_;
      pos_ = 0;
    }
    while (len_ < need) {
      size_t r = std::fread(buf_.data() + len_, 1, buf_.size() - len_, f_);
      if (r == 0) {
        return len_ >= need;
      }
      len_ += r;
    }
    return true;
  }

  FILE* f_;
  std::vector<uint8_t> buf_;
  size_t pos_ = 0, len_ = 0;
  Inflater inflater_;
};

}  // namespace vc
