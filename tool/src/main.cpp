// KestrelCall - an original diploid germline SNV / short indel caller.
//
// Pipeline
//   1. read the reference FASTA (single contig)
//   2. stream the BGZF/BAM file, decode records
//   3. walk the genome in tiles; per tile accumulate per-position base
//      evidence, collect indel events, genotype SNVs and indels
//   4. emit a sorted VCF
//
// The caller uses a per-read error model that folds the reported base
// quality and the mapping quality into a per-read error probability and
// computes exact genotype likelihoods from separable sufficient statistics.

#include "gz.h"

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <deque>
#include <map>
#include <string>
#include <vector>

using namespace vc;

namespace {

constexpr int64_t kTile = 1 << 18;  // 262144 bp per tile
constexpr int kMaxQual = 93;

// ---------------------------------------------------------------------------
// small helpers
// ---------------------------------------------------------------------------
// BAM packs bases with the 4 bit codes of "=ACMGRSVTWYHKDBN":
//   1=A 2=C 4=G 8=T, every other code is ambiguous.
inline int base_index(uint8_t nib) {
  switch (nib) {
    case 1: return 0;  // A
    case 2: return 1;  // C
    case 4: return 2;  // G
    case 8: return 3;  // T
    default: return 4;  // N or ambiguous
  }
}

inline char base_char(int i) { return "ACGT"[i]; }

// index of an upper case reference character
inline int ref_base_index(char c) {
  switch (c) {
    case 'A': return 0;
    case 'C': return 1;
    case 'G': return 2;
    case 'T': return 3;
    default: return 4;
  }
}

std::string read_fasta(const std::string& path, int64_t* out_len) {
  FILE* f = std::fopen(path.c_str(), "rb");
  if (!f) throw Error("cannot open reference " + path);
  std::string seq;
  seq.reserve(1 << 26);
  std::vector<char> buf(1 << 20);
  bool in_record = false;
  bool first_record = true;
  size_t n;
  while ((n = std::fread(buf.data(), 1, buf.size(), f)) > 0) {
    size_t i = 0;
    while (i < n) {
      if (!in_record) {
        // look for '>'
        while (i < n && buf[i] != '>') i++;
        if (i >= n) break;
        in_record = true;
        i++;
        // skip the header line
        while (i < n && buf[i] != '\n') i++;
        if (i < n) i++;
        continue;
      }
      // sequence characters until the next '>'
      while (i < n && buf[i] != '>') {
        char c = buf[i++];
        if (c == '\n' || c == '\r' || c == ' ' || c == '\t') continue;
        seq.push_back(c);
      }
      if (i < n) {
        in_record = false;
        first_record = false;
        // the '>' is handled on the next iteration
        continue;
      }
    }
    (void)first_record;
  }
  std::fclose(f);
  for (char& c : seq) {
    if (c >= 'a' && c <= 'z') c = static_cast<char>(c - 'a' + 'A');
  }
  *out_len = static_cast<int64_t>(seq.size());
  return seq;
}

// ---------------------------------------------------------------------------
// BAM stream
// ---------------------------------------------------------------------------
struct BamRecord {
  int32_t ref_id = -1;
  int32_t pos = -1;
  uint16_t n_cigar = 0;
  uint16_t flag = 0;
  uint8_t mapq = 0;
  int32_t l_seq = 0;
  const uint8_t* name = nullptr;
  const uint8_t* cigar = nullptr;
  const uint8_t* seq = nullptr;
  const uint8_t* qual = nullptr;
};

struct BamStream {
  BgzfReader gz;
  std::vector<uint8_t> acc;
  size_t pos = 0;
  std::string text;
  std::vector<std::string> ref_names;
  std::vector<int32_t> ref_lens;
  bool header_done = false;

  explicit BamStream(const std::string& path) : gz(path) {}

  void compact() {
    if (pos == 0) return;
    size_t rem = acc.size() - pos;
    if (rem) std::memmove(acc.data(), acc.data() + pos, rem);
    acc.resize(rem);
    pos = 0;
  }

  bool fill(size_t need) {
    if (acc.size() - pos >= need) return true;
    compact();
    std::vector<uint8_t> block;
    while (acc.size() < need) {
      if (!gz.next_block(block)) return false;
      acc.insert(acc.end(), block.begin(), block.end());
    }
    return true;
  }

  void read_header() {
    if (!fill(4)) throw Error("empty BAM");
    if (std::memcmp(acc.data() + pos, "BAM\1", 4) != 0) throw Error("not a BAM file");
    pos += 4;
    if (!fill(4)) throw Error("empty BAM");
    int32_t l_text;
    std::memcpy(&l_text, acc.data() + pos, 4);
    pos += 4;
    if (!fill(static_cast<size_t>(l_text))) throw Error("truncated BAM header");
    text.assign(reinterpret_cast<const char*>(acc.data() + pos), static_cast<size_t>(l_text));
    pos += l_text;
    if (!fill(4)) throw Error("truncated BAM header");
    int32_t n_ref;
    std::memcpy(&n_ref, acc.data() + pos, 4);
    pos += 4;
    for (int i = 0; i < n_ref; i++) {
      if (!fill(4)) throw Error("truncated BAM header");
      int32_t l_name;
      std::memcpy(&l_name, acc.data() + pos, 4);
      pos += 4;
      if (!fill(static_cast<size_t>(l_name) + 4)) throw Error("truncated BAM header");
      std::string nm(reinterpret_cast<const char*>(acc.data() + pos), static_cast<size_t>(l_name - 1));
      pos += l_name;
      int32_t l_ref;
      std::memcpy(&l_ref, acc.data() + pos, 4);
      pos += 4;
      ref_names.push_back(nm);
      ref_lens.push_back(l_ref);
    }
    header_done = true;
  }

  // Fetches the next record; returns false at the end of the file.
  bool next(BamRecord* rec) {
    if (!fill(4)) return false;
    int32_t block_size;
    std::memcpy(&block_size, acc.data() + pos, 4);
    if (block_size < 32) throw Error("corrupt BAM record");
    if (!fill(static_cast<size_t>(block_size) + 4)) throw Error("truncated BAM record");
    const uint8_t* p = acc.data() + pos + 4;
    std::memcpy(&rec->ref_id, p + 0, 4);
    std::memcpy(&rec->pos, p + 4, 4);
    uint8_t l_read_name = p[8];
    rec->mapq = p[9];
    uint16_t n_cigar;
    std::memcpy(&n_cigar, p + 12, 2);
    rec->n_cigar = n_cigar;
    std::memcpy(&rec->flag, p + 14, 2);
    std::memcpy(&rec->l_seq, p + 16, 4);
    rec->name = p + 32;
    rec->cigar = rec->name + l_read_name;
    rec->seq = rec->cigar + 4 * static_cast<size_t>(n_cigar);
    rec->qual = rec->seq + (static_cast<size_t>(rec->l_seq) + 1) / 2;
    pos += 4 + block_size;
    return true;
  }
};

// ---------------------------------------------------------------------------
// active read storage
// ---------------------------------------------------------------------------
struct ReadRec {
  int32_t start = 0;
  int32_t end = 0;
  bool clip_start = false;   // alignment starts with a soft/hard clip
  bool clip_end = false;     // alignment ends with a soft/hard clip
  int32_t mapq = 0;
  uint32_t flag = 0;
  int32_t l_seq = 0;
  uint16_t n_cigar = 0;
  std::vector<uint32_t> cigar;
  std::vector<uint8_t> seq;
  std::vector<uint8_t> qual;
};

// ---------------------------------------------------------------------------
// indel candidate bookkeeping
// ---------------------------------------------------------------------------
struct SiteKey {
  int32_t anchor = 0;
  uint8_t type = 0;  // 0 = deletion, 1 = insertion
  int32_t len = 0;
  std::string ins;
  bool operator<(const SiteKey& o) const {
    if (anchor != o.anchor) return anchor < o.anchor;
    if (type != o.type) return type < o.type;
    if (len != o.len) return len < o.len;
    return ins < o.ins;
  }
};

struct SiteInfo {
  int32_t n_ref = 0;
  int32_t n_alt = 0;
  int32_t n_other = 0;
};

struct RawEvent {
  int32_t anchor = 0;   // 0-based reference position of the anchor base
  uint8_t type = 0;
  int32_t len = 0;
  std::string ins;
  int32_t aligned_before = 0;
  int32_t aligned_after = 0;
};

struct Call {
  int64_t pos = 0;   // 1-based VCF position
  std::string ref;
  std::vector<std::string> alts;
  std::string gt;
  double qual = 0;
  std::string info;
};

}  // namespace

// ---------------------------------------------------------------------------

int main(int argc, char** argv) {
  if (argc < 5) {
    std::fprintf(stderr, "usage: %s reads.bam ref.fa out.vcf [threads]\n", argv[0]);
    return 2;
  }
  const std::string bam_path = argv[1];
  const std::string ref_path = argv[2];
  const std::string out_path = argv[3];

  try {
    // ---- reference -------------------------------------------------------
    int64_t ref_len = 0;
    std::string ref = read_fasta(ref_path, &ref_len);
    if (ref_len == 0) throw Error("empty reference");
    std::string ref_name = "chr20";

    // ---- BAM header ------------------------------------------------------
    BamStream bam(bam_path);
    bam.read_header();

    // platform from the first @RG line carrying PL
    std::string platform = "ILLUMINA";
    {
      size_t at = 0;
      while (at < bam.text.size()) {
        size_t eol = bam.text.find('\n', at);
        if (eol == std::string::npos) eol = bam.text.size();
        std::string line = bam.text.substr(at, eol - at);
        at = eol + 1;
        if (line.compare(0, 3, "@RG") != 0) continue;
        size_t pl = line.find("PL:");
        if (pl == std::string::npos) continue;
        std::string val = line.substr(pl + 3);
        size_t stop = val.find_first_of("\t ");
        if (stop != std::string::npos) val = val.substr(0, stop);
        platform = val;
        break;
      }
    }
    bool is_ont = platform.find("ONT") != std::string::npos || platform.find("NANOPORE") != std::string::npos;
    bool is_pacbio = platform.find("PACBIO") != std::string::npos || platform.find("HIFI") != std::string::npos;
    bool is_long = is_ont || is_pacbio;

    // reference contig id in the BAM
    int32_t target_ref = -1;
    for (size_t i = 0; i < bam.ref_names.size(); i++) {
      if (bam.ref_names[i] == ref_name || bam.ref_names[i] == "chr20" ||
          bam.ref_names[i] == "20" || bam.ref_names[i] == "chr20_random") {
        target_ref = static_cast<int32_t>(i);
        break;
      }
    }
    if (target_ref < 0) {
      for (size_t i = 0; i < bam.ref_names.size(); i++) {
        if (bam.ref_lens[i] == static_cast<int32_t>(ref_len)) {
          target_ref = static_cast<int32_t>(i);
          break;
        }
      }
    }
    if (target_ref < 0) {
      std::fprintf(stderr, "[debug] nrefs=%zu first=%s\n", bam.ref_names.size(),
                   bam.ref_names.empty() ? "(none)" : bam.ref_names[0].c_str());
      for (size_t i = 0; i < bam.ref_names.size() && i < 5; i++)
        std::fprintf(stderr, "[debug] ref %zu = '%s' len %d\n", i, bam.ref_names[i].c_str(), bam.ref_lens[i]);
      throw Error("reference contig not found in BAM");
    }

    // ---- error model tables ---------------------------------------------
    // e_total(q, mapq) = 1 - (1 - 10^-q/10) * (1 - 10^-mapq/10)
    const int kMapqMax = 61;
    std::vector<float> t_log1m(static_cast<size_t>(kMaxQual + 1) * kMapqMax);
    std::vector<float> t_loge3(static_cast<size_t>(kMaxQual + 1) * kMapqMax);
    std::vector<float> t_loghet(static_cast<size_t>(kMaxQual + 1) * kMapqMax);
    for (int q = 1; q <= kMaxQual; q++) {
      double eb = std::pow(10.0, -q / 10.0);
      for (int m = 0; m < kMapqMax; m++) {
        double w = 1.0 - std::pow(10.0, -m / 10.0);
        if (w < 0.1) w = 0.1;
        double e = 1.0 - (1.0 - eb) * w;
        if (e > 0.999999) e = 0.999999;
        size_t idx = static_cast<size_t>(q) * kMapqMax + m;
        t_log1m[idx] = static_cast<float>(std::log(1.0 - e));
        t_loge3[idx] = static_cast<float>(std::log(e / 3.0));
        t_loghet[idx] = static_cast<float>(std::log((3.0 - 2.0 * e) / 6.0));
      }
    }

    // platform dependent parameters
    double e_indel = 0.0005;      // per read probability of a spurious indel call
    double e_place = 0.10;        // probability that a read's indel is not placed
    int min_alt_reads = 3;        // minimum supporting reads for a variant
    double min_gq = 20.0;         // minimum genotype quality
    int flank = 4;                // required aligned margin around a site
    int event_margin = 3;         // required aligned bases beside an indel event
    int clip_margin = 12;         // clipped ends this close to a site are ambiguous
    double prior_het = 1e-3;
    double prior_hom = 1e-5;
    double prior_multi = 1e-5;    // prior of a 1/2 multi-allelic genotype
    double balance_k = 0.0;       // weight of the allele balance penalty
    double min_post = 0.999;
    {
      auto envd = [](const char* k, double def) {
        const char* v = std::getenv(k);
        return v ? std::atof(v) : def;
      };
      auto envi = [](const char* k, int def) {
        const char* v = std::getenv(k);
        return v ? std::atoi(v) : def;
      };
      e_indel = envd("KC_E_INDEL", e_indel);
      e_place = envd("KC_E_PLACE", e_place);
      min_alt_reads = envi("KC_MIN_ALT", min_alt_reads);
      min_gq = envd("KC_MIN_GQ", min_gq);
      flank = envi("KC_FLANK", flank);
      event_margin = envi("KC_EVENT_MARGIN", event_margin);
      clip_margin = envi("KC_CLIP_MARGIN", clip_margin);
      prior_het = envd("KC_P_HET", prior_het);
      prior_hom = envd("KC_P_HOM", prior_hom);
      prior_multi = envd("KC_P_MULTI", prior_multi);
      balance_k = envd("KC_BAL_K", balance_k);
      min_post = envd("KC_MIN_POST", min_post);
    }
    int default_qual = 20;        // used when the BAM has no quality values
    if (is_ont) {
      e_indel = 0.02;
      min_alt_reads = 3;
      min_gq = 20.0;
      flank = 6;
      event_margin = 6;
      default_qual = 12;
    } else if (is_pacbio) {
      e_indel = 0.002;
      min_alt_reads = 3;
      min_gq = 20.0;
      flank = 5;
      event_margin = 5;
      default_qual = 20;
    }
    double log_prior_ref = std::log(1.0 - 2 * prior_het - prior_hom - prior_multi);
    double log_prior_het = std::log(prior_het);
    double log_prior_hom = std::log(prior_hom);
    double log_prior_multi = std::log(prior_multi);
    double log_e = std::log(e_indel);
    double log_1me = std::log(1.0 - e_indel);
    double log_half = std::log((1.0 - e_indel) * 0.5);
    double log_err_half = std::log(e_indel * 0.5);
    // Placement error model: a read that carries an indel may be aligned
    // without it (the aligner put the event somewhere else or clipped it).
    //   log_p_ref_01 : P(read shows REF | 0/1)
    //   log_p_a1_01  : P(read shows the alt | 0/1)
    //   log_p_ref_11 : P(read shows REF | 1/1)
    //   log_p_a1_11  : P(read shows the alt | 1/1)
    //   log_p_ref_12 : P(read shows REF | 1/2)
    //   log_p_a1_12  : P(read shows one of the two alts | 1/2)
    double log_p_ref_01 = std::log(0.5 * (1.0 - e_indel) + 0.5 * e_place);
    double log_p_a1_01 = std::log(0.5 * e_indel * 0.5 + 0.5 * (1.0 - e_place));
    double log_p_ref_11 = std::log(e_place);
    double log_p_a1_11 = std::log(1.0 - e_place);
    double log_p_ref_12 = std::log(e_place);
    double log_p_a1_12 = std::log(0.5 * (1.0 - e_place) + 0.5 * e_indel * 0.5);

    long dbg_pos = 0;
    {
      const char* dp = std::getenv("KC_DEBUG_POS");
      if (dp) dbg_pos = std::atol(dp);
    }
    // ---- per tile accumulators ------------------------------------------
    std::vector<uint16_t> cnt(static_cast<size_t>(kTile) * 4, 0);
    std::vector<float> s1(static_cast<size_t>(kTile) * 4, 0.0f);
    std::vector<float> s2(static_cast<size_t>(kTile) * 4, 0.0f);
    std::vector<float> s3(static_cast<size_t>(kTile) * 4, 0.0f);
    std::vector<uint64_t> dirty(static_cast<size_t>((kTile + 63) / 64), 0);

    // pending indel sites, ordered by anchor
    std::map<SiteKey, SiteInfo> pending;
    std::vector<Call> calls;

    std::deque<ReadRec> active;
    int64_t tile_start = 0;
    int64_t ref_pos = 0;  // next reference position to be filled by the reader
    bool eof = false;
    BamRecord rec;

    // reads buffered in the BAM that have not been consumed yet
    std::deque<ReadRec> buffer;

    auto tile_end = [&](void) { return std::min<int64_t>(tile_start + kTile, ref_len); };

    while (true) {
      // ---- pull reads until the BAM is exhausted or the next read starts
      //      beyond the current tile
      while (!eof && (buffer.empty() || buffer.front().start < tile_end())) {
        if (!bam.next(&rec)) {
          eof = true;
          break;
        }
        // filter
        if (rec.ref_id != target_ref) continue;
        uint32_t flag = rec.flag;
        if (flag & 0x4) continue;             // unmapped
        if (flag & 0x100) continue;           // secondary
        if (flag & 0x200) continue;           // qc fail
        if (flag & 0x400) continue;           // duplicate
        if (rec.mapq == 0) continue;          // placement unknown
        if (rec.l_seq <= 0) continue;
        ReadRec rr;
        rr.start = rec.pos;
        rr.mapq = rec.mapq;
        rr.flag = flag;
        rr.l_seq = rec.l_seq;
        rr.n_cigar = rec.n_cigar;
        rr.cigar.resize(rec.n_cigar);
        if (rec.n_cigar) std::memcpy(rr.cigar.data(), rec.cigar, 4 * rec.n_cigar);
        rr.seq.resize((static_cast<size_t>(rec.l_seq) + 1) / 2);
        std::memcpy(rr.seq.data(), rec.seq, rr.seq.size());
        rr.qual.resize(static_cast<size_t>(rec.l_seq));
        std::memcpy(rr.qual.data(), rec.qual, rr.qual.size());
        // leading / trailing clips make the alignment end ambiguous
        if (rec.n_cigar) {
          uint32_t first_op = rr.cigar[0] & 0xf;
          uint32_t last_op = rr.cigar[rec.n_cigar - 1] & 0xf;
          rr.clip_start = (first_op == 4 || first_op == 5);
          rr.clip_end = (last_op == 4 || last_op == 5);
        }
        // reference span
        int32_t span = 0;
        for (uint16_t i = 0; i < rec.n_cigar; i++) {
          uint32_t op = rr.cigar[i] & 0xf;
          if (op == 0 || op == 2 || op == 3 || op == 7 || op == 8) span += rr.cigar[i] >> 4;
        }
        if (span <= 0) continue;
        rr.end = rr.start + span;
        if (rr.start >= ref_len) continue;
        buffer.push_back(std::move(rr));
      }

      // ---- move buffered reads into the active set ----------------------
      while (!buffer.empty() && buffer.front().start < tile_end()) {
        active.push_back(std::move(buffer.front()));
        buffer.pop_front();
      }
      if (active.empty() && eof && buffer.empty()) break;

      // ---- phase A: pileup + indel events --------------------------------
      std::memset(cnt.data(), 0, cnt.size() * sizeof(uint16_t));
      std::memset(s1.data(), 0, s1.size() * sizeof(float));
      std::memset(s2.data(), 0, s2.size() * sizeof(float));
      std::memset(s3.data(), 0, s3.size() * sizeof(float));
      std::memset(dirty.data(), 0, dirty.size() * sizeof(uint64_t));

      std::vector<RawEvent> events;
      const int64_t t0 = tile_start, t1 = tile_end();
      for (const ReadRec& rr : active) {
        if (rr.end <= t0 || rr.start >= t1) continue;
        if (dbg_pos > 0 && rr.start <= dbg_pos && rr.end > dbg_pos) {
          std::fprintf(stderr, "[dbgR] read start=%d end=%d ncig=%d mapq=%d lseq=%d\n", rr.start, rr.end,
                       (int)rr.n_cigar, (int)rr.mapq, (int)rr.l_seq);
          {
            // walk and report the base at dbg_pos
            int32_t rp2 = rr.start, qp2 = 0;
            for (uint16_t i = 0; i < rr.n_cigar; i++) {
              uint32_t op2 = rr.cigar[i] & 0xf, len2 = rr.cigar[i] >> 4;
              if (op2 == 0 || op2 == 7 || op2 == 8) {
                if (rp2 <= dbg_pos && dbg_pos < rp2 + (int32_t)len2) {
                  int32_t k2 = qp2 + (int32_t)(dbg_pos - rp2);
                  uint8_t nib2 = (rr.seq[k2 >> 1] >> ((k2 & 1) ? 0 : 4)) & 0xf;
                  std::fprintf(stderr, "    at pos: k=%d nib=%d qual=%d\n", k2, (int)nib2, (int)rr.qual[k2]);
                }
                rp2 += len2; qp2 += len2;
              } else if (op2 == 1) qp2 += len2;
              else if (op2 == 2 || op2 == 3) rp2 += len2;
              else if (op2 == 4) qp2 += len2;
            }
          }
          for (uint16_t ci = 0; ci < rr.n_cigar && ci < 12; ci++)
            std::fprintf(stderr, "    cigar op=%u len=%u\n", rr.cigar[ci] & 0xf, rr.cigar[ci] >> 4);
        }
        int32_t rp = rr.start;
        int32_t qp = 0;   // read position
        int32_t aligned_before = 0;
        int32_t total_aligned = 0;
        for (uint16_t i = 0; i < rr.n_cigar; i++) {
          uint32_t op = rr.cigar[i] & 0xf;
          uint32_t len = rr.cigar[i] >> 4;
          if (op == 0 || op == 7 || op == 8) total_aligned += len;
        }
        for (uint16_t i = 0; i < rr.n_cigar; i++) {
          uint32_t op = rr.cigar[i] & 0xf;
          uint32_t len = rr.cigar[i] >> 4;
          switch (op) {
            case 0: case 7: case 8: {  // M, =, X
              if (rp + static_cast<int32_t>(len) > t0 && rp < t1) {
                int32_t lo = std::max<int32_t>(rp, static_cast<int32_t>(t0));
                int32_t hi = std::min<int32_t>(rp + static_cast<int32_t>(len), static_cast<int32_t>(t1));
                for (int32_t pr = lo; pr < hi; pr++) {
                  int64_t p = pr;
                  int32_t k = qp + (pr - rp);
                  uint8_t q = rr.qual[k];
                  if (q == 0xff) q = static_cast<uint8_t>(default_qual);
                  if (q == 0) continue;
                  uint8_t nib = (rr.seq[k >> 1] >> ((k & 1) ? 0 : 4)) & 0xf;
                  int bi = base_index(nib);
                  if (bi > 3) continue;
                  size_t off = static_cast<size_t>(p - t0) * 4 + bi;
                  cnt[off]++;
                  size_t ti = static_cast<size_t>(q) * kMapqMax + rr.mapq;
                  s1[off] += t_log1m[ti];
                  s2[off] += t_loge3[ti];
                  s3[off] += t_loghet[ti];
                  if (bi != ref_base_index(ref[p])) {
                    dirty[(p - t0) >> 6] |= (1ull << ((p - t0) & 63));
                  }
                  if (dbg_pos > 0 && p == dbg_pos)
                    std::fprintf(stderr, "[dbgA] pos=%lld readbase=%c q=%d mapq=%d\n", (long long)p,
                                 base_char(bi > 3 ? 4 : bi), (int)q, (int)rr.mapq);
                }
              }
              rp += len;
              qp += len;
              aligned_before += len;
              break;
            }
            case 1: {  // insertion after rp-1
              if (rp - 1 >= t0 && rp - 1 < t1) {
                RawEvent ev;
                ev.anchor = rp - 1;
                ev.type = 1;
                ev.len = len;
                ev.ins.resize(len);
                for (uint32_t k = 0; k < len; k++) {
                  uint8_t nib = (rr.seq[(qp + k) >> 1] >> (((qp + k) & 1) ? 0 : 4)) & 0xf;
                  ev.ins[k] = base_char(base_index(nib) > 3 ? 4 : base_index(nib));
                }
                ev.aligned_before = aligned_before;
                events.push_back(std::move(ev));
              }
              qp += len;
              break;
            }
            case 2: {  // deletion of ref[rp, rp+len)
              if (rp - 1 >= t0 && rp - 1 < t1) {
                RawEvent ev;
                ev.anchor = rp - 1;
                ev.type = 0;
                ev.len = len;
                ev.aligned_before = aligned_before;
                events.push_back(std::move(ev));
              }
              rp += len;
              break;
            }
            case 3:  // reference skip
              rp += len;
              break;
            case 4:  // soft clip
              qp += len;
              break;
            case 5:  // hard clip
            case 6:  // padding
            default:
              break;
          }
        }
      }

      // ---- normalise events and register candidate sites ------------------
      if (dbg_pos > 0) {
        for (const RawEvent& ev : events) {
          if (ev.anchor + 1 >= dbg_pos - 60 && ev.anchor + 1 <= dbg_pos + 60)
            std::fprintf(stderr, "[dbgE] raw anchor=%d type=%d len=%d ab=%d ins=%s\n", ev.anchor,
                         (int)ev.type, ev.len, ev.aligned_before, ev.ins.c_str());
        }
      }
      for (RawEvent& ev : events) {
        SiteKey key;
        key.anchor = ev.anchor;
        key.type = ev.type;
        if (ev.type == 0) {
          int32_t a = ev.anchor;
          int32_t len = ev.len;
          while (a > 0 && a + len < ref_len && ref[a] == ref[a + len]) a--;
          key.anchor = a;
          key.len = len;
        } else {
          int32_t a = ev.anchor;
          std::string ins = ev.ins;
          while (a > 0 && !ins.empty() && ref[a] == ins.back()) {
            ins = ref[a] + ins.substr(0, ins.size() - 1);
            a--;
          }
          key.anchor = a;
          key.len = static_cast<int32_t>(ins.size());
          key.ins = ins;
        }
        if (key.type == 1 && key.ins.empty()) continue;
        if (key.anchor < t0 || key.anchor >= t1) continue;  // belongs to another tile
        if (pending.find(key) == pending.end()) pending.emplace(key, SiteInfo());
      }

      if (std::getenv("KC_DEBUG_TILE")) {
        size_t nd = 0;
        for (uint64_t w : dirty) nd += (size_t)__builtin_popcountll(w);
        std::fprintf(stderr, "[tile] t0=%lld active=%zu dirty=%zu events=%zu\n", (long long)t0,
                     active.size(), nd, events.size());
      }
      // ---- phase B: SNV genotypes ----------------------------------------
      for (size_t w = 0; w < dirty.size(); w++) {
        uint64_t bits = dirty[w];
        while (bits) {
          int b = __builtin_ctzll(bits);
          bits &= bits - 1;
          int64_t p = t0 + static_cast<int64_t>(w) * 64 + b;
          size_t off = static_cast<size_t>(p - t0) * 4;
          int rb = ref_base_index(ref[p]);
          if (rb > 3) continue;
          // collect alt classes
          int alt1 = -1, alt2 = -1;
          int c1 = 0, c2 = 0;
          for (int b2 = 0; b2 < 4; b2++) {
            if (b2 == rb) continue;
            int c = cnt[off + b2];
            if (c > c1) {
              alt2 = alt1; c2 = c1;
              alt1 = b2; c1 = c;
            } else if (c > c2) {
              alt2 = b2; c2 = c;
            }
          }
          if (alt1 < 0) continue;
          if (c1 < 1) continue;
          double s1r = s1[off + rb], s2r = s2[off + rb], s3r = s3[off + rb];
          double s1a = s1[off + alt1], s2a = s2[off + alt1], s3a = s3[off + alt1];
          // a second alt allele turns the site into a multi-allelic one
          bool two = (alt2 >= 0 && c2 >= min_alt_reads);
          double s1b = 0, s2b = 0, s3b = 0;
          if (two) {
            s1b = s1[off + alt2];
            s2b = s2[off + alt2];
            s3b = s3[off + alt2];
          }
          double other2 = 0;
          for (int b2 = 0; b2 < 4; b2++) {
            if (b2 == rb || b2 == alt1 || (two && b2 == alt2)) continue;
            other2 += s2[off + b2];
          }
          // genotype likelihoods: 0/0, 0/1, 1/1, 0/2, 2/2, 1/2
          const double kNegInf = -1e300;
          double ll[6];
          ll[0] = s1r + s2a + s2b + other2;
          ll[1] = s3r + s3a + s2b + other2;
          ll[2] = s2r + s1a + s2b + other2;
          ll[3] = two ? (s3r + s2a + s3b + other2) : kNegInf;
          ll[4] = two ? (s2r + s2a + s1b + other2) : kNegInf;
          ll[5] = two ? (s2r + s3a + s3b + other2) : kNegInf;
          double lg[6];
          lg[0] = log_prior_ref;
          lg[1] = lg[3] = log_prior_het;
          lg[2] = lg[4] = log_prior_hom;
          lg[5] = log_prior_multi;
          if (balance_k > 0) {
            int nref = cnt[off + rb], na1 = cnt[off + alt1];
            int m1 = nref + na1;
            if (m1 > 0) {
              double f = static_cast<double>(na1) / m1;
              ll[1] -= balance_k * m1 * (f - 0.5) * (f - 0.5);
            }
            if (two) {
              int na2 = cnt[off + alt2];
              int m2 = nref + na2;
              if (m2 > 0) {
                double f = static_cast<double>(na2) / m2;
                ll[3] -= balance_k * m2 * (f - 0.5) * (f - 0.5);
              }
              int m3 = nref + na1 + na2;
              if (m3 > 0) {
                double f1 = static_cast<double>(na1) / m3, f2 = static_cast<double>(na2) / m3;
                ll[5] -= balance_k * m3 * ((f1 - 0.5) * (f1 - 0.5) + (f2 - 0.5) * (f2 - 0.5));
              }
            }
          }
          int best_g = 0, second_g = -1;
          double best = ll[0] + lg[0], second = best;
          for (int g = 1; g < 6; g++) {
            if (ll[g] <= kNegInf) continue;
            double v = ll[g] + lg[g];
            if (v > best) {
              second = best;
              second_g = best_g;
              best = v;
              best_g = g;
            } else if (v > second) {
              second = v;
              second_g = g;
            }
          }
          double l1 = best;
          double l2 = (second_g < 0) ? best - 100.0 : second;
          double mx = std::max(l1, l2);
          double p1 = std::exp(l1 - mx), p2 = std::exp(l2 - mx);
          double post = p1 / (p1 + p2);
          if (best_g == 0) continue;  // reference
          if (best_g == 5) {
            if (c1 < min_alt_reads || c2 < min_alt_reads) continue;
          } else {
            int use = (best_g == 3 || best_g == 4) ? c2 : c1;
            if (use < min_alt_reads) continue;
          }
          if (post < min_post) continue;
          Call call;
          call.pos = p + 1;
          call.ref = std::string(1, base_char(rb));
          if (best_g == 5) {
            call.alts.push_back(std::string(1, base_char(alt1)));
            call.alts.push_back(std::string(1, base_char(alt2)));
            call.gt = "1/2";
          } else {
            int a = (best_g == 3 || best_g == 4) ? alt2 : alt1;
            call.alts.push_back(std::string(1, base_char(a)));
            call.gt = (best_g == 1 || best_g == 3) ? "0/1" : "1/1";
          }
          call.qual = std::min(999.0, -10.0 * std::log10(1.0 - post));
          {
            int dp = 0;
            for (int b2 = 0; b2 < 4; b2++) dp += cnt[off + b2];
            char ib[80];
            if (two)
              std::snprintf(ib, sizeof(ib), "DP=%d;AD=%d,%d,%d", dp, (int)cnt[off + rb],
                            (int)cnt[off + alt1], (int)cnt[off + alt2]);
            else
              std::snprintf(ib, sizeof(ib), "DP=%d;AD=%d,%d", dp, (int)cnt[off + rb],
                            (int)cnt[off + alt1]);
            call.info = ib;
          }
          calls.push_back(std::move(call));
        }
      }

      // ---- phase C: indel genotypes --------------------------------------
      {
        // Collect the candidate sites of this tile.  Sites that share an
        // anchor are one locus and are genotyped jointly, so that a sample
        // carrying two different indel alleles is reported as a single
        // multi-allelic record.
        struct SiteGroup {
          int32_t anchor = 0;
          std::vector<const SiteKey*> members;
          std::vector<SiteInfo*> infos;
          int32_t max_len = 0;   // longest deletion in the group
          bool has_ins = false;
        };
        std::vector<SiteGroup> groups;
        for (auto& kv : pending) {
          if (kv.first.anchor < t0) {
            // stale site (normalisation moved it before this tile): drop
            continue;
          }
          if (kv.first.anchor >= t1) break;
          if (groups.empty() || groups.back().anchor != kv.first.anchor) {
            groups.push_back(SiteGroup());
            groups.back().anchor = kv.first.anchor;
          }
          SiteGroup& g = groups.back();
          g.members.push_back(&kv.first);
          g.infos.push_back(&kv.second);
          if (kv.first.type == 0) {
            if (kv.first.len > g.max_len) g.max_len = kv.first.len;
          } else {
            g.has_ins = true;
          }
        }
        if (!groups.empty()) {
          // reset counters for the sites of this tile
          for (auto& kv : pending) {
            if (kv.first.anchor < t0) continue;
            if (kv.first.anchor >= t1) break;
            kv.second.n_ref = kv.second.n_alt = kv.second.n_other = 0;
          }
          std::vector<int32_t> anchors;
          anchors.reserve(groups.size());
          for (const SiteGroup& g : groups) anchors.push_back(g.anchor);
          // for every read, classify its support for the sites it spans
          for (const ReadRec& rr : active) {
            if (rr.end <= t0 || rr.start >= t1) continue;
            // sites that this read can inform
            int64_t lo = rr.start + flank - 1;
            int64_t hi = rr.end - flank;
            if (hi < lo) continue;
            auto it_lo = std::lower_bound(anchors.begin(), anchors.end(), lo,
                                          [](int32_t a, int64_t v) { return a < v; });
            if (it_lo == anchors.end()) continue;
            // gather this read's normalised indel events
            std::vector<RawEvent> revents;
            {
              int32_t rp = rr.start, qp = 0, aligned_before = 0, total_aligned = 0;
              for (uint16_t i = 0; i < rr.n_cigar; i++) {
                uint32_t op = rr.cigar[i] & 0xf;
                uint32_t len = rr.cigar[i] >> 4;
                if (op == 0 || op == 7 || op == 8) total_aligned += len;
              }
              for (uint16_t i = 0; i < rr.n_cigar; i++) {
                uint32_t op = rr.cigar[i] & 0xf;
                uint32_t len = rr.cigar[i] >> 4;
                switch (op) {
                  case 0: case 7: case 8:
                    rp += len; qp += len; aligned_before += len; break;
                  case 1: {
                    RawEvent ev;
                    ev.anchor = rp - 1;
                    ev.type = 1;
                    ev.len = len;
                    ev.ins.resize(len);
                    for (uint32_t k = 0; k < len; k++) {
                      uint8_t nib = (rr.seq[(qp + k) >> 1] >> (((qp + k) & 1) ? 0 : 4)) & 0xf;
                      int bi = base_index(nib);
                      ev.ins[k] = base_char(bi > 3 ? 4 : bi);
                    }
                    ev.aligned_before = aligned_before;
                    ev.aligned_after = total_aligned - aligned_before;
                    revents.push_back(std::move(ev));
                    qp += len;
                    break;
                  }
                  case 2: {
                    RawEvent ev;
                    ev.anchor = rp - 1;
                    ev.type = 0;
                    ev.len = len;
                    ev.aligned_before = aligned_before;
                    ev.aligned_after = total_aligned - aligned_before;
                    revents.push_back(std::move(ev));
                    rp += len;
                    break;
                  }
                  case 3: rp += len; break;
                  case 4: qp += len; break;
                  default: break;
                }
              }
            }
            // normalise the read's events
            for (RawEvent& ev : revents) {
              if (ev.type == 0) {
                int32_t a = ev.anchor;
                while (a > 0 && a + ev.len < ref_len && ref[a] == ref[a + ev.len]) a--;
                ev.anchor = a;
              } else {
                int32_t a = ev.anchor;
                std::string ins = ev.ins;
                while (a > 0 && !ins.empty() && ref[a] == ins.back()) {
                  ins = ref[a] + ins.substr(0, ins.size() - 1);
                  a--;
                }
                ev.anchor = a;
                ev.ins = ins;
              }
            }
            for (size_t gi = static_cast<size_t>(it_lo - anchors.begin()); gi < groups.size(); ++gi) {
              SiteGroup& g = groups[gi];
              if (g.anchor > hi) break;
              // coverage requirement: the read has to span the whole locus
              int64_t need_lo = g.anchor + (g.has_ins ? 0 : 1) - flank;
              int64_t need_hi = g.anchor + g.max_len + (g.has_ins ? 1 : 0) + flank;
              if (rr.start > need_lo || rr.end < need_hi) continue;
              // a read whose clipped end sits next to the site cannot say whether
              // the indel is present: the aligner may have clipped it away
              {
                int64_t core0 = g.anchor + (g.has_ins ? 0 : 1);
                int64_t core1 = g.anchor + g.max_len + (g.has_ins ? 1 : 0) + 1;
                if (rr.clip_start && core0 - rr.start < clip_margin) continue;
                if (rr.clip_end && rr.end - core1 < clip_margin) continue;
              }
              // classify the read: 0 = reference, k>0 = member k-1 carries the
              // event, -1 = an event that matches no member, -2 = unusable
              int cls = 0;
              for (const RawEvent& ev : revents) {
                if (ev.anchor != g.anchor) continue;
                if (ev.aligned_before < event_margin || ev.aligned_after < event_margin) {
                  cls = -2;  // unreliable event: ignore the read
                  break;
                }
                int found = -1;
                for (size_t mi = 0; mi < g.members.size(); mi++) {
                  const SiteKey* sk = g.members[mi];
                  if (sk->type != ev.type) continue;
                  if (ev.type == 0) {
                    if (ev.len == sk->len) { found = static_cast<int>(mi); break; }
                  } else {
                    if (ev.ins == sk->ins) { found = static_cast<int>(mi); break; }
                  }
                }
                if (found >= 0) { cls = found + 1; break; }
                cls = -1;
              }
              if (cls == -2) continue;
              if (cls == 0) {
                for (SiteInfo* inf : g.infos) inf->n_ref++;
              } else if (cls > 0) {
                g.infos[cls - 1]->n_alt++;
                for (size_t mi = 0; mi < g.infos.size(); mi++) {
                  if (static_cast<int>(mi) != cls - 1) g.infos[mi]->n_other++;
                }
              } else {
                for (SiteInfo* inf : g.infos) inf->n_other++;
              }
            }
          }
          // genotype the loci
          for (const SiteGroup& g : groups) {
            const size_t m = g.infos.size();
            if (m == 0) continue;
            // rank the candidate alleles by their support
            std::vector<size_t> order(m);
            for (size_t i = 0; i < m; i++) order[i] = i;
            std::sort(order.begin(), order.end(), [&](size_t a, size_t b) {
              return g.infos[a]->n_alt > g.infos[b]->n_alt;
            });
            if (g.infos[order[0]]->n_alt < min_alt_reads) continue;
            // pick a second allele for the multi-allelic genotypes
            int r0 = g.infos[order[0]]->n_ref;
            int r1 = g.infos[order[0]]->n_alt;
            int r2 = 0;
            int r_rest = 0;
            bool have_second = false;
            for (size_t i = 1; i < m; i++) {
              int na = g.infos[order[i]]->n_alt;
              if (!have_second && na >= min_alt_reads) {
                r2 = na;
                have_second = true;
              } else {
                r_rest += na;
              }
            }
            int ro = g.infos[order[0]]->n_other - r2 - r_rest;
            if (ro < 0) ro = 0;
            int n = r0 + r1 + r2 + ro;
            if (n < 2) continue;
            // genotype likelihoods: 0/0, 0/1, 1/1, 0/2, 2/2, 1/2
            const double kNegInf = -1e300;
            double ll[6];
            ll[0] = r0 * log_1me + (r1 + r2 + ro) * log_err_half;
            ll[1] = r0 * log_p_ref_01 + r1 * log_p_a1_01 + (r2 + ro) * log_err_half;
            ll[2] = r0 * log_p_ref_11 + r1 * log_p_a1_11 + (r2 + ro) * log_err_half;
            ll[3] = have_second ? (r0 * log_p_ref_01 + r2 * log_p_a1_01 +
                                   (r1 + ro) * log_err_half)
                                : kNegInf;
            ll[4] = have_second ? (r0 * log_p_ref_11 + r2 * log_p_a1_11 +
                                   (r1 + ro) * log_err_half)
                                : kNegInf;
            ll[5] = have_second ? (r0 * log_p_ref_12 + (r1 + r2) * log_p_a1_12 +
                                   ro * log_err_half)
                                : kNegInf;
            double lg[6];
            lg[0] = log_prior_ref;
            lg[1] = lg[3] = log_prior_het;
            lg[2] = lg[4] = log_prior_hom;
            lg[5] = log_prior_multi;
            if (balance_k > 0) {
              int m1 = r0 + r1;
              if (m1 > 0) {
                double f = static_cast<double>(r1) / m1;
                ll[1] -= balance_k * m1 * (f - 0.5) * (f - 0.5);
              }
              if (have_second) {
                int m2 = r0 + r2;
                if (m2 > 0) {
                  double f = static_cast<double>(r2) / m2;
                  ll[3] -= balance_k * m2 * (f - 0.5) * (f - 0.5);
                }
                int m3 = r0 + r1 + r2;
                if (m3 > 0) {
                  double f1 = static_cast<double>(r1) / m3, f2 = static_cast<double>(r2) / m3;
                  ll[5] -= balance_k * m3 * ((f1 - 0.5) * (f1 - 0.5) + (f2 - 0.5) * (f2 - 0.5));
                }
              }
            }
            int best_g = 0, second_g = -1;
            double best = ll[0] + lg[0], second = best;
            for (int gi = 1; gi < 6; gi++) {
              if (ll[gi] <= kNegInf) continue;
              double v = ll[gi] + lg[gi];
              if (v > best) {
                second = best;
                second_g = best_g;
                best = v;
                best_g = gi;
              } else if (v > second) {
                second = v;
                second_g = gi;
              }
            }
            double l1 = best;
            double l2 = (second_g < 0) ? best - 100.0 : second;
            double mx = std::max(l1, l2);
            double p1 = std::exp(l1 - mx), p2 = std::exp(l2 - mx);
            double post = p1 / (p1 + p2);
            if (best_g == 0) continue;
            if (post < min_post) continue;
            // The common reference of the locus spans the anchor plus the
            // longest deletion, so that every allele can be written against
            // the same REF.
            int32_t maxL = 0;
            for (size_t i = 0; i < m; i++) {
              const SiteKey* sk = g.members[order[i]];
              if (sk->type == 0 && sk->len > maxL) maxL = sk->len;
            }
            if (have_second) {
              const SiteKey* sk = g.members[order[1]];
              if (sk->type == 0 && sk->len > maxL) maxL = sk->len;
            }
            std::string common_ref = ref.substr(g.anchor, static_cast<size_t>(maxL) + 1);
            auto alt_of = [&](const SiteKey* sk) -> std::string {
              if (sk->type == 0) {
                // delete sk->len bases directly after the anchor
                return common_ref.substr(0, 1) + common_ref.substr(sk->len + 1);
              }
              // insert sk->ins directly after the anchor
              return common_ref.substr(0, 1) + sk->ins + common_ref.substr(1);
            };
            Call call;
            call.pos = g.anchor + 1;
            call.ref = common_ref;
            if (best_g == 5) {
              call.alts.push_back(alt_of(g.members[order[0]]));
              call.alts.push_back(alt_of(g.members[order[1]]));
              call.gt = "1/2";
            } else {
              const SiteKey* sk = (best_g == 3 || best_g == 4) ? g.members[order[1]]
                                                               : g.members[order[0]];
              call.alts.push_back(alt_of(sk));
              call.gt = (best_g == 1 || best_g == 3) ? "0/1" : "1/1";
            }
            call.qual = std::min(999.0, -10.0 * std::log10(1.0 - post));
            {
              char ib[80];
              if (have_second)
                std::snprintf(ib, sizeof(ib), "DP=%d;AD=%d,%d,%d", n, r0, r1, r2);
              else
                std::snprintf(ib, sizeof(ib), "DP=%d;AD=%d,%d", n, r0, r1);
              call.info = ib;
            }
            calls.push_back(std::move(call));
          }
          // remove the processed sites
          for (auto it = pending.begin(); it != pending.end();) {
            if (it->first.anchor < t1) it = pending.erase(it);
            else break;
          }
        }
      }

      // ---- advance ---------------------------------------------------------
      tile_start += kTile;
      // evict reads that cannot overlap the next tile
      while (!active.empty() && active.front().end <= tile_start) active.pop_front();
      if (tile_start >= ref_len) break;
      if (eof && buffer.empty() && active.empty()) break;
    }

    // ---- write the VCF ----------------------------------------------------
    std::sort(calls.begin(), calls.end(), [](const Call& a, const Call& b) {
      if (a.pos != b.pos) return a.pos < b.pos;
      return a.ref < b.ref;
    });
    // A substitution and an indel may share an anchor.  Such a locus is
    // reported as a single multi-allelic record.
    std::vector<Call> merged;
    merged.reserve(calls.size());
    for (Call& c : calls) {
      if (merged.empty() || merged.back().pos != c.pos) {
        merged.push_back(std::move(c));
        continue;
      }
      Call& a = merged.back();
      bool a_snv = a.ref.size() == 1 && a.alts.size() == 1 && a.alts[0].size() == 1;
      bool c_snv = c.ref.size() == 1 && c.alts.size() == 1 && c.alts[0].size() == 1;
      if (a_snv == c_snv || a.alts.size() != 1 || c.alts.size() != 1) {
        if (c.qual > a.qual) a = std::move(c);
        continue;
      }
      const Call& snv = a_snv ? a : c;
      const Call& ind = a_snv ? c : a;
      const std::string& R = ind.ref;
      const std::string& A = snv.alts[0];
      std::string snv_allele = A + R.substr(1);
      std::string both_allele = A + ind.alts[0].substr(1);
      bool snv_hom = (snv.gt == "1/1");
      bool ind_hom = (ind.gt == "1/1");
      Call m;
      m.pos = snv.pos;
      m.ref = R;
      if (snv_hom && ind_hom) {
        m.alts.push_back(both_allele);
        m.gt = "1/1";
      } else if (snv_hom) {
        m.alts.push_back(snv_allele);
        m.alts.push_back(both_allele);
        m.gt = "1/2";
      } else if (ind_hom) {
        m.alts.push_back(ind.alts[0]);
        m.alts.push_back(both_allele);
        m.gt = "1/2";
      } else {
        m.alts.push_back(snv_allele);
        m.alts.push_back(ind.alts[0]);
        m.gt = "1/2";
      }
      m.qual = std::min(a.qual, c.qual);
      m.info = a.info;
      a = std::move(m);
    }
    calls.swap(merged);
    std::string out;
    out.reserve(calls.size() * 40 + 1024);
    out += "##fileformat=VCFv4.2\n";
    out += "##source=KestrelCall-0.1.0\n";
    out += "##reference=" + ref_path + "\n";
    {
      char buf[128];
      std::snprintf(buf, sizeof(buf), "##contig=<ID=%s,length=%lld>\n", ref_name.c_str(),
                    static_cast<long long>(ref_len));
      out += buf;
    }
    out += "##FILTER=<ID=PASS,Description=\"All filters passed\">\n";
    out += "##FORMAT=<ID=GT,Number=1,Type=String,Description=\"Genotype\">\n";
    out += "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\tFORMAT\tSAMPLE\n";
    char buf[512];
    for (const Call& c : calls) {
      std::string alts;
      for (size_t i = 0; i < c.alts.size(); i++) {
        if (i) alts += ",";
        alts += c.alts[i];
      }
      std::snprintf(buf, sizeof(buf), "%s\t%lld\t.\t%s\t%s\t%.0f\tPASS\t%s\tGT\t%s\n",
                    ref_name.c_str(), static_cast<long long>(c.pos), c.ref.c_str(), alts.c_str(),
                    c.qual, c.info.empty() ? "." : c.info.c_str(), c.gt.c_str());
      out += buf;
    }
    FILE* fo = std::fopen(out_path.c_str(), "wb");
    if (!fo) throw Error("cannot write " + out_path);
    std::fwrite(out.data(), 1, out.size(), fo);
    std::fclose(fo);
    std::fprintf(stderr, "[kestrelcall] platform=%s records=%zu calls=%zu\n", platform.c_str(),
                 calls.size(), calls.size());
  } catch (const std::exception& e) {
    std::fprintf(stderr, "kestrelcall error: %s\n", e.what());
    return 1;
  }
  return 0;
}
