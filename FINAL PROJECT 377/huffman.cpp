// huffman.cpp
// CSCI 377 Project: Huffman Coding vs. Fixed-Length Encoding
// Team: Jaylette Jones, Justin Alejo
//
// Build:  g++ -O2 -std=c++17 -o huffman huffman.cpp
//
// Usage:
//   ./huffman                             interactive mode: type a file name
//                                         (e.g. small.txt), see its compression
//                                         and timing; "q" prints summary tables
//   ./huffman encode <input> <output>     compress a file with Huffman coding
//   ./huffman decode <input> <output>     decompress a file made by "encode"
//   ./huffman demo "<text>"               show frequencies, tree codes, bits
//   ./huffman test                        run correctness tests
//   ./huffman bench [file]                timing + size table (generated text,
//                                         or prefixes of [file] if given)
//
// Compressed file format (Huffman):
//   4 bytes  magic "HUF1"
//   8 bytes  n = number of characters in the original file
//   2 bytes  k = number of distinct characters
//   k * 5    for each distinct character: 1 byte character, 4 byte frequency
//   rest     the encoded bits, packed most-significant-bit first
// The decoder rebuilds the same tree from the frequency table, then reads
// exactly n characters, so the padding bits in the last byte are ignored.

#include <algorithm>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstdio>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <queue>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace std;
using Bytes = vector<uint8_t>;

// ---------------------------------------------------------------------------
// Bit packing helpers
// ---------------------------------------------------------------------------
struct BitWriter {
    Bytes out;
    uint8_t cur = 0;
    int used = 0;                       // bits used in cur
    uint64_t bits = 0;                  // total bits written
    void put(int b) {
        cur = (uint8_t)((cur << 1) | (b & 1));
        ++bits;
        if (++used == 8) { out.push_back(cur); cur = 0; used = 0; }
    }
    void flush() {                      // pad the last byte with zeros
        if (used > 0) { out.push_back((uint8_t)(cur << (8 - used))); cur = 0; used = 0; }
    }
};

struct BitReader {
    const Bytes& in;
    size_t pos;                         // byte position
    int bit = 7;
    BitReader(const Bytes& b, size_t start) : in(b), pos(start) {}
    int get() {
        if (pos >= in.size()) throw runtime_error("unexpected end of data");
        int b = (in[pos] >> bit) & 1;
        if (--bit < 0) { bit = 7; ++pos; }
        return b;
    }
};

static void putInt(Bytes& b, uint64_t v, int nbytes) {
    for (int i = nbytes - 1; i >= 0; --i) b.push_back((uint8_t)(v >> (8 * i)));
}
static uint64_t getInt(const Bytes& b, size_t& pos, int nbytes) {
    if (pos + nbytes > b.size()) throw runtime_error("truncated header");
    uint64_t v = 0;
    for (int i = 0; i < nbytes; ++i) v = (v << 8) | b[pos++];
    return v;
}

// ---------------------------------------------------------------------------
// Huffman tree
// ---------------------------------------------------------------------------
// Nodes live in a vector and refer to each other by index (no raw pointers,
// no memory leaks). A leaf has left == right == -1.
struct Node {
    uint64_t freq;
    int left, right;
    int symbol;                         // 0..255 for a leaf, -1 otherwise
    int order;                          // tie-breaker so the tree is deterministic
};

struct HuffmanTree {
    vector<Node> nodes;
    int root = -1;
    string code[256];                   // code[c] = bit string for character c

    // Build the tree from a frequency table: the greedy algorithm from
    // Module 10. Repeatedly merge the two lowest-frequency nodes.
    void build(const uint64_t freq[256]) {
        nodes.clear();
        root = -1;
        for (auto& s : code) s.clear();

        // Min-priority queue keyed on (freq, order). The order field breaks
        // ties the same way every time, so encoder and decoder agree.
        auto cmp = [this](int a, int b) {
            if (nodes[a].freq != nodes[b].freq) return nodes[a].freq > nodes[b].freq;
            return nodes[a].order > nodes[b].order;
        };
        priority_queue<int, vector<int>, decltype(cmp)> pq(cmp);

        int order = 0;
        for (int c = 0; c < 256; ++c)
            if (freq[c] > 0) {
                nodes.push_back({freq[c], -1, -1, c, order++});
                pq.push((int)nodes.size() - 1);
            }

        if (pq.empty()) return;                     // empty file
        if (pq.size() == 1) {                       // one distinct character:
            root = pq.top();                        // give it the 1-bit code "0"
            code[nodes[root].symbol] = "0";
            return;
        }

        while (pq.size() > 1) {                     // k - 1 merges
            int x = pq.top(); pq.pop();             // EXTRACT-MIN
            int y = pq.top(); pq.pop();             // EXTRACT-MIN
            nodes.push_back({nodes[x].freq + nodes[y].freq, x, y, -1, order++});
            pq.push((int)nodes.size() - 1);         // INSERT
        }
        root = pq.top();
        assignCodes(root, "");
    }

    // Left edge = 0, right edge = 1. Recursion depth is at most k - 1 <= 255.
    void assignCodes(int v, const string& prefix) {
        if (nodes[v].left == -1) { code[nodes[v].symbol] = prefix; return; }
        assignCodes(nodes[v].left, prefix + "0");
        assignCodes(nodes[v].right, prefix + "1");
    }
};

static void countFreq(const Bytes& data, uint64_t freq[256]) {
    fill(freq, freq + 256, 0);
    for (uint8_t c : data) ++freq[c];               // O(n)
}

// ---------------------------------------------------------------------------
// Huffman encode / decode
// ---------------------------------------------------------------------------
Bytes huffmanEncode(const Bytes& data, uint64_t* payloadBits = nullptr) {
    uint64_t freq[256];
    countFreq(data, freq);
    HuffmanTree t;
    t.build(freq);

    Bytes out = {'H', 'U', 'F', '1'};
    putInt(out, data.size(), 8);
    int k = 0;
    for (int c = 0; c < 256; ++c) k += freq[c] > 0;
    putInt(out, k, 2);
    for (int c = 0; c < 256; ++c)
        if (freq[c] > 0) { out.push_back((uint8_t)c); putInt(out, freq[c], 4); }

    BitWriter w;
    w.out.swap(out);                                // append bits after header
    for (uint8_t c : data)                          // O(n) table lookups
        for (char b : t.code[c]) w.put(b == '1');
    w.flush();
    if (payloadBits) *payloadBits = w.bits;
    return w.out;
}

Bytes huffmanDecode(const Bytes& enc) {
    size_t pos = 0;
    if (enc.size() < 14 || enc[0] != 'H' || enc[1] != 'U' || enc[2] != 'F' || enc[3] != '1')
        throw runtime_error("not a Huffman file");
    pos = 4;
    uint64_t n = getInt(enc, pos, 8);
    int k = (int)getInt(enc, pos, 2);
    uint64_t freq[256] = {0};
    for (int i = 0; i < k; ++i) {
        int c = (int)getInt(enc, pos, 1);
        freq[c] = getInt(enc, pos, 4);
    }
    HuffmanTree t;
    t.build(freq);                                  // same tree as the encoder

    Bytes out;
    out.reserve(n);
    if (n == 0) return out;
    if (t.nodes[t.root].left == -1) {               // single-character file
        out.assign(n, (uint8_t)t.nodes[t.root].symbol);
        return out;
    }
    BitReader r(enc, pos);
    while (out.size() < n) {                        // walk root -> leaf per char
        int v = t.root;
        while (t.nodes[v].left != -1)
            v = r.get() ? t.nodes[v].right : t.nodes[v].left;
        out.push_back((uint8_t)t.nodes[v].symbol);
    }
    return out;
}

// ---------------------------------------------------------------------------
// Fixed-length baseline: k distinct characters -> ceil(log2 k) bits each
// Format: "FIX1", n (8 bytes), k (2 bytes), k symbol bytes, packed bits.
// ---------------------------------------------------------------------------
static int fixedWidth(int k) {
    int w = 1;                                      // at least 1 bit (k = 1)
    while ((1 << w) < k) ++w;                       // w = ceil(log2 k)
    return w;
}

Bytes fixedEncode(const Bytes& data, uint64_t* payloadBits = nullptr) {
    bool present[256] = {false};
    for (uint8_t c : data) present[c] = true;
    int index[256], k = 0;
    Bytes symbols;
    for (int c = 0; c < 256; ++c)
        if (present[c]) { index[c] = k++; symbols.push_back((uint8_t)c); }
    int w = fixedWidth(k);

    Bytes out = {'F', 'I', 'X', '1'};
    putInt(out, data.size(), 8);
    putInt(out, k, 2);
    out.insert(out.end(), symbols.begin(), symbols.end());

    BitWriter bw;
    bw.out.swap(out);
    for (uint8_t c : data)
        for (int i = w - 1; i >= 0; --i) bw.put((index[c] >> i) & 1);
    bw.flush();
    if (payloadBits) *payloadBits = bw.bits;
    return bw.out;
}

Bytes fixedDecode(const Bytes& enc) {
    size_t pos = 4;
    uint64_t n = getInt(enc, pos, 8);
    int k = (int)getInt(enc, pos, 2);
    Bytes symbols(enc.begin() + pos, enc.begin() + pos + k);
    pos += k;
    int w = fixedWidth(k);
    Bytes out;
    out.reserve(n);
    BitReader r(enc, pos);
    for (uint64_t i = 0; i < n; ++i) {
        int v = 0;
        for (int j = 0; j < w; ++j) v = (v << 1) | r.get();
        out.push_back(symbols[v]);
    }
    return out;
}

// ---------------------------------------------------------------------------
// File helpers
// ---------------------------------------------------------------------------
static Bytes readFile(const string& path) {
    ifstream f(path, ios::binary);
    if (!f) throw runtime_error("cannot open " + path);
    return Bytes((istreambuf_iterator<char>(f)), istreambuf_iterator<char>());
}
static void writeFile(const string& path, const Bytes& b) {
    ofstream f(path, ios::binary);
    if (!f) throw runtime_error("cannot write " + path);
    f.write((const char*)b.data(), (streamsize)b.size());
}
static Bytes toBytes(const string& s) { return Bytes(s.begin(), s.end()); }

static string show(int c) {
    if (c == ' ') return "' '";
    if (c == '\n') return "'\\n'";
    if (c < 32 || c > 126) { ostringstream o; o << "0x" << hex << c; return o.str(); }
    return string("'") + (char)c + "'";
}

// ---------------------------------------------------------------------------
// demo: print every step for a small input
// ---------------------------------------------------------------------------
static void demo(const string& text) {
    Bytes data = toBytes(text);
    uint64_t freq[256];
    countFreq(data, freq);
    HuffmanTree t;
    t.build(freq);
    int k = 0;
    for (int c = 0; c < 256; ++c) k += freq[c] > 0;
    int w = fixedWidth(max(k, 1));

    cout << "Input: \"" << text << "\"  (n = " << data.size() << ", k = " << k << ")\n\n";

    cout << "Merges (two lowest frequencies each step):\n";
    int step = 1;
    for (const Node& nd : t.nodes)
        if (nd.left != -1) {
            auto name = [&](int i) {
                const Node& m = t.nodes[i];
                return m.symbol >= 0 ? show(m.symbol) + ":" + to_string(m.freq)
                                     : "node:" + to_string(m.freq);
            };
            cout << "  step " << step++ << ": " << name(nd.left) << " + " << name(nd.right)
                 << " -> " << nd.freq << "\n";
        }

    cout << "\nChar  Freq  Code      Len  Bits\n";
    uint64_t total = 0;
    for (int c = 0; c < 256; ++c)
        if (freq[c] > 0) {
            uint64_t bits = freq[c] * t.code[c].size();
            total += bits;
            cout << left << setw(6) << show(c) << setw(6) << freq[c] << setw(10) << t.code[c]
                 << setw(5) << t.code[c].size() << bits << "\n" << right;
        }

    cout << "\nEncoded bits: ";
    string enc;
    for (uint8_t c : data) enc += t.code[c] + " ";
    cout << enc << "\n";

    double H = 0;
    for (int c = 0; c < 256; ++c)
        if (freq[c] > 0) { double p = (double)freq[c] / data.size(); H -= p * log2(p); }

    cout << "\nHuffman total:      " << total << " bits  ("
         << fixed << setprecision(3) << (data.empty() ? 0.0 : (double)total / data.size())
         << " bits/char)\n";
    cout << "Fixed-length total: " << data.size() * w << " bits  (" << w << " bits/char, ceil(log2 "
         << k << "))\n";
    cout << "Entropy H:          " << H << " bits/char (lower bound)\n";

    Bytes back = huffmanDecode(huffmanEncode(data));
    cout << "Decoded:            \"" << string(back.begin(), back.end()) << "\"  -> "
         << (back == data ? "MATCHES input" : "DOES NOT MATCH") << "\n";
}

// ---------------------------------------------------------------------------
// test: correctness checks
// ---------------------------------------------------------------------------
static int failures = 0;
static void check(bool ok, const string& what) {
    cout << (ok ? "  PASS  " : "  FAIL  ") << what << "\n";
    if (!ok) ++failures;
}

static uint64_t huffmanCost(const Bytes& data) {   // B(T) = sum f(c) * d(c)
    uint64_t freq[256];
    countFreq(data, freq);
    HuffmanTree t;
    t.build(freq);
    uint64_t b = 0;
    for (int c = 0; c < 256; ++c) b += freq[c] * t.code[c].size();
    return b;
}

static bool isPrefixFree(const HuffmanTree& t) {
    vector<string> v;
    for (auto& s : t.code) if (!s.empty()) v.push_back(s);
    for (size_t i = 0; i < v.size(); ++i)
        for (size_t j = 0; j < v.size(); ++j)
            if (i != j && v[j].compare(0, v[i].size(), v[i]) == 0) return false;
    return true;
}

static void runTests() {
    cout << "Edge cases\n";
    {
        Bytes e;
        check(huffmanDecode(huffmanEncode(e)) == e, "empty file round-trips");
        check(fixedDecode(fixedEncode(e)) == e, "empty file round-trips (fixed-length)");
    }
    {
        Bytes one = toBytes("aaaaaaa");
        uint64_t bits;
        Bytes enc = huffmanEncode(one, &bits);
        check(huffmanDecode(enc) == one, "single distinct character round-trips");
        check(bits == one.size(), "single distinct character uses 1 bit per char");
    }
    {
        Bytes one = toBytes("x");
        check(huffmanDecode(huffmanEncode(one)) == one, "one-character file round-trips");
    }

    cout << "Lecture example (Module 10: A4 B7 C3 D2 E4)\n";
    {
        Bytes d = toBytes("BBBBBBBAAAAEEEECCCDD");
        check(huffmanCost(d) == 45, "Huffman cost is 45 bits");
        uint64_t fb;
        fixedEncode(d, &fb);
        check(fb == 60, "fixed-length cost is 60 bits");
    }

    cout << "Uniform frequencies over 2^m characters\n";
    {
        Bytes d;
        for (int r = 0; r < 10; ++r)
            for (int c = 0; c < 8; ++c) d.push_back((uint8_t)('a' + c));
        uint64_t fb;
        fixedEncode(d, &fb);
        check(huffmanCost(d) == fb, "8 equally frequent chars: Huffman = fixed = 3 bits/char");
    }

    cout << "Randomized round trips (300 inputs, sizes 1..5000, alphabets 1..256)\n";
    {
        mt19937 rng(377);
        bool rt = true, notWorse = true, prefix = true, entropy = true;
        for (int trial = 0; trial < 300; ++trial) {
            int n = 1 + rng() % 5000, k = 1 + rng() % 256;
            // skewed distribution: weight of symbol i ~ 1/(i+1)
            vector<double> wts(k);
            for (int i = 0; i < k; ++i) wts[i] = 1.0 / (i + 1);
            discrete_distribution<int> dist(wts.begin(), wts.end());
            Bytes d(n);
            for (auto& c : d) c = (uint8_t)dist(rng);

            rt &= huffmanDecode(huffmanEncode(d)) == d;
            rt &= fixedDecode(fixedEncode(d)) == d;

            uint64_t freq[256];
            countFreq(d, freq);
            HuffmanTree t;
            t.build(freq);
            prefix &= isPrefixFree(t);

            uint64_t hb = huffmanCost(d), fb;
            fixedEncode(d, &fb);
            notWorse &= hb <= fb;

            double H = 0;
            int kk = 0;
            for (int c = 0; c < 256; ++c)
                if (freq[c]) { ++kk; double p = (double)freq[c] / n; H -= p * log2(p); }
            double L = (double)hb / n;
            if (kk > 1) entropy &= (H - 1e-9 <= L) && (L < H + 1);
        }
        check(rt, "decode(encode(x)) == x for Huffman and fixed-length");
        check(prefix, "every Huffman code table is prefix-free");
        check(notWorse, "Huffman bits <= fixed-length bits on every input");
        check(entropy, "H <= average Huffman length < H + 1");
    }

    cout << "Binary data (all 256 byte values)\n";
    {
        mt19937 rng(42);
        Bytes d(20000);
        for (auto& c : d) c = (uint8_t)(rng() % 256);
        check(huffmanDecode(huffmanEncode(d)) == d, "random binary data round-trips");
    }

    cout << "\n" << (failures == 0 ? "All tests passed.\n" : to_string(failures) + " test(s) FAILED.\n");
}

// ---------------------------------------------------------------------------
// bench: timing and size comparison
// ---------------------------------------------------------------------------
// Generated text follows English letter frequencies (with spaces), so the
// distribution is skewed the way real text is.
static Bytes englishLikeText(size_t n, unsigned seed) {
    const string letters = " etaoinshrdlcumwfgypbvkjxqz";
    const double w[] = {18.0, 12.7, 9.1, 8.2, 7.5, 7.0, 6.7, 6.3, 6.1, 6.0, 4.3, 4.0, 2.8, 2.8,
                        2.4,  2.4,  2.2, 2.0, 2.0, 1.9, 1.5, 1.0, 0.8, 0.15, 0.15, 0.1, 0.07};
    discrete_distribution<int> dist(begin(w), end(w));
    mt19937 rng(seed);
    Bytes d(n);
    for (auto& c : d) c = (uint8_t)letters[dist(rng)];
    return d;
}

template <class F>
static double medianMs(F f, int runs) {
    f();                                // untimed warm-up run: lets memory, caches and
                                        // CPU clock settle before measuring
    vector<double> t;
    for (int i = 0; i < runs; ++i) {
        auto a = chrono::high_resolution_clock::now();
        f();
        auto b = chrono::high_resolution_clock::now();
        t.push_back(chrono::duration<double, milli>(b - a).count());
    }
    sort(t.begin(), t.end());
    return t[t.size() / 2];
}

static void bench(const string& file) {
    Bytes source;
    if (!file.empty()) source = readFile(file);
    vector<size_t> sizes = {10000, 100000, 1000000, 10000000};

    cout << (file.empty() ? "Input: generated English-like text (27 symbols)\n"
                          : "Input: prefixes of " + file + "\n");
    cout << "Times are the median of 5 runs, in milliseconds, in memory (no disk I/O).\n\n";
    cout << setw(10) << "n" << setw(12) << "Huff enc" << setw(12) << "Huff dec" << setw(12)
         << "Fixed enc" << setw(12) << "Fixed dec" << setw(12) << "Huff size" << setw(12)
         << "Fixed size" << setw(10) << "Huff %" << setw(10) << "Fixed %" << "\n";

    for (size_t n : sizes) {
        Bytes d;
        if (file.empty()) d = englishLikeText(n, 377);
        else {
            if (n > source.size()) break;
            d.assign(source.begin(), source.begin() + n);
        }
        Bytes he, fe;
        double hEnc = medianMs([&] { he = huffmanEncode(d); }, 5);
        double hDec = medianMs([&] { if (huffmanDecode(he) != d) throw runtime_error("bad"); }, 5);
        double fEnc = medianMs([&] { fe = fixedEncode(d); }, 5);
        double fDec = medianMs([&] { if (fixedDecode(fe) != d) throw runtime_error("bad"); }, 5);

        cout << setw(10) << n << fixed << setprecision(2) << setw(12) << hEnc << setw(12) << hDec
             << setw(12) << fEnc << setw(12) << fDec << setw(12) << he.size() << setw(12)
             << fe.size() << setw(9) << setprecision(1) << 100.0 * he.size() / n << "%"
             << setw(9) << 100.0 * fe.size() / n << "%\n";
    }
    cout << "\nSizes include the header. Huff % / Fixed % = compressed size / original size.\n";

    cout << "\nSmall-file overhead (header cost dominates):\n";
    for (string s : {string("hi"), string("hello world"), string("abracadabra")}) {
        Bytes d = toBytes(s);
        cout << "  \"" << s << "\": original " << d.size() << " bytes, Huffman "
             << huffmanEncode(d).size() << " bytes, fixed-length " << fixedEncode(d).size()
             << " bytes\n";
    }
}

// ---------------------------------------------------------------------------
// interactive: enter text file names one at a time (small.txt, medium.txt,
// large.txt, ...). For each file: sizes before and after compression, encode
// and decode times, and whether the decoded text matches. On "q": summary
// tables of running time and compression for every file entered.
// ---------------------------------------------------------------------------
struct FileResult {
    string name;
    uint64_t n, huffSize, fixedSize;
    double hEnc, hDec, fEnc, fDec;
    bool match;
};

static string withCommas(uint64_t v) {
    string s = to_string(v);
    for (int i = (int)s.size() - 3; i > 0; i -= 3) s.insert(i, ",");
    return s;
}
static string fmt(double v, int prec) {
    ostringstream o;
    o << fixed << setprecision(prec) << v;
    return o.str();
}
static string pct(uint64_t part, uint64_t whole) {
    return whole == 0 ? "-" : fmt(100.0 * part / whole, 1) + "%";
}
static string trim(string s) {
    while (!s.empty() && isspace((unsigned char)s.back())) s.pop_back();
    size_t i = 0;
    while (i < s.size() && isspace((unsigned char)s[i])) ++i;
    s = s.substr(i);
    if (s.size() >= 2 && (s.front() == '"' || s.front() == '\'') && s.back() == s.front())
        s = s.substr(1, s.size() - 2);                 // allow "quoted names"
    return s;
}
static string decodedName(const string& name) {       // small.txt -> small_decoded.txt
    size_t dot = name.find_last_of('.');
    size_t slash = name.find_last_of("/\\");
    if (dot == string::npos || (slash != string::npos && dot < slash))
        return name + "_decoded";
    return name.substr(0, dot) + "_decoded" + name.substr(dot);
}

static const string RULE_EQ(69, '=');
static const string RULE_DASH(69, '-');

static FileResult processFile(const string& name) {
    Bytes data = readFile(name);
    int k = 0;
    {
        bool seen[256] = {false};
        for (uint8_t c : data) seen[c] = true;
        for (bool b : seen) k += b;
    }

    // Times: median of 5 runs each (after 1 warm-up run), in memory, so disk speed is not measured.
    Bytes he, fe, hd, fd;
    double hEnc = medianMs([&] { he = huffmanEncode(data); }, 5);
    double hDec = medianMs([&] { hd = huffmanDecode(he); }, 5);
    double fEnc = medianMs([&] { fe = fixedEncode(data); }, 5);
    double fDec = medianMs([&] { fd = fixedDecode(fe); }, 5);

    // Write the real files, then decode the compressed file read back from disk.
    string hufName = name + ".huf", outName = decodedName(name);
    writeFile(hufName, he);
    Bytes fromDisk = huffmanDecode(readFile(hufName));
    writeFile(outName, fromDisk);
    bool match = (fromDisk == data) && (fd == data);

    FileResult r{name, data.size(), he.size(), fe.size(), hEnc, hDec, fEnc, fDec, match};

    cout << "\n" << RULE_DASH << "\n File: " << name << "\n" << RULE_DASH << "\n";
    cout << left << setw(28) << " Characters (n)" << right << setw(14) << withCommas(r.n) << "\n";
    cout << left << setw(28) << " Distinct characters (k)" << right << setw(14) << k << "\n\n";

    cout << left << setw(28) << "" << right << setw(14) << "Size (bytes)" << setw(18)
         << "% of original" << "\n";
    cout << left << setw(28) << " Original" << right << setw(14) << withCommas(r.n) << setw(18)
         << pct(r.n, r.n) << "\n";
    cout << left << setw(28) << " Huffman compressed" << right << setw(14)
         << withCommas(r.huffSize) << setw(18) << pct(r.huffSize, r.n) << "\n";
    cout << left << setw(28) << " Fixed-length compressed" << right << setw(14)
         << withCommas(r.fixedSize) << setw(18) << pct(r.fixedSize, r.n) << "\n\n";

    cout << left << setw(28) << "" << right << setw(14) << "Encode (ms)" << setw(18)
         << "Decode (ms)" << "\n";
    cout << left << setw(28) << " Huffman" << right << setw(14) << fmt(hEnc, 2) << setw(18)
         << fmt(hDec, 2) << "\n";
    cout << left << setw(28) << " Fixed-length" << right << setw(14) << fmt(fEnc, 2) << setw(18)
         << fmt(fDec, 2) << "\n\n";

    cout << left << setw(28) << " Compressed file written:" << hufName << "\n";
    cout << left << setw(28) << " Decoded file written:" << outName << "\n";
    cout << left << setw(28) << " Decoded text matches:" << (match ? "YES" : "NO") << "\n"
         << right;
    cout << RULE_DASH << "\n";
    return r;
}

static void printSummary(vector<FileResult> rows) {
    if (rows.empty()) { cout << "\nNo files were processed.\n"; return; }
    sort(rows.begin(), rows.end(),
         [](const FileResult& a, const FileResult& b) { return a.n < b.n; });

    size_t fw = 11;                                     // file-name column width
    for (auto& r : rows) fw = max(fw, r.name.size() + 1);
    size_t nw = 10;                                     // widest number column
    for (auto& r : rows) nw = max(nw, withCommas(max(r.n, r.fixedSize)).size() + 1);

    auto line = [&](const vector<size_t>& widths) {
        string s;
        for (size_t i = 0; i < widths.size(); ++i) s += string(widths[i] + 2, '-') + (i + 1 < widths.size() ? "+" : "");
        cout << s << "\n";
    };
    auto cell = [](const string& v, size_t w, bool leftAlign, bool last) {
        cout << " " << (leftAlign ? left : right) << setw((int)w) << v << right << " "
             << (last ? "\n" : "|");
    };

    // Running time table
    cout << "\n" << RULE_EQ << "\n" << setw(45) << "RUNNING TIME SUMMARY" << "\n"
         << setw(52) << "(median of 5 runs after warm-up, ms)" << "\n" << RULE_EQ << "\n";
    vector<size_t> tw = {fw, nw, 9, 9, 9, 9, 12, 5};
    vector<string> th = {"File", "n", "Huff enc", "Huff dec", "Fix enc", "Fix dec",
                         "Huff ns/char", "Match"};
    for (size_t i = 0; i < th.size(); ++i) cell(th[i], tw[i], i == 0, i + 1 == th.size());
    line(tw);
    for (auto& r : rows) {
        vector<string> v = {r.name, withCommas(r.n), fmt(r.hEnc, 2), fmt(r.hDec, 2),
                            fmt(r.fEnc, 2), fmt(r.fDec, 2),
                            r.n ? fmt(r.hEnc * 1e6 / r.n, 1) : "-", r.match ? "YES" : "NO"};
        for (size_t i = 0; i < v.size(); ++i) cell(v[i], tw[i], i == 0, i + 1 == v.size());
    }
    line(tw);

    // Compression table
    cout << "\n" << RULE_EQ << "\n" << setw(45) << "COMPRESSION SUMMARY" << "\n"
         << setw(49) << "(sizes in bytes, header included)" << "\n" << RULE_EQ << "\n";
    vector<size_t> cw = {fw, nw, nw, nw, 7, 7};
    vector<string> ch = {"File", "Original", "Huffman", "Fixed-len", "Huff %", "Fixed %"};
    for (size_t i = 0; i < ch.size(); ++i) cell(ch[i], cw[i], i == 0, i + 1 == ch.size());
    line(cw);
    for (auto& r : rows) {
        vector<string> v = {r.name, withCommas(r.n), withCommas(r.huffSize),
                            withCommas(r.fixedSize), pct(r.huffSize, r.n), pct(r.fixedSize, r.n)};
        for (size_t i = 0; i < v.size(); ++i) cell(v[i], cw[i], i == 0, i + 1 == v.size());
    }
    line(cw);
    cout << " Expected running time: O(n + k log k), linear in n since k <= 256.\n"
         << " A roughly constant ns/char across file sizes indicates linear time.\n";
}

static void interactive() {
    cout << RULE_EQ << "\n"
         << "          HUFFMAN CODING vs. FIXED-LENGTH ENCODING  |  CSCI 377\n"
         << RULE_EQ << "\n";
    vector<FileResult> rows;
    string input;
    while (true) {
        cout << "\nEnter a text file name (or q to quit): " << flush;
        if (!getline(cin, input)) break;                // end of input
        string name = trim(input);
        if (name.empty()) continue;
        if (name == "q" || name == "Q") break;
        try {
            FileResult r = processFile(name);
            rows.erase(remove_if(rows.begin(), rows.end(),
                                 [&](const FileResult& x) { return x.name == r.name; }),
                       rows.end());                     // re-entering a file replaces it
            rows.push_back(r);
        } catch (const exception& e) {
            cout << "  Could not process \"" << name << "\": " << e.what() << "\n"
                 << "  Check the spelling, and that the file is in the same folder\n"
                 << "  the program runs from (normally the folder with huffman.cpp).\n";
        }
    }
    printSummary(rows);
}

// ---------------------------------------------------------------------------
int main(int argc, char** argv) {
    try {
        string cmd = argc > 1 ? argv[1] : "";
        if (argc == 1) {
            interactive();
        } else if (cmd == "encode" && argc == 4) {
            Bytes d = readFile(argv[2]);
            Bytes e = huffmanEncode(d);
            writeFile(argv[3], e);
            cout << "original " << d.size() << " bytes -> compressed " << e.size() << " bytes ("
                 << fixed << setprecision(1) << (d.empty() ? 0.0 : 100.0 * e.size() / d.size())
                 << "%)\n";
        } else if (cmd == "decode" && argc == 4) {
            writeFile(argv[3], huffmanDecode(readFile(argv[2])));
        } else if (cmd == "demo" && argc == 3) {
            demo(argv[2]);
        } else if (cmd == "test") {
            runTests();
            return failures == 0 ? 0 : 1;
        } else if (cmd == "bench") {
            bench(argc > 2 ? argv[2] : "");
        } else {
            cerr << "usage:\n  huffman                 (interactive)\n  huffman encode <in> <out>\n  huffman decode <in> <out>\n"
                    "  huffman demo \"<text>\"\n  huffman test\n  huffman bench [file]\n";
            return 2;
        }
    } catch (const exception& e) {
        cerr << "error: " << e.what() << "\n";
        return 1;
    }
    return 0;
}
