#ifndef P2C_RECORDS_H
#define P2C_RECORDS_H

#include <array>
#include <cstddef>
#include <cstdint>
#include <deque>
#include <utility>
#include <vector>

namespace p2c {
using Write = int (*)(void*,const void*,std::size_t);
using Read = int (*)(void*,void*,std::size_t);

class Writer {
public:
    Writer(Write callback,void* context);
    void bytes(const void*,std::size_t);
    void put_u8(std::uint8_t);
    void put_u32(std::uint32_t);
    void put_u64(std::uint64_t);
    void put_f64(double);
    // Same little-endian wire as one put_f64 call per input value.
    void put_f64s(const double*,std::size_t count);
private:
    Write call_;
    void* context_;
};

class Reader {
public:
    Reader(Read callback,void* context);
    void bytes(void*,std::size_t);
    std::uint8_t get_u8();
    std::uint32_t get_u32();
    std::uint64_t get_u64();
    double get_f64();
    void get_finite_f64s(double*,std::size_t count);
private:
    Read call_;
    void* context_;
};

struct Pair {
    std::uint32_t left=0,right=0;
    double left_weight=1.,right_weight=0.;
};
struct Record {
    std::uint64_t id=0;
    double time_s=0.,x_m=0.,z_m=0.;
    std::array<double,6> voltage{};
    std::array<Pair,6> donors{};
};
void put_record(Writer&,const Record&);
Record get_record(Reader&);
constexpr std::size_t record_wire_bytes=224;

struct Sample {
    Record center;
    std::vector<Record> before,after;
};

// Algorithm R, with a separate seed domain and rejection of modulo bias.
// The ring is a chronological window; context is attached only to samples.
class Reservoir {
public:
    explicit Reservoir(std::uint32_t capacity=100000,double guard_s=1e-7,std::uint64_t seed=0);
    void observe(const Record&);
    void save(Writer&) const;
    void restore(Reader&);
    const std::vector<Sample>& samples() const {return rows_;}
    std::uint64_t seen() const {return seen_;}
    double guard_s() const {return guard_;}
    std::size_t ring_size() const {return recent_.size();}
private:
    std::uint32_t capacity_;
    double guard_;
    std::uint64_t rng_, seen_=0, last_id_=0;
    double last_time_=0.;
    std::vector<Sample> rows_;
    std::deque<Record> recent_;
    std::deque<std::pair<std::uint32_t,std::uint64_t>> active_;
    std::uint64_t word();
    std::uint64_t bounded(std::uint64_t);
};
}
#endif

