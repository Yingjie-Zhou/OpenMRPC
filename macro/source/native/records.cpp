#include "records.h"

#include <algorithm>
#include <cmath>
#include <cstring>
#include <limits>
#include <stdexcept>

namespace p2c {
namespace {
constexpr std::uint64_t domain=0xe0441a0d62f35da2ULL;
constexpr std::uint64_t magic=0x3256534552334350ULL;
constexpr std::uint32_t max_context=1000000;
constexpr std::size_t wire_block=64*1024;
constexpr std::size_t fp64_per_block=wire_block/sizeof(double);
static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559,"binary64 required");

bool little_endian() {
    const std::uint64_t one=1;
    return *reinterpret_cast<const unsigned char*>(&one)==1;
}

void require(bool yes,const char* error) {
    if (!yes) throw std::runtime_error(error);
}
bool before(const Record& a,const Record& b) {
    return a.time_s<b.time_s || (a.time_s==b.time_s && a.id<b.id);
}
bool valid(const Record& r) {
    if (!(r.time_s>=0.) || !std::isfinite(r.time_s) || !std::isfinite(r.x_m) ||
        !std::isfinite(r.z_m) || r.x_m<0. || r.z_m<0.) return false;
    for (std::size_t i=0;i<6;++i) {
        const auto& d=r.donors[i];
        if (!std::isfinite(r.voltage[i]) || d.left_weight<0. || d.right_weight<0. ||
            !(std::abs((d.left_weight+d.right_weight)-1.)<=8.*std::numeric_limits<double>::epsilon()))
            return false;
    }
    return true;
}
void sequence(Writer& out,const std::vector<Record>& records) {
    require(records.size()<=max_context,"sample context exceeds declared bound");
    out.put_u32(static_cast<std::uint32_t>(records.size()));
    for (auto& row:records) put_record(out,row);
}
std::vector<Record> sequence(Reader& in,const Record& center,double guard,bool is_before) {
    auto n=in.get_u32();
    require(n<=max_context,"sample context allocation cap");
    std::vector<Record> out;
    out.reserve(n);
    for (std::uint32_t i=0;i<n;++i) {
        auto r=get_record(in);
        require((is_before?before(r,center):before(center,r)) &&
                std::abs(r.time_s-center.time_s)<=guard &&
                (out.empty() || before(out.back(),r)),"invalid archived background context");
        out.push_back(r);
    }
    return out;
}
}

Writer::Writer(Write call,void* context):call_(call),context_(context) {
    require(call_!=nullptr,"missing checkpoint writer");
}
void Writer::bytes(const void* data,std::size_t n) {
    if (n) require(data && call_(context_,data,n)==0,"checkpoint write failed");
}
void Writer::put_u8(std::uint8_t x) {bytes(&x,1);}
void Writer::put_u32(std::uint32_t x) {
    unsigned char b[4];
    for (unsigned i=0;i<4;++i) b[i]=static_cast<unsigned char>(x>>(8*i));
    bytes(b,sizeof(b));
}
void Writer::put_u64(std::uint64_t x) {
    unsigned char b[8];
    for (unsigned i=0;i<8;++i) b[i]=static_cast<unsigned char>(x>>(8*i));
    bytes(b,sizeof(b));
}
void Writer::put_f64(double x) {
    static_assert(sizeof(double)==8 && std::numeric_limits<double>::is_iec559,"binary64 required");
    std::uint64_t bits;
    std::memcpy(&bits,&x,sizeof(bits));
    put_u64(bits);
}
void Writer::put_f64s(const double* values,std::size_t remaining) {
    require(values||!remaining,"missing checkpoint FP64 input");
    if (little_endian()) {
        while (remaining) {
            const auto n=std::min(remaining,fp64_per_block);
            bytes(values,n*sizeof(double));
            remaining-=n;values+=n;
        }
        return;
    }
    std::array<unsigned char,wire_block> block;
    while (remaining) {
        const auto n=std::min(remaining,fp64_per_block);
        for (std::size_t i=0;i<n;++i) {
            std::uint64_t bits;
            std::memcpy(&bits,values+i,sizeof(bits));
            for (unsigned j=0;j<8;++j) block[8*i+j]=static_cast<unsigned char>(bits>>(8*j));
        }
        bytes(block.data(),n*sizeof(double));
        remaining-=n;values+=n;
    }
}

Reader::Reader(Read call,void* context):call_(call),context_(context) {
    require(call_!=nullptr,"missing checkpoint reader");
}
void Reader::bytes(void* data,std::size_t n) {
    if (n) require(data && call_(context_,data,n)==0,"checkpoint read failed");
}
std::uint8_t Reader::get_u8() {std::uint8_t x; bytes(&x,1); return x;}
std::uint32_t Reader::get_u32() {
    unsigned char b[4]; bytes(b,sizeof(b));
    std::uint32_t x=0;
    for (unsigned i=0;i<4;++i) x|=std::uint32_t(b[i])<<(8*i);
    return x;
}
std::uint64_t Reader::get_u64() {
    unsigned char b[8]; bytes(b,sizeof(b));
    std::uint64_t x=0;
    for (unsigned i=0;i<8;++i) x|=std::uint64_t(b[i])<<(8*i);
    return x;
}
double Reader::get_f64() {
    const auto bits=get_u64();
    double x;
    std::memcpy(&x,&bits,sizeof(x));
    return x;
}

void Reader::get_finite_f64s(double* values,std::size_t remaining) {
    require(values||!remaining,"missing checkpoint FP64 output");
    if (little_endian()) {
        while (remaining) {
            const auto n=std::min(remaining,fp64_per_block);
            bytes(values,n*sizeof(double));
            for (std::size_t i=0;i<n;++i)
                require(std::isfinite(values[i]),"nonfinite checkpoint value");
            remaining-=n;values+=n;
        }
        return;
    }
    std::array<unsigned char,wire_block> block;
    while (remaining) {
        const auto n=std::min(remaining,fp64_per_block);
        bytes(block.data(),n*sizeof(double));
        for (std::size_t i=0;i<n;++i) {
            std::uint64_t bits=0;
            for (unsigned j=0;j<8;++j) bits|=std::uint64_t(block[8*i+j])<<(8*j);
            std::memcpy(values+i,&bits,sizeof(bits));
            require(std::isfinite(values[i]),"nonfinite checkpoint value");
        }
        remaining-=n;values+=n;
    }
}

void put_record(Writer& out,const Record& r) {
    std::array<unsigned char,record_wire_bytes> block{};
    unsigned char* at=block.data();
    const auto integer=[&at](std::uint64_t value,unsigned count){
        for (unsigned i=0;i<count;++i) *at++=static_cast<unsigned char>(value>>(8*i));
    };
    const auto number=[&integer](double v){
        std::uint64_t bits; std::memcpy(&bits,&v,8); integer(bits,8);
    };
    // 8 + 3*8 + 6*8 + 6*(2*4 + 2*8) = 224 bytes, no ABI padding.
    integer(r.id,8);
    number(r.time_s);number(r.x_m);number(r.z_m);
    for (double v:r.voltage) number(v);
    for (const auto& d:r.donors) {
        integer(d.left,4);integer(d.right,4);number(d.left_weight);number(d.right_weight);
    }
    out.bytes(block.data(),block.size());
}
Record get_record(Reader& in) {
    std::array<unsigned char,record_wire_bytes> block;
    in.bytes(block.data(),block.size());
    const unsigned char* at=block.data();
    const auto integer=[&at](unsigned count){
        std::uint64_t value=0;
        for (unsigned i=0;i<count;++i) value|=std::uint64_t(*at++)<<(8*i);
        return value;
    };
    const auto number=[&integer](){
        auto bits=integer(8);double v;std::memcpy(&v,&bits,8);return v;
    };
    Record r;
    r.id=integer(8);
    r.time_s=number();r.x_m=number();r.z_m=number();
    for (auto& x:r.voltage) x=number();
    for (auto& d:r.donors) {
        d.left=static_cast<std::uint32_t>(integer(4));
        d.right=static_cast<std::uint32_t>(integer(4));
        d.left_weight=number();d.right_weight=number();
    }
    require(valid(r),"invalid cached MIP record");
    return r;
}

Reservoir::Reservoir(std::uint32_t capacity,double guard_s,std::uint64_t seed)
    :capacity_(capacity),guard_(guard_s),rng_(seed^domain) {
    require(capacity_<=100000 && std::isfinite(guard_) && guard_>=0.,"reservoir limits");
    rows_.reserve(capacity_);
}
std::uint64_t Reservoir::word() {
    // SplitMix64, used only in the reservoir RNG domain.
    std::uint64_t x=(rng_+=0x9e3779b97f4a7c15ULL);
    x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
    x=(x^(x>>27))*0x94d049bb133111ebULL;
    return x^(x>>31);
}
std::uint64_t Reservoir::bounded(std::uint64_t n) {
    // [-n] mod n rejects the excess of the 2**64 equally likely words.
    const std::uint64_t threshold=(0ULL-n)%n;
    std::uint64_t x;
    do {x=word();} while (x<threshold);
    return x%n;
}
void Reservoir::observe(const Record& r) {
    require(valid(r) && (!seen_ || (r.id>last_id_ && r.time_s>=last_time_))
            && seen_!=std::numeric_limits<std::uint64_t>::max(),"unstable MIP order");
    ++seen_;last_id_=r.id;last_time_=r.time_s;
    if (!capacity_) return;
    while (!recent_.empty() && r.time_s-recent_.front().time_s>guard_) recent_.pop_front();
    for (auto it=active_.begin();it!=active_.end();) {
        auto& last=rows_[it->first];
        if (last.center.id!=it->second || r.time_s-last.center.time_s>guard_) {
            it=active_.erase(it);
        } else {
            require(last.after.size()<max_context,"future background context cap");
            last.after.push_back(r);
            ++it;
        }
    }
    const auto slot=seen_<=capacity_?seen_-1:bounded(seen_);
    if (slot<capacity_) {
        Sample value;
        value.center=r;
        value.before.assign(recent_.begin(),recent_.end());
        if (slot==rows_.size()) rows_.push_back(std::move(value)); else rows_[slot]=std::move(value);
        active_.emplace_back(static_cast<std::uint32_t>(slot),r.id);
    }
    require(recent_.size()<max_context,"background ring exceeds cap");
    recent_.push_back(r);
}
void Reservoir::save(Writer& out) const {
    out.put_u64(magic);out.put_u32(capacity_);out.put_f64(guard_);
    out.put_u64(rng_);out.put_u64(seen_);out.put_u64(last_id_);out.put_f64(last_time_);
    out.put_u32(static_cast<std::uint32_t>(rows_.size()));
    for (const auto& s:rows_) {
        put_record(out,s.center);sequence(out,s.before);sequence(out,s.after);
    }
    out.put_u32(static_cast<std::uint32_t>(recent_.size()));
    for (const auto& r:recent_) put_record(out,r);
}
void Reservoir::restore(Reader& in) {
    require(in.get_u64()==magic && in.get_u32()==capacity_ && in.get_f64()==guard_,
            "reservoir checkpoint identity");
    const auto rng=in.get_u64(),seen=in.get_u64(),last_id=in.get_u64();
    const auto t=in.get_f64();
    const auto n=in.get_u32();
    require(n==std::min<std::uint64_t>(seen,capacity_) && std::isfinite(t) && t>=0.,
            "reservoir checkpoint header");
    std::vector<Sample> samples;
    samples.reserve(capacity_);
    for (std::uint32_t i=0;i<n;++i) {
        auto center=get_record(in);
        require(center.id<=last_id && center.time_s<=t,"sample after published clock");
        auto left=sequence(in,center,guard_,true);
        auto right=sequence(in,center,guard_,false);
        require(right.empty() || (right.back().id<=last_id && right.back().time_s<=t),
                "post-sample context after published clock");
        samples.push_back({center,std::move(left),std::move(right)});
    }
    const auto clocks=in.get_u32();
    require(clocks<=max_context && clocks<=seen && (!seen || !capacity_ || clocks>0),
            "background ring checkpoint count");
    std::deque<Record> recent;
    for (std::uint32_t i=0;i<clocks;++i) {
        auto r=get_record(in);
        require(r.id<=last_id && r.time_s<=t && t-r.time_s<=guard_ &&
                (recent.empty() || before(recent.back(),r)),"unordered or stale background checkpoint");
        recent.push_back(r);
    }
    std::vector<std::pair<std::uint32_t,std::uint64_t>> active;
    for (std::uint32_t i=0;i<n;++i)
        if(t-samples[i].center.time_s<=guard_) active.emplace_back(i,samples[i].center.id);
    std::sort(active.begin(),active.end(),[](const auto& a,const auto& b){return a.second<b.second;});
    std::deque<std::pair<std::uint32_t,std::uint64_t>> order(active.begin(),active.end());
    rows_.swap(samples);recent_.swap(recent);active_.swap(order);
    last_time_=t;last_id_=last_id;rng_=rng;seen_=seen;
}
}

