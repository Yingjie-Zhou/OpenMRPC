#pragma once

// SHA-256 as specified by FIPS 180-4, implemented using uint32_t operations.
#include <algorithm>
#include <array>
#include <cstddef>
#include <cstdint>
#include <cstring>

constexpr std::size_t SHA256_DIGEST_LENGTH = 32;
struct SHA256_CTX {
    std::array<std::uint32_t, 8> digest{};
    std::array<unsigned char, 64> block{};
    std::uint64_t total = 0;
    std::size_t used = 0;
};

namespace p1portable {
inline std::uint32_t rotr(std::uint32_t x, unsigned n) {
    return (x >> n) | (x << (32 - n));
}
inline void sha256_block(SHA256_CTX& ctx, const unsigned char* p) {
    static constexpr std::uint32_t K[] = {
        0x428a2f98,0x71374491,0xb5c0fbcf,0xe9b5dba5,0x3956c25b,0x59f111f1,0x923f82a4,0xab1c5ed5,
        0xd807aa98,0x12835b01,0x243185be,0x550c7dc3,0x72be5d74,0x80deb1fe,0x9bdc06a7,0xc19bf174,
        0xe49b69c1,0xefbe4786,0x0fc19dc6,0x240ca1cc,0x2de92c6f,0x4a7484aa,0x5cb0a9dc,0x76f988da,
        0x983e5152,0xa831c66d,0xb00327c8,0xbf597fc7,0xc6e00bf3,0xd5a79147,0x06ca6351,0x14292967,
        0x27b70a85,0x2e1b2138,0x4d2c6dfc,0x53380d13,0x650a7354,0x766a0abb,0x81c2c92e,0x92722c85,
        0xa2bfe8a1,0xa81a664b,0xc24b8b70,0xc76c51a3,0xd192e819,0xd6990624,0xf40e3585,0x106aa070,
        0x19a4c116,0x1e376c08,0x2748774c,0x34b0bcb5,0x391c0cb3,0x4ed8aa4a,0x5b9cca4f,0x682e6ff3,
        0x748f82ee,0x78a5636f,0x84c87814,0x8cc70208,0x90befffa,0xa4506ceb,0xbef9a3f7,0xc67178f2,
    };
    std::uint32_t w[64];
    for (unsigned i = 0; i < 16; ++i)
        w[i] = (std::uint32_t(p[4*i]) << 24) | (std::uint32_t(p[4*i+1]) << 16) |
               (std::uint32_t(p[4*i+2]) << 8) | std::uint32_t(p[4*i+3]);
    for (unsigned i = 16; i < 64; ++i) {
        const auto a = w[i-15], b = w[i-2];
        w[i] = w[i-16] + (rotr(a,7)^rotr(a,18)^(a>>3)) + w[i-7] +
               (rotr(b,17)^rotr(b,19)^(b>>10));
    }
    auto a = ctx.digest[0], b = ctx.digest[1], c = ctx.digest[2], d = ctx.digest[3];
    auto e = ctx.digest[4], f = ctx.digest[5], g = ctx.digest[6], h = ctx.digest[7];
    for (unsigned i = 0; i < 64; ++i) {
        const auto t1 = h + (rotr(e,6)^rotr(e,11)^rotr(e,25)) + ((e&f)^((~e)&g)) + K[i] + w[i];
        const auto t2 = (rotr(a,2)^rotr(a,13)^rotr(a,22)) + ((a&b)^(a&c)^(b&c));
        h=g;g=f;f=e;e=d+t1;d=c;c=b;b=a;a=t1+t2;
    }
    const std::uint32_t acc[] = {a,b,c,d,e,f,g,h};
    for (unsigned i=0;i<8;++i) ctx.digest[i]+=acc[i];
}
} // namespace p1portable

inline int SHA256_Init(SHA256_CTX* ctx) {
    *ctx = SHA256_CTX{};
    ctx->digest = {{0x6a09e667,0xbb67ae85,0x3c6ef372,0xa54ff53a,
                    0x510e527f,0x9b05688c,0x1f83d9ab,0x5be0cd19}};
    return 1;
}
inline int SHA256_Update(SHA256_CTX* ctx, const void* data, std::size_t len) {
    const auto* p = static_cast<const unsigned char*>(data);
    ctx->total+=len;
    if (ctx->used) {
        const auto n=std::min(len,64-ctx->used);
        if (n) { std::memcpy(ctx->block.data()+ctx->used,p,n);p+=n; }
        ctx->used+=n;
        len-=n;
        if (ctx->used!=64) return 1;
        p1portable::sha256_block(*ctx,ctx->block.data());
        ctx->used=0;
    }
    for (;len>=64;p+=64,len-=64) p1portable::sha256_block(*ctx,p);
    if (len) std::memcpy(ctx->block.data(),p,len);
    ctx->used=len;
    return 1;
}
inline int SHA256_Final(unsigned char* out,SHA256_CTX* ctx) {
    const auto bits=ctx->total*8;
    ctx->block[ctx->used++]=0x80;
    if (ctx->used>56) {
        std::fill(ctx->block.begin()+ctx->used,ctx->block.end(),0);
        p1portable::sha256_block(*ctx,ctx->block.data());
        ctx->used=0;
    }
    std::fill(ctx->block.begin()+ctx->used,ctx->block.begin()+56,0);
    for (unsigned i=0;i<8;++i) ctx->block[63-i]=static_cast<unsigned char>(bits>>(8*i));
    p1portable::sha256_block(*ctx,ctx->block.data());
    for (unsigned i=0;i<32;++i)
        out[i]=static_cast<unsigned char>(ctx->digest[i/4]>>(24-8*(i%4)));
    return 1;
}
inline unsigned char* SHA256(const unsigned char* data,std::size_t bytes,unsigned char* out) {
    SHA256_CTX ctx;
    SHA256_Init(&ctx);
    SHA256_Update(&ctx,data,bytes);
    SHA256_Final(out,&ctx);
    return out;
}
