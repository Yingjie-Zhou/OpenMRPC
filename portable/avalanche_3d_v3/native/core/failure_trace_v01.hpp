#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include "numeric_stop_v02.hpp"
#include <cstring>
#include <iomanip>
#include <initializer_list>
#include <sstream>
#include <string>
#include <utility>
namespace p1trace {
inline thread_local std::string math_failure;
inline std::string escaped(const std::string& value){std::string out;for(char c:value){if(c=='"'||c=='\\')out+='\\';if(static_cast<unsigned char>(c)<32){out+='?';}else out+=c;}return out;}
inline std::string values(std::initializer_list<std::pair<const char*,double>> fields){std::ostringstream out;out<<'[';bool first=true;for(const auto& field:fields){if(!first)out<<',';first=false;std::uint64_t bits;std::memcpy(&bits,&field.second,8);out<<"{\"name\":\""<<field.first<<"\",\"decimal\":\""<<std::setprecision(17)<<std::dec<<field.second<<"\",\"bits_hex\":\"0x"<<std::hex<<std::setw(16)<<std::setfill('0')<<bits<<"\"}";}out<<']';return out.str();}
inline p1::Status fail(const char* stage,std::initializer_list<std::pair<const char*,double>> fields)noexcept{p1v02::stop(p1::Status::nonfinite,p1v02::StopReason::unknown,stage);try{math_failure="{\"stage\":\""+std::string(stage)+"\",\"operands\":"+values(fields)+"}";}catch(...){math_failure.clear();}return p1::Status::nonfinite;}
} // namespace p1trace
