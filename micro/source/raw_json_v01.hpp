#pragma once
#include <cctype>
#include <cstdint>
#include <cmath>
#include <cstdlib>
#include <stdexcept>
#include <string>
#include <vector>
// Cold, nonmutating token spans retain decimal uint64 seeds above INT64_MAX.
// json-c's signed integer storage must never be used for those original bits.
namespace p1raw {
struct Span {const std::string* text;std::size_t begin,end;std::string raw()const{return text->substr(begin,end-begin);}};
inline void whitespace(const std::string& s,std::size_t& i){while(i<s.size()&&std::isspace(static_cast<unsigned char>(s[i])))++i;}
inline std::size_t string_end(const std::string& s,std::size_t i){if(i>=s.size()||s[i]!='"')throw std::runtime_error("RAW_JSON_STRING");for(++i;i<s.size();++i){if(s[i]=='\\'){if(++i>=s.size())break;}else if(s[i]=='"')return i+1;}throw std::runtime_error("RAW_JSON_UNTERMINATED_STRING");}
inline std::size_t end_value(const std::string& s,std::size_t i){whitespace(s,i);if(i>=s.size())throw std::runtime_error("RAW_JSON_EOF");if(s[i]=='"')return string_end(s,i);if(s[i]=='{'||s[i]=='['){const char close=s[i]=='{'?'}':']';++i;for(;;){whitespace(s,i);if(i>=s.size())throw std::runtime_error("RAW_JSON_EOF");if(s[i]==close)return i+1;if(s[i]==','||s[i]==':'){++i;continue;}i=end_value(s,i);}}
  const auto start=i;while(i<s.size()&&s[i]!=','&&s[i]!='}'&&s[i]!=']'&&!std::isspace(static_cast<unsigned char>(s[i])))++i;if(i==start)throw std::runtime_error("RAW_JSON_TOKEN");return i;}
inline Span root(const std::string& s){std::size_t i=0;whitespace(s,i);const auto e=end_value(s,i);std::size_t tail=e;whitespace(s,tail);if(tail!=s.size())throw std::runtime_error("RAW_JSON_TRAILING");return {&s,i,e};}
inline Span member(Span object,const std::string& key){const auto& s=*object.text;std::size_t i=object.begin;if(s[i++]!='{')throw std::runtime_error("RAW_JSON_OBJECT");for(;;){whitespace(s,i);if(i>=object.end||s[i]=='}')throw std::runtime_error("RAW_JSON_MISSING_"+key);if(s[i]==','){++i;continue;}const auto e=string_end(s,i);const auto name=s.substr(i+1,e-i-2);i=e;whitespace(s,i);if(s[i++]!=':')throw std::runtime_error("RAW_JSON_COLON");whitespace(s,i);const auto v=i;i=end_value(s,i);if(name==key)return {&s,v,i};}}
inline std::vector<Span> items(Span array){const auto& s=*array.text;std::size_t i=array.begin;if(s[i++]!='[')throw std::runtime_error("RAW_JSON_ARRAY");std::vector<Span> result;while(i<array.end){whitespace(s,i);if(s[i]==']')return result;if(s[i]==','){++i;continue;}const auto b=i;i=end_value(s,i);result.push_back({&s,b,i});}throw std::runtime_error("RAW_JSON_ARRAY_END");}
inline std::uint64_t u64(Span value){const auto token=value.raw();if(token.empty()||token[0]=='-'||token.find_first_not_of("0123456789")!=std::string::npos)throw std::runtime_error("RAW_JSON_UINT64");std::size_t n;const auto v=std::stoull(token,&n);if(n!=token.size())throw std::runtime_error("RAW_JSON_UINT64_SUFFIX");return v;}
inline double real(Span value){const auto token=value.raw();char* last=nullptr;double x=std::strtod(token.c_str(),&last);if(last!=token.c_str()+token.size()||last==token.c_str()||!std::isfinite(x))throw std::runtime_error("RAW_JSON_FINITE_DOUBLE");return x;}
inline std::string ascii_string(Span value){const auto token=value.raw();if(token.size()<2||token.front()!='"'||token.back()!='"'||token.find('\\')!=std::string::npos)throw std::runtime_error("RAW_JSON_SIMPLE_ID");return token.substr(1,token.size()-2);}
} // namespace p1raw
