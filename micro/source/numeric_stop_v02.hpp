#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <cstddef>
#include <cstdint>
#include <new>
#include <exception>
#include <typeinfo>
namespace p1v02 {
enum class StopReason{none,wall_budget,population_cap,fv_solver,allocation_failure,unknown};
inline const char* name(StopReason r)noexcept{
  switch(r){case StopReason::none:return "NONE";case StopReason::wall_budget:return "WALL_BUDGET_STOP";
  case StopReason::population_cap:return "POPULATION_CAP_STOP";case StopReason::fv_solver:return "FV_SOLVER_STOP";
  case StopReason::allocation_failure:return "ALLOCATION_FAILURE_STOP";default:return "UNKNOWN_EXCEPTION_OR_STOP";}
}
struct StopRecord{StopReason reason=StopReason::none;char stage[128]{},exception_type[48]{},what[256]{};unsigned status=0;std::uint64_t iteration=0;bool text_truncated=false;};
inline thread_local StopRecord first_stop{};
template<std::size_t N>inline void bounded_copy(char(&out)[N],const char*in,bool&truncated)noexcept{
  std::size_t i=0;if(in)for(;i+1<N&&in[i];++i)out[i]=in[i];out[i]=0;if(in&&in[i])truncated=true;
}
inline void clear_stop()noexcept{first_stop=StopRecord{};}
inline p1::Status stop(p1::Status s,StopReason reason,const char*stage,std::uint64_t iteration=0,const char*type="",const char*what="")noexcept{
  if(first_stop.reason==StopReason::none){first_stop.reason=reason;first_stop.status=unsigned(s);first_stop.iteration=iteration;
    bounded_copy(first_stop.stage,stage,first_stop.text_truncated);bounded_copy(first_stop.exception_type,type,first_stop.text_truncated);bounded_copy(first_stop.what,what,first_stop.text_truncated);}
  return s;
}
// Only call from an active catch. A proven bad_alloc is the sole allocation
// label; arbitrary runtime_error/non-std exceptions remain UNKNOWN.
inline p1::Status capture_exception(p1::Status status,const char*stage)noexcept{
  try{throw;}
  catch(const std::bad_alloc&e){return stop(status,StopReason::allocation_failure,stage,0,typeid(e).name(),e.what());}
  catch(const std::exception&e){return stop(status,StopReason::unknown,stage,0,typeid(e).name(),e.what());}
  catch(...){return stop(status,StopReason::unknown,stage,0,"non_std_exception","");}
}
// No heap or std::string even while handling bad_alloc. Bounds include the
// worst-case JSON escaping of every fixed-capacity text field.
inline const char* stop_json(bool diagnostic_fallback=false)noexcept{
  static thread_local char buffer[4096];std::size_t at=0;
  auto append=[&](const char*s)noexcept{for(std::size_t i=0;s[i]&&at+1<sizeof(buffer);++i)buffer[at++]=s[i];};
  auto text=[&](const char*s)noexcept{append("\"");for(std::size_t i=0;s[i];++i){const unsigned char c=s[i];if(c=='"')append("\\\"");else if(c=='\\')append("\\\\");else if(c<32||c>=127){const char hex[]="0123456789abcdef";char value[7]={'\\','u','0','0',hex[c>>4],hex[c&15],0};append(value);}else{char v[2]={char(c),0};append(v);}}append("\"");};
  auto number=[&](std::uint64_t n)noexcept{char digits[24];unsigned count=0;do{digits[count++]=char('0'+n%10);n/=10;}while(n);while(count){char c[2]={digits[--count],0};append(c);}};
  append("{\"reason\":");text(name(first_stop.reason));append(",\"stage\":");text(first_stop.stage);append(",\"exception_type\":");text(first_stop.exception_type);append(",\"exception_what\":");text(first_stop.what);
  append(",\"native_status\":");number(first_stop.status);append(",\"iteration\":");number(first_stop.iteration);append(",\"text_truncated\":");append(first_stop.text_truncated?"true":"false");append(",\"diagnostic_fallback\":");append(diagnostic_fallback?"true":"false");
  append(",\"exception_type_encoding\":\"implementation_typeid_name_not_demangled\",\"scope\":\"first_recorded_failure_site;unrecorded_callee_UNKNOWN;failed_proposal_not_accepted\"}");buffer[at]=0;return buffer;
}
inline const char* fallback_document()noexcept{
  static thread_local char buffer[4608];std::size_t at=0;const char*prefix="{\"schema\":\"P1_V02_DIAGNOSTIC_FALLBACK_NO_ALLOCATION\",\"complete\":false,\"v02_typed_stop\":";
  for(std::size_t i=0;prefix[i];++i)buffer[at++]=prefix[i];const char*body=stop_json(true);for(std::size_t i=0;body[i]&&at+2<sizeof(buffer);++i)buffer[at++]=body[i];buffer[at++]='}';buffer[at]=0;return buffer;
}
} // namespace p1v02
