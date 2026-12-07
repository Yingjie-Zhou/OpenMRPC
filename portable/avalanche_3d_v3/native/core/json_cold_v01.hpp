#pragma once
#include "portable_json.hpp"
#include <memory>
#include <stdexcept>
#include <string>
namespace p1cold {
struct Release {void operator()(json_object* p)const{if(p)json_object_put(p);}};
using Json=std::unique_ptr<json_object,Release>;
inline Json parse(const std::string& text){Json p(json_tokener_parse(text.c_str()));if(!p||!json_object_is_type(p.get(),json_type_object))throw std::runtime_error("JSON_COLD_OBJECT");return p;}
inline json_object* get(json_object* p,const char* key){json_object* v=nullptr;if(!json_object_object_get_ex(p,key,&v))return nullptr;return v;}
inline double number(json_object* p,const char* key,double fallback){auto v=get(p,key);return v?json_object_get_double(v):fallback;}
inline std::string text(json_object* p,const char* key,const char* fallback=""){auto v=get(p,key);return v?json_object_get_string(v):fallback;}
} // namespace p1cold
