#pragma once

// Small, owning JSON tree for the native driver's control/result objects.
// Its adapter surface matches only the calls used by the inherited C++ core.
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <cstdlib>
#include <iomanip>
#include <limits>
#include <locale>
#include <memory>
#include <sstream>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

enum json_type {json_type_null, json_type_boolean, json_type_double, json_type_int,
                json_type_object, json_type_array, json_type_string};
constexpr int JSON_C_TO_STRING_PLAIN = 0;
constexpr int JSON_C_TO_STRING_PRETTY = 2;
struct json_object;
inline int json_object_put(json_object* p);

struct json_object {
    explicit json_object(json_type kind, std::string atom = {})
        :kind(kind),atom(std::move(atom)) {}
    ~json_object() {
        for (auto* child : elements) json_object_put(child);
        for (auto& entry : fields) json_object_put(entry.second);
    }
    json_type kind;
    std::size_t owners=1;
    std::string atom,printed;
    std::vector<json_object*> elements;
    std::vector<std::pair<std::string,json_object*>> fields;
};

inline int json_object_put(json_object* p) {
    if (p && --p->owners==0) { delete p; return 1; }
    return 0;
}
inline json_object* json_object_get(json_object* p) { if (p) ++p->owners; return p; }
inline bool json_object_is_type(const json_object* p,json_type t) {
    return p ? p->kind==t : t==json_type_null;
}
inline json_object* json_object_new_object() {return new json_object(json_type_object);}
inline json_object* json_object_new_array() {return new json_object(json_type_array);}
inline json_object* json_object_new_boolean(bool x) {return new json_object(json_type_boolean,x?"true":"false");}
inline json_object* json_object_new_int64(std::int64_t x) {return new json_object(json_type_int,std::to_string(x));}
inline json_object* json_object_new_int(int x) {return json_object_new_int64(x);}
inline json_object* json_object_new_string_len(const char* s,int n) {
    return new json_object(json_type_string,std::string(s,n));
}
inline json_object* json_object_new_string(const char* s) {return new json_object(json_type_string,s);}
inline json_object* json_object_new_double(double x) {
    if (!std::isfinite(x)) return nullptr;
    std::ostringstream os;
    os.imbue(std::locale::classic());
    os << std::setprecision(std::numeric_limits<double>::max_digits10) << x;
    return new json_object(json_type_double,os.str());
}

namespace p1portable {
struct JsonDrop {
    void operator()(json_object* p) const { json_object_put(p); }
};
using JsonOwner=std::unique_ptr<json_object,JsonDrop>;
} // namespace p1portable

inline int json_object_object_add(json_object* p,const char* key,json_object* v) {
    p1portable::JsonOwner incoming(v);
    if (!p || p->kind!=json_type_object) throw std::invalid_argument("JSON add needs object");
    for (auto& entry : p->fields) if (entry.first==key) {
        incoming.release();
        json_object_put(entry.second);
        entry.second=v;
        return 0;
    }
    p->fields.emplace_back(key,v);
    incoming.release();
    return 0;
}
inline bool json_object_object_get_ex(const json_object* p,const char* key,json_object** out) {
    if (!p || p->kind!=json_type_object) return false;
    for (const auto& entry : p->fields) if (entry.first==key) {
        if (out) *out=entry.second;
        return true;
    }
    return false;
}
inline int json_object_array_add(json_object* p,json_object* v) {
    p1portable::JsonOwner incoming(v);
    if (!p || p->kind!=json_type_array) throw std::invalid_argument("JSON add needs array");
    p->elements.push_back(v);
    incoming.release();
    return 0;
}
inline std::size_t json_object_array_length(const json_object* p) {
    return p && p->kind==json_type_array ? p->elements.size() : 0;
}
inline json_object* json_object_array_get_idx(const json_object* p,std::size_t i) {
    return i<json_object_array_length(p) ? p->elements[i] : nullptr;
}
inline double json_object_get_double(const json_object* p) {
    if (!p) return 0.;
    if (p->kind==json_type_boolean) return p->atom=="true" ? 1. : 0.;
    char* last=nullptr;
    const double x=std::strtod(p->atom.c_str(),&last);
    return last==p->atom.c_str()+p->atom.size() ? x : 0.;
}

namespace p1portable {
inline bool digit(char c) {return c>='0' && c<='9';}
inline void append_utf8(std::string& s,std::uint32_t p) {
    if (p<0x80) s+=static_cast<char>(p);
    else if (p<0x800) {
        s+=static_cast<char>(0xc0|(p>>6));
        s+=static_cast<char>(0x80|(p&63));
    } else if (p<0x10000) {
        s+=static_cast<char>(0xe0|(p>>12));
        s+=static_cast<char>(0x80|((p>>6)&63));
        s+=static_cast<char>(0x80|(p&63));
    } else {
        s+=static_cast<char>(0xf0|(p>>18));
        s+=static_cast<char>(0x80|((p>>12)&63));
        s+=static_cast<char>(0x80|((p>>6)&63));
        s+=static_cast<char>(0x80|(p&63));
    }
}

class JsonDecoder {
    const std::string& src_;
    std::size_t at_=0;
    [[noreturn]] static void bad() {throw std::runtime_error("invalid portable JSON");}
    char first() const {return at_<src_.size()?src_[at_]:'\0';}
    void spaces() {while (first()==' '||first()=='\t'||first()=='\r'||first()=='\n') ++at_;}
    bool take(char c) {if (first()!=c) return false; ++at_;return true;}
    void expect(char c) {if (!take(c)) bad();}
    void literal(const char* token) {
        while (*token) if (!take(*token++)) bad();
    }
    std::uint32_t hex4() {
        std::uint32_t n=0;
        for (unsigned i=0;i<4;++i) {
            const char c=first();
            if (digit(c)) n=16*n+(c-'0');
            else if (c>='a'&&c<='f') n=16*n+10+c-'a';
            else if (c>='A'&&c<='F') n=16*n+10+c-'A';
            else bad();
            ++at_;
        }
        return n;
    }
    JsonOwner number() {
        const auto start=at_;
        take('-');
        if (!take('0')) {
            if (!digit(first())) bad();
            while (digit(first())) ++at_;
        }
        bool fractional=false;
        if (take('.')) {
            fractional=true;
            if (!digit(first())) bad();
            while (digit(first())) ++at_;
        }
        if (take('e')||take('E')) {
            fractional=true;
            if (!take('+')) take('-');
            if (!digit(first())) bad();
            while (digit(first())) ++at_;
        }
        return JsonOwner(new json_object(fractional?json_type_double:json_type_int,
                                         src_.substr(start,at_-start)));
    }
    JsonOwner value(unsigned depth) {
        if (depth>96) bad();
        spaces();
        if (first()=='"') return JsonOwner(new json_object(json_type_string,string()));
        if (take('{')) {
            JsonOwner out(json_object_new_object());
            spaces();
            if (take('}')) return out;
            do {
                spaces();
                const auto key=string();
                spaces();
                expect(':');
                if (key.find('\0')!=std::string::npos || json_object_object_get_ex(out.get(),key.c_str(),nullptr))
                    bad();
                json_object_object_add(out.get(),key.c_str(),value(depth+1).release());
                spaces();
            } while (take(','));
            expect('}');
            return out;
        }
        if (take('[')) {
            JsonOwner out(json_object_new_array());
            spaces();
            if (take(']')) return out;
            do {
                json_object_array_add(out.get(),value(depth+1).release());
                spaces();
            } while (take(','));
            expect(']');
            return out;
        }
        if (first()=='n') { literal("null"); return {}; }
        if (first()=='t') { literal("true"); return JsonOwner(json_object_new_boolean(true)); }
        if (first()=='f') { literal("false"); return JsonOwner(json_object_new_boolean(false)); }
        return number();
    }
 public:
    explicit JsonDecoder(const std::string& s):src_(s) {}
    std::string string() {
        expect('"');
        std::string s;
        while (!take('"')) {
            const char c=first();
            if (static_cast<unsigned char>(c)<0x20) bad();
            ++at_;
            if (c!='\\') {s+=c;continue;}
            const char escaped=first();
            ++at_;
            switch (escaped) {
            case '"':case '\\':case '/': s+=escaped;break;
            case 'b':s+='\b';break;
            case 'f':s+='\f';break;
            case 'n':s+='\n';break;
            case 'r':s+='\r';break;
            case 't':s+='\t';break;
            case 'u': {
                auto code=hex4();
                if (code>=0xd800&&code<=0xdbff) {
                    expect('\\');expect('u');
                    const auto low=hex4();
                    if (low<0xdc00||low>0xdfff) bad();
                    code=0x10000+((code-0xd800)<<10)+low-0xdc00;
                } else if (code>=0xdc00&&code<=0xdfff) bad();
                append_utf8(s,code);
                break;
            }
            default:bad();
            }
        }
        return s;
    }
    JsonOwner document() {
        auto result=value(0);
        spaces();
        if (at_!=src_.size()) bad();
        return result;
    }
};
inline std::string decode_json_string(const std::string& s) {
    const auto value=JsonDecoder(s).document();
    if (!value||value->kind!=json_type_string||value->atom.find('\0')!=std::string::npos)
        throw std::runtime_error("invalid JSON string field");
    return value->atom;
}
inline void json_quote(std::string& out,const std::string& text) {
    const char hex[]="0123456789abcdef";
    out+='"';
    for (unsigned char c : text) {
        if (c=='"'||c=='\\') {out+='\\';out+=char(c);}
        else if (c<0x20) {out+="\\u00";out+=hex[c>>4];out+=hex[c&15];}
        else out+=char(c);
    }
    out+='"';
}
inline void json_render(std::string& out,const json_object* p) {
    if (!p) {out+="null";return;}
    if (p->kind==json_type_string) {json_quote(out,p->atom);return;}
    if (p->kind==json_type_object) {
        out+='{';
        bool comma=false;
        for (const auto& entry:p->fields) {
            if (comma) out+=',';
            comma=true;
            json_quote(out,entry.first);
            out+=':';
            json_render(out,entry.second);
        }
        out+='}';
    } else if (p->kind==json_type_array) {
        out+='[';
        bool comma=false;
        for (const auto* item:p->elements) {
            if (comma) out+=',';
            comma=true;
            json_render(out,item);
        }
        out+=']';
    } else out+=p->atom;
}
} // namespace p1portable

inline const char* json_object_to_json_string_ext(json_object* p,int) {
    if (!p) return "null";
    p->printed.clear();
    p1portable::json_render(p->printed,p);
    return p->printed.c_str();
}
inline const char* json_object_get_string(json_object* p) {
    if (!p) return nullptr;
    return p->kind==json_type_string ? p->atom.c_str() : json_object_to_json_string_ext(p,0);
}
inline json_object* json_tokener_parse(const char* s) {
    if (!s) return nullptr;
    try {
        const std::string content(s);
        return p1portable::JsonDecoder(content).document().release();
    } catch (const std::runtime_error&) {
        return nullptr;
    }
}
