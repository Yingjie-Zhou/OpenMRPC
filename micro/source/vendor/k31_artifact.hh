#ifndef K31_ARTIFACT_HH
#define K31_ARTIFACT_HH
#include "k31_joint.hh"
#include <fstream>
#include <cstdlib>
#include <map>
#include <sstream>
#include <utility>

namespace k31 {
namespace artifact_detail {
inline std::vector<std::string> split(const std::string& line) {
  std::vector<std::string> fields; std::istringstream in(line); std::string value;
  while(std::getline(in,value,'\t')) fields.push_back(value);
  return fields;
}
inline std::uint64_t natural(const std::string& value) {
  if(value.empty()||value.front()=='-') throw std::runtime_error("invalid natural");
  std::size_t used=0; const auto n=std::stoull(value,&used);
  if(used!=value.size()) throw std::runtime_error("invalid integer suffix");
  return n;
}
inline double real(const std::string& value) {
  char* end=nullptr; const double x=std::strtod(value.c_str(),&end);
  if(end!=value.c_str()+value.size()||end==value.c_str()||!std::isfinite(x))
    throw std::runtime_error("invalid real");
  return x;
}
inline int integer(const std::string& value) {
  std::size_t used=0; const auto n=std::stoll(value,&used);
  if(used!=value.size()||n<std::numeric_limits<int>::min()||n>std::numeric_limits<int>::max())
    throw std::runtime_error("invalid signed integer");
  return static_cast<int>(n);
}
inline bool boolean(const std::string& value) {
  const auto n=natural(value);
  if(n>1) throw std::runtime_error("invalid Boolean");
  return n!=0;
}
inline std::map<std::string,std::string> meta(const std::string& path) {
  std::ifstream in(path); if(!in)throw std::runtime_error("cannot open "+path);
  std::map<std::string,std::string> values; std::string line;
  while(std::getline(in,line)) {
    if(line.empty())continue;
    const auto pair=split(line);
    if(pair.size()!=2||!values.emplace(pair[0],pair[1]).second)
      throw std::runtime_error("invalid/duplicate metadata row "+path);
  }
  return values;
}
inline std::vector<std::map<std::string,std::string>> rows(const std::string& path) {
  std::ifstream in(path); if(!in)throw std::runtime_error("cannot open "+path);
  std::string line; if(!std::getline(in,line))throw std::runtime_error("empty "+path);
  const auto keys=split(line); std::vector<std::map<std::string,std::string>> result;
  while(std::getline(in,line)) {
    if(line.empty())continue;
    const auto values=split(line);
    if(values.size()!=keys.size())throw std::runtime_error("TSV column count "+path);
    std::map<std::string,std::string> row;
    for(std::size_t j=0;j<keys.size();++j)
      if(!row.emplace(keys[j],values[j]).second)throw std::runtime_error("duplicate TSV key");
    result.push_back(std::move(row));
  }
  return result;
}
inline std::vector<double> binary(const std::string& path,std::size_t n) {
  static_assert(sizeof(double)==8,"requires IEEE binary64");
  static_assert(std::numeric_limits<double>::is_iec559,"requires IEEE binary64");
  const std::uint16_t endian=1;
  if(*reinterpret_cast<const unsigned char*>(&endian)!=1)
    throw std::runtime_error("artifact loader requires little-endian host");
  if(!n)return {};
  if(n>std::vector<double>().max_size()||n>std::size_t(std::numeric_limits<std::streamsize>::max()/8))
    throw std::runtime_error("binary allocation size overflow");
  std::ifstream in(path,std::ios::binary|std::ios::ate);
  if(!in||in.tellg()!=std::streampos(n*8))throw std::runtime_error("binary file byte count "+path);
  std::vector<double> values(n); in.seekg(0);
  in.read(reinterpret_cast<char*>(values.data()),std::streamsize(n*8));
  if(!in)throw std::runtime_error("binary file read "+path);
  return values;
}
} // namespace artifact_detail

// Immutable export31 schema v1. Throws on unsupported physics/domain/format;
// no auto-reinitialization and no SDK symbols, system calls, or subprocesses.
inline Tables load_artifact(const std::string& directory) {
  using namespace artifact_detail;
  const auto m=meta(directory+"/meta.tsv");
  if(natural(m.at("schema_version"))!=1||!boolean(m.at("endian_little"))||natural(m.at("float_bytes"))!=8)
    throw std::runtime_error("unsupported collision artifact format");
  if(real(m.at("small"))!=small)throw std::runtime_error("native floor mismatch");
  Tables t;
  const auto nl=natural(m.at("nlinear")),ng=natural(m.at("nlog")),nc=natural(m.at("nterms"));
  const auto ngas=natural(m.at("ngas"));
  if(nl>std::numeric_limits<std::size_t>::max()||ng>std::numeric_limits<std::size_t>::max()||
     nc>std::numeric_limits<std::size_t>::max()||ngas>std::numeric_limits<std::size_t>::max())
    throw std::runtime_error("artifact index size overflow");
  t.n_linear=static_cast<std::size_t>(nl); t.n_log=static_cast<std::size_t>(ng);
  if(!nc||nl>std::numeric_limits<std::size_t>::max()/nc||ng>std::numeric_limits<std::size_t>::max()/nc)
    throw std::runtime_error("artifact table dimension overflow");
  t.max_energy=real(m.at("emax")); t.e_high=real(m.at("ehigh"));
  t.e_high_log=real(m.at("ehighlog")); t.e_step_inv=real(m.at("invstep"));
  t.ln_step=real(m.at("lnstep")); t.cf_null=real(m.at("nullrate"));
  t.use_anisotropic=boolean(m.at("use_anisotropic"));
  t.use_opal_beaty=boolean(m.at("use_opal_beaty"));
  t.use_green_sawada=boolean(m.at("use_green_sawada"));
  t.use_penning=boolean(m.at("penning")); t.use_deexcitation=boolean(m.at("deexcitation"));
  t.use_thermal=boolean(m.at("thermal"));
  for(const auto& r:rows(directory+"/gases.tsv")) {
    if(natural(r.at("gas"))!=t.gases.size())throw std::runtime_error("unordered gas rows");
    Gas g; g.name=r.at("name"); g.fraction=real(r.at("fraction"));
    g.mgas=real(r.at("mgas")); g.rgas=real(r.at("rgas")); g.s2=real(r.at("s2"));
    g.ion_potential=real(r.at("ionPot")); g.has_green_sawada=boolean(r.at("hasGreenSawada"));
    g.green_sawada={{real(r.at("gs")),real(r.at("gb")),real(r.at("ts")),real(r.at("ta")),real(r.at("tb"))}};
    t.gases.push_back(std::move(g));
  }
  for(const auto& r:rows(directory+"/channels.tsv")) {
    if(natural(r.at("channel"))!=t.channels.size())throw std::runtime_error("unordered channel rows");
    Channel c; c.cs_type=integer(r.at("csType")); c.scatter_model=integer(r.at("scatModel"));
    c.loss_eV=real(r.at("energyLoss")); c.opal_w_eV=real(r.at("wOpalBeaty"));
    c.fluorescence_yield=real(r.at("yFluorescence"));
    c.n_auger1=natural(r.at("nAuger1")); c.n_auger2=natural(r.at("nAuger2"));
    c.n_fluorescence=natural(r.at("nFluorescence")); c.e_auger1=real(r.at("eAuger1"));
    c.e_auger2=real(r.at("eAuger2")); c.e_fluorescence=real(r.at("eFluorescence"));
    c.r_penning=real(r.at("rPenning")); c.lambda_penning=real(r.at("lambdaPenning"));
    if(c.cs_type<0||natural(r.at("gas"))!=std::uint64_t(c.cs_type/7)||
       natural(r.at("type"))!=std::uint64_t(c.cs_type%7))throw std::runtime_error("gas/type metadata mismatch");
    t.channels.push_back(std::move(c));
  }
  if(t.gases.size()!=ngas||t.channels.size()!=nc)throw std::runtime_error("artifact row count mismatch");
  t.total_linear=binary(directory+"/linear_total.bin",t.n_linear);
  t.cdf_linear=binary(directory+"/linear_cdf.bin",t.n_linear*nc);
  t.cut_linear=binary(directory+"/linear_cut.bin",t.n_linear*nc);
  t.par_linear=binary(directory+"/linear_par.bin",t.n_linear*nc);
  t.total_log=binary(directory+"/log_total.bin",t.n_log);
  t.cdf_log=binary(directory+"/log_cdf.bin",t.n_log*nc);
  t.cut_log=binary(directory+"/log_cut.bin",t.n_log*nc);
  t.par_log=binary(directory+"/log_par.bin",t.n_log*nc);
  validate_tables(t); return t;
}
} // namespace k31
#endif
