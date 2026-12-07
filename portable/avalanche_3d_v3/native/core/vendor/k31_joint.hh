#ifndef K31_JOINT_HH
#define K31_JOINT_HH

// K31 standalone expression of the frozen Garfield++ collision algorithms.
// Algorithm sources: MediumMagboltz.cc::ElectronCollision;
// AvalancheMicroscopic.cc::MakePoint; Random.hh::RndmDirection.
// Their original author/provenance and unresolved distribution licence are
// recorded in ../provenance/SOURCE_AND_RIGHTS31.md. No Magboltz code is linked.
// This is SHARED_PHYSICS_INDEPENDENT_SOLVER, not independent cross-section truth.

#include <algorithm>
#include <array>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <limits>
#include <stdexcept>
#include <string>
#include <vector>

namespace k31 {

constexpr double small = 1.e-20;
constexpr double two_pi = 6.283185307179586476925286766559;
enum CollisionType { elastic=0, ionisation=1, attachment=2, inelastic=3,
                     excitation=4, superelastic=5, virtual_collision=6 };

struct Input { double E=0.1, kx=0., ky=0., kz=1.; };
struct Gas {
  std::string name;
  double fraction=0.;
  double mgas=0., rgas=1., s2=0., ion_potential=0.;
  std::array<double, 5> green_sawada{{0.,0.,0.,0.,0.}};
  bool has_green_sawada=false;
};
struct Channel {
  std::int32_t cs_type=0, scatter_model=0;
  double loss_eV=0., opal_w_eV=1., fluorescence_yield=0.;
  std::uint64_t n_auger1=0, n_auger2=0, n_fluorescence=0;
  double e_auger1=0., e_auger2=0., e_fluorescence=0.;
  double r_penning=0., lambda_penning=0.;
};
struct Tables {
  double max_energy=0., e_high=0., e_high_log=0., e_step_inv=0., ln_step=0., cf_null=0.;
  std::size_t n_linear=0, n_log=0;
  bool use_anisotropic=true, use_opal_beaty=true, use_green_sawada=false;
  bool use_penning=false, use_deexcitation=false, use_thermal=false;
  std::vector<Gas> gases;
  std::vector<Channel> channels;
  std::vector<double> total_linear, total_log; // total_log stores log(rate/ns^-1)
  std::vector<double> cdf_linear, cdf_log, cut_linear, par_linear,
                      cut_log, par_log; // row-major energy x channel
};

struct EnergyLedger {
  double incident=0.;
  double configured_loss=0.;       // stored native loss (threshold / rgas)
  double nominal_threshold=0.;     // configured_loss * rgas, may be negative
  double effective_loss=0.;        // after native threshold clamps + sharing
  double primary_secondary=0.;
  double cascade_secondary=0.;
  double loss_over_rgas=0.;
  double native_recoil=0.;
  double mother_floor_added=0.;
  double analytic_mother_balance=0.; // E - E_m - loss/rgas - recoil + floor
  // Physical balance against nominal threshold; it need not vanish in native
  // finite-mass/floor conventions. Cascades release part of shell threshold.
  double nominal_internal_after_cascade=0.;
  double nominal_energy_defect=0.;
  double attachment_removed_kinetic=0.;
  std::uint64_t loss_clamps=0, secondary_floors=0, mother_floors=0;
};
struct Outcome {
  std::size_t channel=0, gas=0;
  int type=0;
  bool mother_alive=true, fluorescence=false, native_polar_axis=false;
  Input mother;
  std::vector<Input> children;
  std::uint64_t positive_ion_products_native=0, negative_ion_products_native=0;
  // Units e. For cascade K>1 native emits only one Ion object: retain both.
  std::uint64_t positive_charge_e=0, negative_charge_e=0;
  std::uint64_t rng_draws=0;
  EnergyLedger energy;
};

inline void require_finite(double x, const char* what) {
  if (!std::isfinite(x)) throw std::runtime_error(std::string("nonfinite ")+what);
}
inline void validate_input(const Input& s) {
  require_finite(s.E,"energy"); require_finite(s.kx,"kx");
  require_finite(s.ky,"ky"); require_finite(s.kz,"kz");
  if (!(s.E>0.)) throw std::runtime_error("electron energy must be positive");
  const double norm2=s.kx*s.kx+s.ky*s.ky+s.kz*s.kz;
  if (std::abs(norm2-1.)>1.e-10) throw std::runtime_error("direction not normalized");
}
inline void validate_tables(const Tables& t) {
  if (t.use_penning||t.use_deexcitation||t.use_thermal)
    throw std::runtime_error("unsupported enabled Penning/deexcitation/thermal");
  if (t.channels.empty()||t.gases.empty()||!t.n_linear)
    throw std::runtime_error("empty collision artifact");
  for (double x:{t.max_energy,t.e_high,t.e_step_inv,t.cf_null})
    if (!(x>0.)||!std::isfinite(x)) throw std::runtime_error("invalid table scalar");
  if (t.n_log&&(!(t.ln_step>0.)||!std::isfinite(t.ln_step)))
    throw std::runtime_error("invalid log spacing");
  require_finite(t.e_high_log,"log high energy");
  const auto nc=t.channels.size();
  if (t.n_linear>std::numeric_limits<std::size_t>::max()/nc ||
      t.n_log>std::numeric_limits<std::size_t>::max()/nc)
    throw std::runtime_error("collision table dimension overflow");
  if (t.total_linear.size()!=t.n_linear || t.total_log.size()!=t.n_log ||
      t.cdf_linear.size()!=t.n_linear*nc || t.cut_linear.size()!=t.n_linear*nc ||
      t.par_linear.size()!=t.n_linear*nc || t.cdf_log.size()!=t.n_log*nc ||
      t.cut_log.size()!=t.n_log*nc || t.par_log.size()!=t.n_log*nc)
    throw std::runtime_error("collision table shape mismatch");
  for(double rate:t.total_linear)
    if(!std::isfinite(rate)||rate<0.)throw std::runtime_error("invalid linear total rate");
  for(double lograte:t.total_log)
    if(!std::isfinite(lograte)||!std::isfinite(std::exp(lograte)))
      throw std::runtime_error("invalid logarithmic total rate");
  if(t.n_log&&!(t.total_linear.back()>0.))
    throw std::runtime_error("nonpositive linear/log total rate interface");
  for (const auto& c:t.channels) {
    if (c.cs_type<0||std::size_t(c.cs_type/7)>=t.gases.size())
      throw std::runtime_error("invalid gas/type index");
    if (c.scatter_model<0||c.scatter_model>2)
      throw std::runtime_error("unsupported angular model");
    for(double x:{c.loss_eV,c.opal_w_eV,c.fluorescence_yield,c.e_auger1,
                  c.e_auger2,c.e_fluorescence}) require_finite(x,"channel");
    if(c.fluorescence_yield<0.||c.fluorescence_yield>1.)
      throw std::runtime_error("invalid fluorescence probability");
  }
  for (const auto& g:t.gases) {
    if (!(g.rgas>=1.)||!std::isfinite(g.rgas)||g.s2<0.||!std::isfinite(g.s2))
      throw std::runtime_error("invalid recoil constants");
  }
  for (std::size_t part=0;part<2;++part) {
    const auto nr=part?t.n_log:t.n_linear;
    const auto& cdf=part?t.cdf_log:t.cdf_linear;
    const auto& cut=part?t.cut_log:t.cut_linear;
    const auto& par=part?t.par_log:t.par_linear;
    for (std::size_t row=0;row<nr;++row) {
      double prev=0.;
      for (std::size_t j=0;j<nc;++j) {
        const auto k=row*nc+j;
        if(!std::isfinite(cdf[k])||cdf[k]<prev||cdf[k]>1.+1.e-12)
          throw std::runtime_error("invalid cumulative channel probability");
        require_finite(cut[k],"scatter cut"); require_finite(par[k],"scatter par");
        prev=cdf[k];
      }
      if (std::abs(prev-1.)>1.e-10) throw std::runtime_error("CDF does not end at 1");
    }
  }
}

struct Row { bool logarithmic=false; std::size_t index=0; };
inline Row row_at(const Tables& t,double e) {
  if (!(e>0.)||!std::isfinite(e)||e>=t.max_energy)
    throw std::runtime_error("ENERGY_DOMAIN_ESCAPE: extend offline artifact");
  if (e<t.e_high) {
    const double z=e*t.e_step_inv;
    if(!std::isfinite(z)||z<0.||z>=double(t.n_linear))
      throw std::runtime_error("linear collision row out of range");
    return {false,static_cast<std::size_t>(z)};
  }
  if (!t.n_log) {
    // At e==emax==ehigh the native branch has an unbuilt log row. A frozen
    // standalone table must not silently change to its last linear row.
    throw std::runtime_error("ENERGY_GRID_ENDPOINT_UNSUPPORTED: no log table");
  }
  const double z=std::log(e/t.e_high)/t.ln_step;
  if(!std::isfinite(z)||z<0.) throw std::runtime_error("invalid logarithmic row");
  return {true,static_cast<std::size_t>(std::min(z,double(t.n_log-1)))};
}
inline double total_rate(const Tables& t,double e) {
  const auto row=row_at(t,e);
  if(!row.logarithmic) {
    const double rate=t.total_linear.at(row.index);
    if(!std::isfinite(rate)||rate<0.)throw std::runtime_error("invalid linear total rate");
    return rate;
  }
  // The native total-rate and channel lookups use different algebraic forms
  // of log(E/Ehigh); preserve that distinction at round-off bin boundaries.
  const double z=(std::log(e)-t.e_high_log)/t.ln_step;
  if(!std::isfinite(z)||z<0.||z>=double(t.n_log))
    throw std::runtime_error("log total-rate row out of range");
  const auto j=static_cast<std::size_t>(z);
  const double f0=j?t.total_log.at(j-1):std::log(t.total_linear.back());
  const double x0=t.e_high_log+double(j)*t.ln_step;
  const double rate=std::exp(f0+(std::log(e)-x0)*(t.total_log.at(j)-f0)/t.ln_step);
  if(!std::isfinite(rate)||rate<0.)throw std::runtime_error("invalid interpolated total rate");
  return rate;
}
inline double channel_rate(const Tables& t,double e,std::size_t level) {
  if(level>=t.channels.size()) throw std::runtime_error("invalid channel");
  const auto row=row_at(t,e); const auto& cdf=row.logarithmic?t.cdf_log:t.cdf_linear;
  const auto k=row.index*t.channels.size()+level;
  return total_rate(t,e)*(cdf[k]-(level?cdf[k-1]:0.));
}

template<class UniformOpen01> struct Draw {
  UniformOpen01& rng; std::uint64_t& count;
  double operator()() {
    const double u=rng();
    if(!(u>0.&&u<1.)||!std::isfinite(u))
      throw std::runtime_error("UniformOpen01 contract violated");
    if(count==std::numeric_limits<std::uint64_t>::max())
      throw std::runtime_error("RNG counter overflow");
    ++count; return u;
  }
};
template<class Uniform> inline Input isotropic(double e,Uniform& u) {
  const double phi=two_pi*u();
  const double c=2.*u()-1.;
  const double s=std::sqrt(1.-c*c);
  return {e,std::cos(phi)*s,std::sin(phi)*s,c};
}
inline void normalize(Input& s) {
  const double n=std::sqrt(s.kx*s.kx+s.ky*s.ky+s.kz*s.kz);
  if(!(n>0.)||!std::isfinite(n)) throw std::runtime_error("invalid output direction");
  const double scale=1./n;
  s.kx*=scale; s.ky*=scale; s.kz*=scale;
}

// level variant consumes no channel-selection random. Other RNG order includes
// random ion directions discarded by gas transport, preserving SDK's event law.
template<class UniformOpen01>
Outcome collide_level(const Tables& t,const Input& in,std::size_t level,
                      UniformOpen01& rng) {
  validate_input(in);
  if(level>=t.channels.size()) throw std::runtime_error("invalid channel");
  const auto row=row_at(t,in.E);
  const auto& ch=t.channels[level]; const auto gi=std::size_t(ch.cs_type/7);
  if(gi>=t.gases.size()) throw std::runtime_error("invalid gas index");
  const auto& gas=t.gases[gi];
  if(t.use_penning||t.use_deexcitation||t.use_thermal)
    throw std::runtime_error("unsupported enabled cascade/thermal mode");
  Outcome out; out.channel=level; out.gas=gi; out.type=ch.cs_type%7; out.mother=in;
  auto& en=out.energy; en.incident=in.E; en.configured_loss=ch.loss_eV;
  en.nominal_threshold=ch.loss_eV*gas.rgas;
  Draw<UniformOpen01> u{rng,out.rng_draws};
  if(out.type==virtual_collision) return out;
  double loss=ch.loss_eV;
  std::vector<double> child_energies;
  if(out.type==ionisation) {
    if(in.E<loss) { loss=in.E-0.0001; ++en.loss_clamps; }
    double es=0.;
    if(t.use_opal_beaty) {
      if(!(ch.opal_w_eV>0.)) throw std::runtime_error("invalid Opal width");
      es=ch.opal_w_eV*std::tan(u()*std::atan(0.5*(in.E-loss)/ch.opal_w_eV));
    } else if(t.use_green_sawada) {
      const auto& p=gas.green_sawada;
      const double w=p[0]*in.E/(in.E+p[1]);
      const double center=p[2]-p[3]/(in.E+p[4]);
      if(!(w>0.)||!std::isfinite(w)||!std::isfinite(center))
        throw std::runtime_error("invalid Green-Sawada parameters");
      const double r=u();
      es=center+w*std::tan((r-1.)*std::atan(center/w)+
                          r*std::atan((0.5*(in.E-loss)-center)/w));
    } else { es=u()*(in.E-loss); }
    require_finite(es,"secondary energy");
    if(es<=0.) { es=small; ++en.secondary_floors; }
    en.primary_secondary=es; loss+=es;
    child_energies.push_back(es);
    out.positive_ion_products_native=1;
    if(ch.fluorescence_yield>small) out.fluorescence=u()<ch.fluorescence_yield;
    auto append_cascade=[&](std::uint64_t n,double energy) {
      if(!n) return;
      if(n>child_energies.max_size()-child_energies.size())
        throw std::runtime_error("cascade multiplicity allocation overflow");
      require_finite(energy,"cascade energy");
      const double esec=std::max(energy/double(n),small);
      for(std::uint64_t j=0;j<n;++j) child_energies.push_back(esec);
      en.cascade_secondary+=double(n)*esec;
      if(energy/double(n)<small) en.secondary_floors+=n;
    };
    if(out.fluorescence) {
      append_cascade(ch.n_auger2,ch.e_auger2);
      append_cascade(ch.n_fluorescence,ch.e_fluorescence);
    } else { append_cascade(ch.n_auger1,ch.e_auger1); }
  }
  if(in.E<loss) { loss=in.E-0.0001; ++en.loss_clamps; }
  const auto offset=row.index*t.channels.size()+level;
  const double angcut=(row.logarithmic?t.cut_log:t.cut_linear).at(offset);
  const double angpar=(row.logarithmic?t.par_log:t.par_linear).at(offset);
  double c0=1.-2.*u();
  if(t.use_anisotropic) {
    switch(ch.scatter_model) {
      case 0: break;
      case 1: c0=1.-u()*angcut; if(u()>angpar)c0=-c0; break;
      case 2: c0=(c0+angpar)/(1.+angpar*c0); break;
      default: throw std::runtime_error("unsupported angular model");
    }
  }
  if(c0< -1.||c0>1.||!std::isfinite(c0))
    throw std::runtime_error("invalid scattering cosine");
  const double theta0=std::acos(c0);
  const double arg=std::max(1.-gas.rgas*loss/in.E,small);
  const double d=1.-c0*std::sqrt(arg);
  const double raw=in.E*(1.-loss/(gas.rgas*in.E)-2.*d*gas.s2);
  const double em=std::max(raw,small);
  if(raw<small) { ++en.mother_floors; en.mother_floor_added=small-raw; }
  en.effective_loss=loss; en.loss_over_rgas=loss/gas.rgas;
  en.native_recoil=2.*in.E*d*gas.s2;
  en.analytic_mother_balance=in.E-em-en.loss_over_rgas-en.native_recoil+
                             en.mother_floor_added;
  const double q=std::min(std::sqrt((in.E/em)*arg)/gas.rgas,1.);
  const double theta=std::asin(q*std::sin(theta0));
  double c=std::cos(theta);
  if(c0<0.&&c0*c0>(gas.rgas-1.)*(gas.rgas-1.)/arg)c=-c;
  const double s=std::sin(theta);
  const double zi=std::min(in.kz,1.);
  const double transverse=std::sqrt(in.kx*in.kx+in.ky*in.ky);
  const double phi=two_pi*u(), cp=std::cos(phi), sp=std::sin(phi);
  Input mother{em,0.,0.,0.};
  if(transverse>0.) {
    const double a=s/transverse;
    mother.kz=zi*c+transverse*s*sp;
    mother.ky=in.ky*c+a*(in.kx*cp-in.ky*zi*sp);
    mother.kx=in.kx*c-a*(in.ky*cp+in.kx*zi*sp);
  } else {
    // Preserve native exact-pole convention, including incident -z. Do not
    // silently repair it here: target comparison uses the same collision law.
    out.native_polar_axis=true;
    mother.kz=c; mother.kx=cp*s; mother.ky=sp*s;
  }
  normalize(mother); out.mother=mother;
  if(out.type==ionisation) {
    // Native secondaries order: primary electron, positive ion, extra electrons.
    out.children.reserve(child_energies.size());
    out.children.push_back(isotropic(child_energies.front(),u));
    (void)isotropic(0.,u);
    for(std::size_t j=1;j<child_energies.size();++j)
      out.children.push_back(isotropic(child_energies[j],u));
    out.positive_charge_e=static_cast<std::uint64_t>(out.children.size());
  } else if(out.type==attachment) {
    out.mother_alive=false;
    out.negative_ion_products_native=1; out.negative_charge_e=1;
    (void)isotropic(0.,u);
    en.attachment_removed_kinetic=em;
  }
  en.nominal_internal_after_cascade=en.nominal_threshold-en.cascade_secondary;
  en.nominal_energy_defect=in.E-em-en.primary_secondary-en.cascade_secondary-
                           en.nominal_internal_after_cascade-en.native_recoil;
  require_finite(out.mother.E,"mother energy");
  for(const auto& cstate:out.children)validate_input(cstate);
  return out;
}

template<class UniformOpen01>
Outcome collide(const Tables& t,const Input& in,UniformOpen01& rng) {
  validate_input(in); const auto row=row_at(t,in.E);
  std::uint64_t count=0; Draw<UniformOpen01> u{rng,count};
  const double r=u(); const auto& cdf=row.logarithmic?t.cdf_log:t.cdf_linear;
  const auto base=row.index*t.channels.size();
  std::size_t level=0;
  // Reproduce native strict comparison / binary search at ties.
  if(r>cdf.at(base)) {
    std::size_t lo=0,hi=t.channels.size()-1;
    while(hi-lo>1) { const auto mid=(lo+hi)>>1;
      if(r<cdf.at(base+mid))hi=mid;else lo=mid; }
    level=hi;
  }
  auto out=collide_level(t,in,level,rng); out.rng_draws+=count;
  return out;
}

} // namespace k31
#endif
