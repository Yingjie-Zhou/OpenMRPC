#pragma once
#include <algorithm>
#include <cmath>
#include "p1_engine_abi_draft_v03.hpp"
#include "vendor/k31_artifact.hh"
#include <array>
#include <map>
#include <random>
#include <string>
#include <vector>

namespace p1core {
using p1::Status;
struct OpenRandom {
  std::mt19937_64 engine;std::uint64_t draws=0;
  explicit OpenRandom(std::uint64_t seed):engine(seed){}
  double operator()();
};
struct CollisionRates {
  k31::Row channel_row{};
  double total_per_ns=0.,beta_per_ns=0.,alpha_per_ns=0.,spine_per_ns=0.;
};
struct EnergyBound {double lower_eV=0.,upper_eV=0.,physical_per_ns=0.,spine_per_ns=0.;};
class CollisionModel {
  struct Factors {double birth=0.,attachment=0.,spine=0.;};
  k31::Tables tables_;std::vector<Factors> linear_,log_;
  double global_physical_=0.,global_spine_=0.;
  std::array<EnergyBound,3> bands_{};
  Factors factors(bool logarithmic,std::size_t row) const;
 public:
  explicit CollisionModel(const std::string& directory);
  Status evaluate(double energy_eV,CollisionRates&) const noexcept;
  // Local bounds apply ONLY if a flight's entire energy envelope is inside
  // the declared half-open band. The transport caller must guard crossings;
  // otherwise use the conservative global bound, never the starting band.
  Status bounded(double energy_eV,std::size_t band,CollisionRates&) const noexcept;
  const k31::Tables& tables()const{return tables_;}
  const std::array<EnergyBound,3>& bands()const{return bands_;}
  double global_physical()const{return global_physical_;}
  double global_spine()const{return global_spine_;}
};
// A scaled hypot is retained for exceptionally small or large operands.
inline double ion_norm(p1::Vec3 e) {
  const double m=std::max(std::abs(e.x),std::max(std::abs(e.y),std::abs(e.z)));
  return m>=1e-150&&m<=1e150
    ? std::sqrt(e.x*e.x+e.y*e.y+e.z*e.z) : std::hypot(std::hypot(e.x,e.y),e.z);
}
class IonProperties {
  struct Row {double Td; p1::IonCoefficients value;};
  std::map<std::string,std::vector<Row>> rows_;
 public:
  explicit IonProperties(const std::string& csv);
  Status evaluate(const std::string& scenario,double Td,p1::IonCoefficients& out,
                  bool explicitly_bound_no_rec=false)const noexcept;
  std::size_t scenarios()const{return rows_.size();}
  std::pair<double,double> transport_envelope(const std::string& scenario) const;
  std::pair<double,double> domain(const std::string& scenario)const;
};
struct PairStep {
  double positive_n=0.,negative_n=0.,removed_pairs_n=0.;
  double signed_number_residual=0.;
};
Status recombine_counts(double positive_n,double negative_n,double volume_m3,
                        double alpha_m3_s,double dt_s,PairStep& out) noexcept;
struct LineStep {
  std::vector<double> counts;
  double outward_low_n=0.,outward_high_n=0.,number_residual=0.;
};
// Uniform 1D FV counts, absorbing endpoints at half-cell distance. Implicit
// backward-Euler SG is positive; CN is NOT assumed unconditionally positive.
// This primitive covers axial/isotropic diffusion, not oblique tensor terms.
Status sg_line(const std::vector<double>& counts,double h_m,double velocity_m_s,
               double diffusion_m2_s,double dt_s,LineStep& out) noexcept;
struct DiffusionTensor {double xx,yy,zz,xy,xz,yz;};
Status diffusion_tensor(p1::Vec3 E,double DL,double DT,DiffusionTensor& out) noexcept;
class CompactStorage {
  std::size_t ny_,nr_,max_samples_;std::uint64_t limit_;
  std::vector<double> times_,axis_,gas_,face_,lateral_,current_;
 public:
  CompactStorage(const std::vector<double>& axis,std::size_t readouts,
                 std::size_t max_samples,std::uint64_t byte_limit);
  Status append(double time_s,const double* species_gas_C,const double* faces_C,
                const double* lateral_C,const double* induced_A) noexcept;
  std::uint64_t bytes() const noexcept;
  std::size_t sample_count()const noexcept{return times_.size();}
  std::size_t sample_capacity()const noexcept{return max_samples_;}
  p1::CompactView view() const noexcept;
};
} // namespace p1core
