#pragma once
#include "json_cold_v01.hpp"
#include <array>
#include <cmath>
#include <stdexcept>
#include <string>
namespace p1v02 {
struct Evaluation {
  std::string id,variant;std::array<std::size_t,3>grid{{48,48,96}};
  double half_width_m=200e-6,numeric_wall_s=0.,slurm_wall_s=0.;std::size_t cpus=1,memory_MiB=4096;bool higher_order=false,open=false,fix_axial=false,tail_ESS=false;
};
inline Evaluation evaluation(json_object*plan,const std::string&id,const std::string&baseline){
  if(p1cold::text(plan,"schema")!="P1_R12G_PAIRED84_EVALUATIONS_V01"||p1cold::text(plan,"authority_sha256")!="3625809f654ab6306032ccdccf95b641289905ba6bfd90064b18c060bb18c3ff")throw std::runtime_error("V02_EVALUATION_AUTHORITY");
  auto rows=p1cold::get(plan,"evaluations");if(!rows||json_object_array_length(rows)!=84)throw std::runtime_error("V02_EXACT84");json_object*chosen=nullptr;
  for(std::size_t k=0;k<84;++k){auto r=json_object_array_get_idx(rows,k);if(p1cold::text(r,"evaluation_id")==id){if(chosen)throw std::runtime_error("V02_DUPLICATE_ID");chosen=r;}}
  if(!chosen||p1cold::text(chosen,"baseline_task_id")!=baseline)throw std::runtime_error("V02_BASELINE_ID");
  Evaluation e;e.id=id;e.variant=p1cold::text(chosen,"variant");
  if(e.variant=="v02_advection_only")e.higher_order=true;
  else if(e.variant=="v02_openbc_only")e.open=true;
  else if(e.variant=="v02_full")e.higher_order=e.open=e.fix_axial=e.tail_ESS=true;
  else throw std::runtime_error("V02_VARIANT_NOT_ALLOWED");
  auto grid=p1cold::get(chosen,"grid");if(!grid||json_object_array_length(grid)!=3)throw std::runtime_error("V02_GRID");
  for(unsigned j=0;j<3;++j){const double value=json_object_get_double(json_object_array_get_idx(grid,j));if(value!=std::floor(value)||value<4.||value>256.)throw std::runtime_error("V02_GRID_VALUE");e.grid[j]=std::size_t(value);}
  e.half_width_m=p1cold::number(chosen,"transverse_half_width_m",0.);
  e.numeric_wall_s=p1cold::number(chosen,"numeric_wall_s",0.);e.slurm_wall_s=p1cold::number(chosen,"Slurm_wall_s",0.);if((e.numeric_wall_s!=3600.&&e.numeric_wall_s!=4500.)||e.slurm_wall_s!=e.numeric_wall_s+120.||p1cold::number(chosen,"cpus",0.)!=1.||p1cold::number(chosen,"memory_MiB",0.)!=4096.)throw std::runtime_error("V02_EVALUATION_RESOURCE_CONTRACT");
  const auto control=p1cold::text(chosen,"control");
  if(control=="standard"){if(e.grid!=std::array<std::size_t,3>{{48,48,96}}||e.half_width_m!=200e-6)throw std::runtime_error("V02_STANDARD_GEOMETRY");}
  else if(e.variant!="v02_full")throw std::runtime_error("V02_CONTROL_ONLY_FULL");
  else if(control=="domain_double"){if(e.grid!=std::array<std::size_t,3>{{96,96,96}}||e.half_width_m!=400e-6)throw std::runtime_error("V02_DOUBLE_DOMAIN");}
  else if(control=="z192"||control=="z256"){if(e.grid[0]!=48||e.grid[1]!=48||e.grid[2]!=(control=="z192"?192u:256u)||e.half_width_m!=200e-6)throw std::runtime_error("V02_Z_REFINEMENT");}
  else throw std::runtime_error("V02_CONTROL_UNKNOWN");
  return e;
}
} // namespace p1v02
