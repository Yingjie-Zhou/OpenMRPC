#include "xyz_full_tensor_transport_v01.hpp"
#include "ion_strang_v02.hpp"
#include <chrono>
namespace p1full {
namespace {
using Clock=std::chrono::steady_clock;
bool nonnegative(double x){return std::isfinite(x)&&x>=0.;}
p1::Status drift(const p1ion::Geometry&g,const std::vector<Cell>&c,
    const std::vector<double>&plus,const std::vector<double>&minus,
    double dt,p1ion::TransportResult&out){
  p1ion::TransportResult value;value.positive_n=plus;value.negative_n=minus;
  for(unsigned species=0;species<2;++species){value.bottom_n[species].assign(g.nx*g.ny,0.);value.top_n[species]=value.bottom_n[species];}
  auto at=[&](std::size_t x,std::size_t y,std::size_t z){return (z*g.ny+y)*g.nx+x;};
  // Same positive axis-sweep order as the frozen SG path, with D exactly0.
  // This function performs no diffusion, recombination, or telemetry fold.
  for(unsigned pass=0;pass<5;++pass){const unsigned axis=pass==0||pass==4?0:(pass==1||pass==3?1:2);const double h=dt*(axis==2?1.:.5);const auto&edges=axis==0?g.x_faces_m:(axis==1?g.y_faces_m:g.z_faces_m);const auto length=axis==0?g.nx:(axis==1?g.ny:g.nz),outer1=axis==0?g.ny:g.nx,outer2=axis==2?g.ny:g.nz;
    std::vector<std::size_t>ids(length);std::vector<double>N(length),volume(length),velocity(length);std::vector<p1ion::FaceTransport>faces(length+1);p1ion::LineWorkspace workspace;p1ion::FVLineResult line;
    for(unsigned species=0;species<2;++species)for(std::size_t b=0;b<outer2;++b)for(std::size_t a=0;a<outer1;++a){auto&state=species==0?value.positive_n:value.negative_n;for(std::size_t j=0;j<length;++j){auto q=axis==0?at(j,a,b):(axis==1?at(a,j,b):at(a,b,j));ids[j]=q;N[j]=state[q];volume[j]=g.volume_m3[q];const auto v=c[q].velocity_m_s[species];velocity[j]=axis==0?v.x:(axis==1?v.y:v.z);}
      for(std::size_t j=0;j<=length;++j){const auto left=j?j-1:0,right=j<length?j:length-1;const double distance=j==0?.5*(edges[1]-edges[0]):(j==length?.5*(edges[length]-edges[length-1]):.5*(edges[j+1]-edges[j-1]));double area;if(axis==0)area=(g.y_faces_m[a+1]-g.y_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);else if(axis==1)area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.z_faces_m[b+1]-g.z_faces_m[b]);else area=(g.x_faces_m[a+1]-g.x_faces_m[a])*(g.y_faces_m[b+1]-g.y_faces_m[b]);faces[j]={area,distance,.5*(velocity[left]+velocity[right]),0.};}
      auto status=p1ion::implicit_sg_line_workspace(N,volume,faces,h,workspace,line);if(status!=p1::Status::ok)return status;if(!std::isfinite(line.relative_number_residual)||std::abs(line.relative_number_residual)>1e-8)return p1::Status::charge_budget_stop;for(std::size_t j=0;j<length;++j)state[ids[j]]=line.counts[j];value.outward_n[2*axis][species]+=line.outward_low_n;value.outward_n[2*axis+1][species]+=line.outward_high_n;if(axis==2){value.bottom_n[species][b*g.nx+a]+=line.outward_low_n;value.top_n[species][b*g.nx+a]+=line.outward_high_n;}const double low=axis==2?g.z_faces_m.front():.5*(g.z_faces_m[b]+g.z_faces_m[b+1]),high=axis==2?g.z_faces_m.back():low;value.outward_z_moment_n_m[2*axis][species]+=line.outward_low_n*low;value.outward_z_moment_n_m[2*axis+1][species]+=line.outward_high_n*high;
    }
  }
  out=std::move(value);return p1::Status::ok;
}

p1v02::IndexBox overlap(const p1v02::StencilGrid& grid,const p1v02::IndexBox& a,
                         const p1v02::IndexBox& b) {
  p1v02::IndexBox box(grid.dims);
  if(a.empty || b.empty) return box;
  for(unsigned d=0;d<3;++d) {
    box.lo[d]=std::max(a.lo[d],b.lo[d]);
    box.hi[d]=std::min(a.hi[d],b.hi[d]);
    if(box.lo[d]>=box.hi[d]) return p1v02::IndexBox(grid.dims);
  }
  box.empty=false;
  return box;
}

p1::Status strang_structured(const p1ion::Geometry& g,const std::vector<Cell>& cells,
    const std::vector<double>& plus,const std::vector<double>& minus,double dt,
    const p1compact::BoundaryTensorTrace (&traces)[2],Result& output,
    p1compact::Diagnostics (&observed)[2],p1compact::RuntimeGuard guard,Workspace& w,
    const Options& options) {
  using namespace p1v02;
  auto status=w.grid.bind(g);
  if(status!=p1::Status::ok) return status;
  const auto n=g.volume_m3.size();
  const auto domain=w.grid.domain();
  const auto region=options.sampled_cells?*options.sampled_cells:domain;
  auto lookup=domain;
  if(options.trusted_support) {
    for(const auto& box:*options.trusted_support)
      if(!valid_support(w.grid,box)) return p1::Status::invalid_layout;
    lookup=join_support((*options.trusted_support)[0],(*options.trusted_support)[1]);
  }
  if(!valid_support(w.grid,region)) return p1::Status::invalid_layout;
  Support input{IndexBox(w.grid.dims),IndexBox(w.grid.dims)};
  bool density_valid=true,coefficient_valid=true;
  w.grid.cells(lookup,[&](std::size_t q,const std::array<std::size_t,3>& p) {
    density_valid &= nonnegative(plus[q]) && nonnegative(minus[q]);
    if(plus[q]>0.) input[0].include(p[0],p[1],p[2]);
    if(minus[q]>0.) input[1].include(p[0],p[1],p[2]);
  });
  if(!density_valid) return p1::Status::negative_population;
  const auto input_union=join_support(input[0],input[1]);
  if(!support_contains(region,input_union)) return p1::Status::not_ready;
  w.grid.cells(region,[&](std::size_t q,const std::array<std::size_t,3>&) {
    coefficient_valid &= nonnegative(cells[q].alpha_m3_s);
  });
  if(!coefficient_valid) return p1::Status::invalid_layout;
  for(unsigned species=0;species<2;++species) if(!input[species].empty) {
    auto& T=w.tensor_input[species];
    T.resize(n);
    auto& velocity=w.advection[species].velocity;
    for(auto& v:velocity) v.resize(n);
    bool velocity_valid=true;
    w.grid.cells(region,[&](std::size_t q,const std::array<std::size_t,3>&) {
      const auto v=cells[q].velocity_m_s[species];
      velocity_valid &= std::isfinite(v.x)&&std::isfinite(v.y)&&std::isfinite(v.z);
      velocity[0][q]=v.x;velocity[1][q]=v.y;velocity[2][q]=v.z;
      T.set(q,cells[q].diffusion[species]);
    });
    if(!velocity_valid) return p1::Status::nonfinite;
    status=w.diffusion[species].prepare(w.grid,T,traces[species],
                                       options.sampled_cells,options.diffusion_rate_upper);
    if(status!=p1::Status::ok) return status;
  }
  Result result;
  result.support=input;
  result.recombination_support=IndexBox(w.grid.dims);
  result.transport.positive_n=plus;
  result.transport.negative_n=minus;
  result.recombined_pairs_by_cell.assign(n,0.);
  const auto state=[&](unsigned s)->Counts& {
    return s?result.transport.negative_n:result.transport.positive_n;
  };
  for(unsigned s=0;s<2;++s) {
    result.transport.bottom_n[s].assign(g.nx*g.ny,0.);
    result.transport.top_n[s]=result.transport.bottom_n[s];
  }
  auto reaction=[&](double h) {
    const auto start=Clock::now();
    const auto box=overlap(w.grid,result.support[0],result.support[1]);
    if(!support_contains(region,box)) return p1::Status::not_ready;
    auto& p=state(0);
    auto& m=state(1);
    bool shrink[2]={false,false};
    p1::Status status=p1::Status::ok;
    if(!box.empty && guard.keep_running && !guard.keep_running(guard.context))
      return stop(p1::Status::resource_stop,StopReason::wall_budget,"structured_Strang/reaction_wall");
    w.grid.cells(box,[&](std::size_t q,const std::array<std::size_t,3>& loc) {
      if(status!=p1::Status::ok || p[q]==0. || m[q]==0.) return;
      if((q&4095)==0 && guard.keep_running && !guard.keep_running(guard.context)) {
        status=stop(p1::Status::resource_stop,StopReason::wall_budget,"structured_Strang/reaction_wall");
        return;
      }
      p1core::PairStep pair;
      status=p1core::recombine_counts(p[q],m[q],g.volume_m3[q],cells[q].alpha_m3_s,h,pair);
      if(status!=p1::Status::ok) return;
      p[q]=pair.positive_n;
      m[q]=pair.negative_n;
      result.recombined_pairs_by_cell[q]+=pair.removed_pairs_n;
      if(pair.removed_pairs_n>0.) result.recombination_support.include(loc[0],loc[1],loc[2]);
      for(unsigned s=0;s<2;++s) if(state(s)[q]==0. && !shrink[s]) {
        const auto& bounds=result.support[s];
        for(unsigned a=0;a<3;++a) shrink[s]|=loc[a]==bounds.lo[a] || loc[a]+1==bounds.hi[a];
      }
    });
    // Pair removal cannot grow support. Re-scan only when a zero replaces an
    // occupied boundary cell, since rounding can exhaust one species there.
    for(unsigned s=0;s<2;++s) if(shrink[s]) {
      IndexBox exact(w.grid.dims);
      const auto& counts=state(s);
      w.grid.cells(result.support[s],[&](std::size_t q,const std::array<std::size_t,3>& loc) {
        if(counts[q]>0.) exact.include(loc[0],loc[1],loc[2]);
      });
      result.support[s]=exact;
    }
    result.reaction_wall_s+=std::chrono::duration<double>(Clock::now()-start).count();
    return status;
  };
  auto add=[&](unsigned s,const p1compact::Step& step) {
    for(unsigned face=0;face<6;++face) {
      result.transport.outward_n[face][s]+=step.outward_n[face];
      result.transport.outward_z_moment_n_m[face][s]+=step.outward_z_moment_n_m[face];
    }
    for(std::size_t q=0;q<step.bottom_n.size();++q) {
      result.transport.bottom_n[s][q]+=step.bottom_n[q];
      result.transport.top_n[s][q]+=step.top_n[q];
    }
    result.max_relative_number_residual=std::max(result.max_relative_number_residual,
                                                 std::abs(step.relative_number_residual));
  };
  auto advection=[&](double h) {
    const auto start=Clock::now();
    for(unsigned s=0;s<2;++s) if(!result.support[s].empty) {
      p1compact::Step step;
      AdvectionDiagnostics diag;
      auto& solver=w.advection[s];
      auto code=solver.solve(w.grid,state(s),h,step,diag,guard,
                             options.sampled_cells,options.drift_rate_upper,&result.support[s],&state(s));
      if(code!=p1::Status::ok) return code;
      state(s).swap(step.counts);
      result.support[s]=solver.output_support;
      add(s,step);
      result.advection[s].substeps+=diag.substeps;
      result.advection[s].max_fe_outgoing_fraction=std::max(
        result.advection[s].max_fe_outgoing_fraction,diag.max_fe_outgoing_fraction);
      result.active_box_cell_fraction_sum+=double(solver.last_work_cells)/double(n);
      result.active_box_observations+=solver.last_work_observations;
    }
    result.drift_wall_s+=std::chrono::duration<double>(Clock::now()-start).count();
    return p1::Status::ok;
  };
  status=reaction(.5*dt);
  if(status!=p1::Status::ok) return status;
  status=advection(.5*dt);
  if(status!=p1::Status::ok) return status;
  const auto start=Clock::now();
  for(unsigned s=0;s<2;++s) {
    if(result.support[s].empty) {
      observed[s]={};
      observed[s].nonlinear_equation_relative_residual=0.;
      observed[s].frozen_reconstructed_matrix_relative_residual=0.;
      continue;
    }
    p1compact::Step step;
    auto& solver=w.diffusion[s];
    status=solver.solve(w.grid,state(s),dt,step,observed[s],guard,&result.support[s],&state(s));
    if(status!=p1::Status::ok) return status;
    state(s).swap(step.counts);
    result.support[s]=solver.output_support;
    add(s,step);
    result.max_dust_clipped_fraction=std::max(result.max_dust_clipped_fraction,solver.last_dust_clipped_fraction);
    result.max_dust_compensation_roundoff_fraction=std::max(result.max_dust_compensation_roundoff_fraction,
                                                           std::abs(solver.last_dust_compensation_roundoff_fraction));
    result.max_dust_represented_increase_fraction=std::max(result.max_dust_represented_increase_fraction,
                                                           std::abs(solver.last_dust_represented_increase_fraction));
    result.max_dust_relative_z_moment=std::max(result.max_dust_relative_z_moment,
                                            std::abs(solver.last_dust_relative_z_moment));
    result.active_box_cell_fraction_sum+=solver.last_active_box_cell_fraction;
    ++result.active_box_observations;
  }
  result.diffusion_wall_s=std::chrono::duration<double>(Clock::now()-start).count();
  status=advection(.5*dt);
  if(status!=p1::Status::ok) return status;
  status=reaction(.5*dt);
  if(status!=p1::Status::ok) return status;
  p1compact::Sum pairs,before,after,scale;
  auto fold=join_support(input_union,result.recombination_support);
  fold=join_support(join_support(fold,result.support[0]),result.support[1]);
  visit_support_in_order(w.grid,fold,[&](std::size_t q,const std::array<std::size_t,3>&) {
    pairs.add(result.recombined_pairs_by_cell[q]);
    before.add(plus[q]-minus[q]);
    after.add(state(0)[q]-state(1)[q]);
    scale.add(plus[q]+minus[q]);
  },[&](std::size_t zeroes) {
    add_zero_run(pairs,zeroes);
    add_zero_run(before,zeroes);
    add_zero_run(after,zeroes);
    add_zero_run(scale,zeroes);
  });
  result.transport.recombined_pairs_n=pairs.v;
  for(const auto& face:result.transport.outward_n) after.add(face[0]-face[1]);
  result.transport.relative_signed_number_residual=scale.v>0.?(after.v-before.v)/scale.v:0.;
  result.max_relative_number_residual=std::max(result.max_relative_number_residual,
    std::abs(result.transport.relative_signed_number_residual));
  if(!std::isfinite(result.max_relative_number_residual)||result.max_relative_number_residual>1e-10)
    return p1::Status::charge_budget_stop;
  result.support_valid=true;
  if(result.active_box_observations)
    result.active_box_mean_cell_fraction=result.active_box_cell_fraction_sum/double(result.active_box_observations);
  output=std::move(result);
  return p1::Status::ok;
}
}
p1::Status transport_frozen_epoch(const p1ion::Geometry&g,
  const std::vector<Cell>&cells,const std::vector<double>&plus,
  const std::vector<double>&minus,double dt,
  const p1compact::BoundaryTensorTrace (&trace)[2],Result&output,
  p1compact::Diagnostics (&observed)[2],p1compact::RuntimeGuard guard,Options options)noexcept{
  const auto n=g.volume_m3.size();if(g.axisymmetric_RZ||!nonnegative(dt)||n!=g.nx*g.ny*g.nz||n!=cells.size()||n!=plus.size()||n!=minus.size())return p1::Status::invalid_layout;
  if(trace[0].field_epoch!=trace[1].field_epoch||trace[0].source_epoch!=trace[1].source_epoch)return p1::Status::not_ready;
  try{
    if((options.sampled_cells||options.trusted_support)&&
       (!options.symmetric_second_order||!options.workspace||options.accepted_limiter_measure))
      return p1::Status::invalid_layout;
    if(options.symmetric_second_order) {
      if(options.workspace&&!options.accepted_limiter_measure)
        return strang_structured(g,cells,plus,minus,dt,trace,output,observed,
                                 guard,*options.workspace,options);
      return p1v02::strang(g,cells,plus,minus,dt,trace,output,observed,guard);
    }
    std::vector<p1core::DiffusionTensor>D[2];D[0].resize(n);D[1].resize(n);
    for(std::size_t i=0;i<n;++i){if(!nonnegative(plus[i])||!nonnegative(minus[i]))return p1::Status::negative_population;if(!nonnegative(cells[i].alpha_m3_s))return p1::Status::invalid_layout;for(unsigned species=0;species<2;++species){const auto v=cells[i].velocity_m_s[species];if(!std::isfinite(v.x)||!std::isfinite(v.y)||!std::isfinite(v.z)||!p1compact::spd(cells[i].diffusion[species]))return p1::Status::invalid_layout;D[species][i]=cells[i].diffusion[species];}}
    Result result;p1compact::Plan plan[2];for(unsigned species=0;species<2;++species){auto status=p1compact::build(g,D[species],trace[species],plan[species]);if(status!=p1::Status::ok)return status;}
    auto begin=Clock::now();auto status=drift(g,cells,plus,minus,dt,result.transport);result.drift_wall_s=std::chrono::duration<double>(Clock::now()-begin).count();if(status!=p1::Status::ok)return status;
    begin=Clock::now();for(unsigned species=0;species<2;++species){auto&state=species==0?result.transport.positive_n:result.transport.negative_n;const auto before=state;p1compact::Step step;status=p1compact::backward_euler(plan[species],state,dt,step,observed[species],trace[species].field_epoch,trace[species].source_epoch,guard);if(status!=p1::Status::ok)return status;if(options.accepted_limiter_measure){std::vector<double>rho(n);for(std::size_t i=0;i<n;++i)rho[i]=step.counts[i]/g.volume_m3[i];status=p1v02::measure(plan[species],rho,before,step.counts,dt,result.limiter[species]);if(status!=p1::Status::ok)return status;}state.swap(step.counts);for(std::size_t j=0;j<step.bottom_n.size();++j){result.transport.bottom_n[species][j]+=step.bottom_n[j];result.transport.top_n[species][j]+=step.top_n[j];}for(unsigned f=0;f<6;++f){result.transport.outward_n[f][species]+=step.outward_n[f];result.transport.outward_z_moment_n_m[f][species]+=step.outward_z_moment_n_m[f];}}result.diffusion_wall_s=std::chrono::duration<double>(Clock::now()-begin).count();
    begin=Clock::now();result.recombined_pairs_by_cell.resize(n);p1compact::Sum pairs;for(std::size_t i=0;i<n;++i){p1core::PairStep pair;status=p1core::recombine_counts(result.transport.positive_n[i],result.transport.negative_n[i],g.volume_m3[i],cells[i].alpha_m3_s,dt,pair);if(status!=p1::Status::ok)return status;result.transport.positive_n[i]=pair.positive_n;result.transport.negative_n[i]=pair.negative_n;result.recombined_pairs_by_cell[i]=pair.removed_pairs_n;pairs.add(pair.removed_pairs_n);}result.transport.recombined_pairs_n=pairs.v;result.reaction_wall_s=std::chrono::duration<double>(Clock::now()-begin).count();
    p1compact::Sum initial,final,scale;for(std::size_t i=0;i<n;++i){initial.add(plus[i]-minus[i]);final.add(result.transport.positive_n[i]-result.transport.negative_n[i]);scale.add(plus[i]+minus[i]);}for(const auto&face:result.transport.outward_n)final.add(face[0]-face[1]);result.transport.relative_signed_number_residual=scale.v>0.?(final.v-initial.v)/scale.v:0.;if(!std::isfinite(result.transport.relative_signed_number_residual)||std::abs(result.transport.relative_signed_number_residual)>1e-8)return p1::Status::charge_budget_stop;
    // No physical state publication occurs on a failed drift/tensor/reaction
    // stage. Epoch provenance and source-age integration are engine duties.
    output=std::move(result);return p1::Status::ok;
  }catch(...){return p1v02::capture_exception(p1::Status::resource_stop,"full_transport/exception");}
}
} // namespace p1full
