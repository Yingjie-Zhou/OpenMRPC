// Included inside Engine. This path never invokes interval_properties or a
// pending-source coarse fold. All operands use the current real field epoch.
static bool live_wall_budget_ok(void*o){const auto&e=*static_cast<Engine*>(o);const bool ok=e.numeric_wall+std::chrono::duration<double>(std::chrono::steady_clock::now()-e.full_active_wall_start).count()<=e.max_wall;if(!ok)p1v02::stop(Status::resource_stop,p1v02::StopReason::wall_budget,"live/FV_wall_budget");return ok;}
struct LiveWallContext {Engine* owner;unsigned species;std::uint64_t fe,se;};
static Status live_wall_tensor(void*context,unsigned face,Vec3 point,
    std::uint64_t fe,std::uint64_t se,p1core::DiffusionTensor*out,
    std::uint64_t*observed_fe,std::uint64_t*observed_se){
  if(!context||!out||!observed_fe||!observed_se||face>=6)return Status::invalid_layout;
  auto&c=*static_cast<LiveWallContext*>(context);auto&e=*c.owner;
  if(fe!=c.fe||se!=c.se||e.epoch!=fe||e.source_epoch!=se)return Status::not_ready;
  if(!live_wall_budget_ok(&e))return Status::resource_stop;
  WallScope coefficient_timer(e.profile_ion_coeff);e.full_last_stage="physical_gas_side_wall_trace";
  FieldSample sample;auto status=e.services.field.sample(e.services.field.context,point,fe,&sample);if(status!=Status::ok)return status;
  const auto E=sample.electric_V_m;const double magnitude=p1core::ion_norm(E),X=magnitude/e.services.ions.number_density_m3/1e-21;
  if(!std::isfinite(X)||X<0.)return Status::nonfinite;
  ++e.full_wall_observations;e.max_X_seen=std::max(e.max_X_seen,X);
  IonCoefficients ion;status=e.services.ions.evaluate_Td(e.services.ions.context,X,&ion);if(status!=Status::ok)return status;
  status=p1core::diffusion_tensor(E,c.species?ion.DL_minus_m2_s:ion.DL_plus_m2_s,c.species?ion.DT_minus_m2_s:ion.DT_plus_m2_s,*out);if(status!=Status::ok)return status;
  *observed_fe=fe;*observed_se=se;return Status::ok;
}
void prepare_live_wall_stencils(){
  const std::vector<double>* axes[3]={
    &geometry.x_faces_m,&geometry.y_faces_m,&geometry.z_faces_m};
  const std::size_t dim[3]={geometry.nx,geometry.ny,geometry.nz};
  for(std::size_t k=0;k<dim[2];++k)
    for(std::size_t j=0;j<dim[1];++j)
      for(std::size_t i=0;i<dim[0];++i){
        const std::size_t q[3]={i,j,k};
        const double midpoint[3]={
          .5*((*axes[0])[i]+(*axes[0])[i+1]),
          .5*((*axes[1])[j]+(*axes[1])[j+1]),
          .5*((*axes[2])[k]+(*axes[2])[k+1])};
        for(unsigned a=0;a<3;++a)
          for(unsigned side=0;side<2;++side){
            if((side&&q[a]+1!=dim[a])||(!side&&q[a]!=0))continue;
            double xyz[3]={midpoint[0],midpoint[1],midpoint[2]};
            xyz[a]=side?axes[a]->back():axes[a]->front();
            Stencil stencil;
            need(services.field.stencil(services.field.context,{xyz[0],xyz[1],xyz[2]},
                                        epoch,&stencil));
            refine_wall_stencils[2*a+side].push_back(stencil);
          }
      }
  for(unsigned face=0;face<6;++face)
    for(auto& species:refine_wall_normals)
      species[face].resize(refine_wall_stencils[face].size());
}
void evaluate_live_wall_normals(const p1v02::StencilGrid& grid,const p1v02::IndexBox& box){
  WallScope timer(profile_ion_coeff);
  full_last_stage="prepared_physical_gas_side_wall_trace";
  for(unsigned face=0;face<6;++face){
    const unsigned a=face/2;
    const std::size_t edge=face%2?grid.dims[a]-1:0;
    if(edge<box.lo[a]||edge>=box.hi[a])continue;
    auto shell=box;
    shell.lo[a]=edge;shell.hi[a]=edge+1;
    grid.cells(shell,[&](std::size_t,const std::array<std::size_t,3>& p){
      const auto i=grid.patch(a,p);
      if((i&255u)==0&&!live_wall_budget_ok(this))throw Status::resource_stop;
      FieldSample sample;
      need(services.field.sample_prepared(services.field.context,&refine_wall_stencils[face][i],
                                          epoch,&sample));
      if(sample.field_epoch!=epoch)throw Status::not_ready;
      const auto E=sample.electric_V_m;
      const double X=p1core::ion_norm(E)/services.ions.number_density_m3/1e-21;
      if(!std::isfinite(X)||X<0.)throw Status::nonfinite;
      max_X_seen=std::max(max_X_seen,X);
      IonCoefficients c;
      need(services.ions.evaluate_Td(services.ions.context,X,&c));
      for(unsigned species=0;species<2;++species){
        p1core::DiffusionTensor d;
        need(p1core::diffusion_tensor(E,species?c.DL_minus_m2_s:c.DL_plus_m2_s,
                                     species?c.DT_minus_m2_s:c.DT_plus_m2_s,d));
        if(!p1compact::spd(d))throw Status::invalid_layout;
        refine_wall_normals[species][face][i]=a==0?d.xx:(a==1?d.yy:d.zz);
      }
      ++full_wall_field_samples;
      full_wall_observations+=2;
    });
  }
}
void prepare_ion_box(const p1v02::StencilGrid& grid,const p1v02::IndexBox& box,bool subset){
  WallScope coefficient_timer(profile_ion_coeff);
  if(!subset)coefficients();
  full_last_stage=subset?"interior_current_epoch_subset_coefficients":"interior_current_epoch_full_coefficients";
  grid.cells(box,[&](std::size_t i,const std::array<std::size_t,3>&){
    auto& p=properties[i];
    if(subset){
      double local_bound;
      need(live_ion.sample(live_ion.context,i,epoch,&p.E_V_m,&local_bound));
      p.validated_norm_V_m=p1core::ion_norm(p.E_V_m);
      if(!std::isfinite(p.validated_norm_V_m)||!(p.validated_norm_V_m<=local_bound))
        throw Status::nonfinite;
      p.X_Td=p.validated_norm_V_m/services.ions.number_density_m3/1e-21;
      need(services.ions.evaluate_Td(services.ions.context,p.X_Td,&p.coefficients));
      max_X_seen=std::max(max_X_seen,p.X_Td);
      ++field_observations;++ion_subset_cells;
    }
    auto& f=refine_full_cells[i];
    const auto& c=p.coefficients;
    const auto E=p.E_V_m;
    f.velocity_m_s[0]={c.mu_plus_m2_V_s*E.x,c.mu_plus_m2_V_s*E.y,c.mu_plus_m2_V_s*E.z};
    f.velocity_m_s[1]={-c.mu_minus_m2_V_s*E.x,-c.mu_minus_m2_V_s*E.y,-c.mu_minus_m2_V_s*E.z};
    need(p1core::diffusion_tensor(E,c.DL_plus_m2_s,c.DT_plus_m2_s,f.diffusion[0]));
    need(p1core::diffusion_tensor(E,c.DL_minus_m2_s,c.DT_minus_m2_s,f.diffusion[1]));
    f.alpha_m3_s=c.alpha_m3_s;
  });
}
void move_ions_live(double dt){
  WallScope timer(profile_ion_inclusive);
  if(refine_full_cells.size()!=plus.size())throw Status::invalid_layout;
  auto& grid=structured_ion_work.grid;
  need(grid.bind(geometry));
  auto active=live_support[0];
  active.unite(live_support[1]);
  if(active.empty)return;
  const auto domain=grid.domain();
  const bool prepared_walls=services.field.sample_prepared&&!diagnose_limiter_enabled;
  LiveWallContext context[2]={{this,0,epoch,source_epoch},{this,1,epoch,source_epoch}};
  p1compact::BoundaryTensorTrace traces[2];
  for(unsigned s=0;s<2;++s){
    traces[s].context=&context[s];traces[s].field_epoch=epoch;traces[s].source_epoch=source_epoch;
    traces[s].evaluate=&Engine::live_wall_tensor;
    if(prepared_walls)traces[s].normal_by_face=&refine_wall_normals[s];
  }

  // Upper bounds use frozen transport knots and the current solved nodal
  // field. The margin covers binary64 rounding of convex interpolation,
  // projections, and width/area conversions. It never changes a coefficient.
  const double margin=1.+512.*std::numeric_limits<double>::epsilon();
  double drift_bound=0.,diffusion_bound=0.;
  bool subset=prepared_walls&&v02_higher_order&&live_ion.sample;
  if(subset){
    Vec3 component_upper;
    need(live_ion.field_bounds(live_ion.context,epoch,source_epoch,&component_upper));
    const double e[3]={component_upper.x,component_upper.y,component_upper.z};
    for(unsigned a=0;a<3;++a){
      const auto& widths=grid.width[a];
      const double h=*std::min_element(widths.begin(),widths.end());
      // A face average lies within the global signed component envelope.
      // Multiplying both sides by the nonnegative mobility bound also
      // covers the opposite species and the physical wall faces.
      drift_bound+=2.*live_ion.mobility_upper*e[a]/h;
      diffusion_bound+=68.*live_ion.diffusivity_upper/(h*h);
    }
    drift_bound*=margin;diffusion_bound*=margin;
    subset=std::isfinite(drift_bound)&&std::isfinite(diffusion_bound)&&
      (.5*dt)*drift_bound<=.45&&dt*diffusion_bound<=1.8;
  }

  const auto cell_count=[](const p1v02::IndexBox& region){
    return (region.hi[0]-region.lo[0])*(region.hi[1]-region.lo[1])*(region.hi[2]-region.lo[2]);
  };
  // Use a conservative halo for both SSP-RK2 advances and the implicit
  // output. If a solve needs more current-epoch coefficients it publishes
  // nothing and retries a larger box, then the complete operand.
  auto box=active;
  if(subset){
    box.pad(grid.dims,9);
    subset=cell_count(box)<plus.size()*3/4;
  }

  double before_moment=0.;
  grid.cells(active,[&](std::size_t i,const std::array<std::size_t,3>& p){
    if(plus[i]!=0.||minus[i]!=0.)before_moment+=(plus[i]-minus[i])*ion_z[p[2]];
  });
  p1full::Result result;
  p1compact::Diagnostics observed[2];
  auto attempt=[&](const p1v02::IndexBox& region,bool partial){
    prepare_ion_box(grid,region,partial);
    if(prepared_walls)evaluate_live_wall_normals(grid,region);
    ion_coeff_sampled_fraction_sum+=double(cell_count(region))/plus.size();
    ++ion_coeff_sampling_attempts;
    full_last_stage="D0_drift_then_cap32_tensor_then_one_pair";
    return p1full::transport_frozen_epoch(geometry,refine_full_cells,plus,minus,dt,traces,
      result,observed,{this,&Engine::live_wall_budget_ok},
      {v02_higher_order,diagnose_limiter_enabled,&structured_ion_work,
       partial?&region:nullptr,drift_bound,diffusion_bound,
       v02_higher_order&&!diagnose_limiter_enabled?&live_support:nullptr});
  };
  auto status=attempt(subset?box:domain,subset);
  if(subset&&status==Status::not_ready){
    ++ion_subset_fallbacks;
    box.pad(grid.dims,4);
    if(cell_count(box)<plus.size()*3/4)status=attempt(box,true);
    if(status==Status::not_ready){
      subset=false;
      status=attempt(domain,false);
    }
  }
  if(subset&&status==Status::ok)++ion_subset_steps;
  full_last_status=unsigned(status);need(status);full_max_number_residual=std::max(full_max_number_residual,result.max_relative_number_residual);
  for(unsigned s=0;s<2;++s){if(diagnose_limiter_enabled)v02_impact[s].add(result.limiter[s]);v02_adv_substeps+=result.advection[s].substeps;v02_adv_max_fe_fraction=std::max(v02_adv_max_fe_fraction,result.advection[s].max_fe_outgoing_fraction);full_zero_front_reconstructions+=observed[s].limited_zero_front_faces;full_ratio_cap_reconstructions+=observed[s].limited_ratio_cap_faces;full_max_Picard_iterations=std::max(full_max_Picard_iterations,observed[s].picard_iterations);if(std::isfinite(observed[s].nonlinear_equation_relative_residual)){++full_residual_observations;full_max_true_NL=std::max(full_max_true_NL,observed[s].nonlinear_equation_relative_residual);}}
  need(status);full_drift_s+=result.drift_wall_s;full_diffusion_s+=result.diffusion_wall_s;full_reaction_s+=result.reaction_wall_s;
  auto&t=result.transport;double after_moment=0.;
  auto coverage=domain;
  if(result.support_valid){
    coverage=active;
    coverage.unite(result.support[0]);coverage.unite(result.support[1]);
    coverage.unite(result.recombination_support);
    live_support=result.support;
  }else{
    live_support={grid.support(t.positive_n),grid.support(t.negative_n)};
  }
  ion_support_fraction_sum+=result.active_box_cell_fraction_sum+double(cell_count(subset?box:domain))/plus.size();
  ion_support_observations+=result.active_box_observations+1;
  max_dust_clipped_fraction=std::max(max_dust_clipped_fraction,result.max_dust_clipped_fraction);
  max_dust_compensation_roundoff_fraction=std::max(max_dust_compensation_roundoff_fraction,
                                                  result.max_dust_compensation_roundoff_fraction);
  max_dust_relative_z_moment=std::max(max_dust_relative_z_moment,result.max_dust_relative_z_moment);
  grid.cells(coverage,[&](std::size_t i,const std::array<std::size_t,3>& p){
    const double pp=t.positive_n[i],pm=t.negative_n[i],pairs=result.recombined_pairs_by_cell[i];
    if(plus[i]==0.&&minus[i]==0.&&pp==0.&&pm==0.&&pairs==0.)return;
    after_moment+=(pp-pm)*ion_z[p[2]];
    need(telemetry.add_accepted(properties[i].X_Td,plus[i],minus[i],pp,pm,dt,pairs));
  });
  for(std::size_t j=0;j<bottom_surface_C.size();++j){bottom_surface_C[j]+=eC*(t.bottom_n[0][j]-t.bottom_n[1][j]);top_surface_C[j]+=eC*(t.top_n[0][j]-t.top_n[1][j]);}
  for(unsigned face=0;face<6;++face)for(unsigned s=0;s<2;++s){outward[face][s+1]+=t.outward_n[face][s];after_moment+=(s==0?1.:-1.)*t.outward_z_moment_n_m[face][s];}
  plus.swap(t.positive_n);minus.swap(t.negative_n);recombination+=t.recombined_pairs_n;++ion_fv_calls;++full_tensor_steps;
  for(unsigned port=0;port<2;++port){Vec3 gradient;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&gradient));add_readout(port,-eC*(after_moment-before_moment)*gradient.z);}
}
Status run_live_refine(double deadline,StepReceipt&receipt){
  const auto start=std::chrono::steady_clock::now();const auto cpu=std::clock();const double begin=now;
  full_active_wall_start=start;
  profile_electron=profile_field=profile_ion_inclusive=profile_ion_coeff=profile_sources=profile_assembly=profile_output_ledger=0.;
  if(sticky!=Status::ok)return sticky;if(!std::isfinite(deadline)||deadline<now)return Status::invalid_layout;
  try{while(now<deadline&&phase!=Phase::finished){
    operation="numeric_wall_guard";if(numeric_wall+std::chrono::duration<double>(std::chrono::steady_clock::now()-start).count()>max_wall)throw p1v02::stop(Status::resource_stop,p1v02::StopReason::wall_budget,"live/outer_numeric_wall");
    const double mass=electrons->live_number(),ion_mass=sum(plus)+sum(minus);const bool pending=std::isfinite(primaries->next_time_s());
    // Resource guard on weighted population, never a streamer criterion.
    if(live_electron_cap>0. && mass>=live_electron_cap){
      operation="NUMERIC_STOP_LIVE_ELECTRON_CAP";
      throw Status::resource_stop;
    }
    if(!pending&&mass==0.&&ion_mass<=config.residual_mass_relative_bound*std::max(1.,primary_p+primary_e+2.*ionization)){final_unresolved_bounds();phase=Phase::finished;break;}
    const bool electron_phase=mass>0.||pending_primary_electrons>0;double proposed;
    if(electron_phase){while(double(fine_field_tick)*field_dt<=now)++fine_field_tick;proposed=double(fine_field_tick)*field_dt;}else{double tail=ion_dt;if(v02_higher_order)need(v02_ramp.propose(now,false,field_dt,tail));proposed=now+tail;}if(electron_phase&&v02_higher_order){double ignored;need(v02_ramp.propose(now,true,field_dt,ignored));}
    if(mass==0.&&ion_mass==0.&&pending)proposed=primaries->next_time_s();proposed=std::min(proposed,deadline);proposed=std::min(proposed,primaries->next_time_s());if(!(proposed>now))throw Status::partial_unresolved;
    p1electron::PopulationStep population;operation="electron_population";{WallScope t(profile_electron);need(electrons->advance(proposed,epoch,population));}
    bool exact_finish=false;double horizon=proposed;
    if(mass>0.&&electrons->live_number()==0.&&pending_primary_electrons==0){const double fate=std::max(last_electron_fate_s,population.last_electron_fate_time_s);if(fate<now||fate>proposed)throw Status::invalid_layout;horizon=fate;need(electrons->align_empty_frontier(fate));exact_finish=true;}
    const double step_begin=now,dt=horizon-step_begin;if(!(dt>0.))throw Status::partial_unresolved;
    operation="ion_current_epoch_live_full_tensor";
    if(prompt_capture)prompt_capture->start_ion();
    move_ions_live(dt);
    if(prompt_capture)prompt_capture->ion_stage=false;
    if(ion_mass>0.){
      if(electron_phase){++full_electron_fv_steps;full_max_electron_dt_s=std::max(full_max_electron_dt_s,dt);}
      else{++full_tail_fv_steps;full_max_tail_dt_s=std::max(full_max_tail_dt_s,dt);}
    }
    {WallScope t(profile_sources);now=horizon;
      if(!population.ion_sources.empty()){
        std::fill(step_source_plus_age.begin(),step_source_plus_age.end(),0.);
        std::fill(step_source_minus_age.begin(),step_source_minus_age.end(),0.);
      }
      for(const auto&arrival:population.collected){
        collect_electron(arrival);
        if(prompt_capture)prompt_capture->arrival(arrival.face,arrival.electron_n,
          arrival.position_m.x,arrival.position_m.y,arrival.position_m.z);
      }
      for(const auto&source:population.ion_sources){if(!std::isfinite(source.time_s)||source.time_s>now||source.time_s<step_begin)throw Status::invalid_primary;add_ion(source.position_m,source.ionization_n,source.attachment_n);const double age=now-source.time_s;++full_source_birth_events;full_max_birth_frontier_lag_s=std::max(full_max_birth_frontier_lag_s,age);source_ion_age_delay_bound_n_s+=(source.ionization_n+source.attachment_n)*age;deposit_ion(source.position_m,source.ionization_n*age,source.attachment_n*age,step_source_plus_age,step_source_minus_age);}
      // No pending-source queue: immediate injection in this completed fine
      // step. Birth-to-fine-frontier projection is explicitly bounded above;
      // add its real charge-time under the same held current-epoch field.
      if(!population.ion_sources.empty()){if(sum(plus)+sum(minus)==0.)throw Status::invalid_layout;for(std::size_t i=0;i<plus.size();++i){const double exposure=step_source_plus_age[i]+step_source_minus_age[i];if(exposure==0.)continue;FieldSample sample;need(services.field.sample(services.field.context,centre(i),epoch,&sample));const double X=std::hypot(std::hypot(sample.electric_V_m.x,sample.electric_V_m.y),sample.electric_V_m.z)/services.ions.number_density_m3/1e-21;need(telemetry.add_actual_integral(X,exposure,0.));}}
      ionization+=population.ionization_n;attachment+=population.attachment_n;resampling_error+=population.resampling_number_residual;max_boundary_roundoff=std::max(max_boundary_roundoff,population.max_boundary_roundoff_m);max_current_integral_defect=std::max(max_current_integral_defect,population.max_current_quadrature_defect_n_m);weighted_collisions+=population.weighted_accepted_collisions;integer_flights+=population.integer_flight_steps;weighted_flights+=population.weighted_flight_steps;tail_flights+=population.tail_flight_steps;last_electron_fate_s=std::max(last_electron_fate_s,population.last_electron_fate_time_s);candidates+=population.candidates;collisions+=population.accepted_collisions;nulls+=population.null_collisions;
      for(unsigned port=0;port<2;++port){Vec3 gradient;need(services.readout.weight_gradient(services.readout.context,{0.,0.,.5*config.gap_m},port,&gradient));add_readout(port,eC*(population.weighted_displacement_n_m.x*gradient.x+population.weighted_displacement_n_m.y*gradient.y+population.weighted_displacement_n_m.z*gradient.z));}
      admit_due();
    }
    if(exact_finish)electron_finish_s=last_electron_fate_s;
    const bool retired=retire_electron_tail();
    if(now==double(fine_field_tick)*field_dt)++fine_field_tick;
    operation="field_solve";
    refresh_field();
    if(electron_phase)++electron_fine_field_solves;
    operation="charge_ledger";check_charge();++steps;phase=electrons->live_number()>0.?electrons->phase():Phase::controlled_tail;
    operation="compact_output";output_frontier(exact_finish||retired||now==deadline);
    if(prompt_capture){
      prompt_capture->complete_interval(now);
      if(prompt_capture->clear_s<0.&&!std::isfinite(primaries->next_time_s())&&
          pending_primary_electrons==0&&electrons->live_number()==0.&&(exact_finish||retired)){
        prompt_capture->clear_s=now;
        prompt_capture->clear_index=prompt_capture->rows.size()-1;
        prompt_capture->controlled_retirement=retired;
        if(prompt_capture->stop_at_clear)break;
      }
    }
  }if(phase==Phase::finished&&now>last_output){operation="compact_output_final";output_frontier(true);}}
  catch(Status s){if(p1v02::first_stop.reason==p1v02::StopReason::none)p1v02::stop(s,p1v02::StopReason::unknown,operation.c_str(),0,"p1::Status_UNMAPPED_LEAF","operation_is_caller_observation_not_first_leaf");sticky=s;phase=Phase::typed_stop;last_error=operation+": typed_status_"+std::to_string(unsigned(s))+"\n"+electrons->failure_detail();}
  catch(const std::exception&e){p1v02::capture_exception(Status::partial_unresolved,"live/standard_exception");sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": "+e.what();}
  catch(...){p1v02::capture_exception(Status::partial_unresolved,"live/nonstandard_exception");sticky=Status::partial_unresolved;phase=Phase::typed_stop;last_error=operation+": unknown_exception";}
  return fill_receipt(begin,start,cpu,receipt);
}
