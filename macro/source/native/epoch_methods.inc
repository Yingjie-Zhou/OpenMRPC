
    void epoch_commit(double end,bool fixed) {
        auto& e=*epoch;
        need(end>e.start,"strict epoch commit step");
        const double dt=fixed?e.h:end-e.start;
        const auto begin=Clock::now();
        const double local_before=stats.local_wall_s;
        e.grid.clear();
        Face dc{},carry{},new_body{},body_error{};
        std::vector<EpochSource> next;
        next.reserve(e.live.size());
        const EpochSource* near_source=nullptr;
        double near_dipole=0.;
        const auto flush_near=[&]{
            if(near_source&&near_dipole!=0.) {
                local_ok(p2c_local_deposit(local.get(),end,near_source->x,near_source->z,near_source->gap,
                                          near_source->key/2,std::hypot(near_source->sigma,probe),near_dipole));
                ++stats.local_inputs;
            }
        };
        for(const auto& s:e.journal) {
            const bool open=s.terminal_time()>=end;
            const bool carried=s.birth<e.start;
            Charge delta;
            Ports planar{};
            Charge current;
            if(!carried&&!open) {
                delta.face={s.w*s.profile->terminal[0],s.w*s.profile->terminal[1]};
                planar={delta.face[0],delta.face[1],0.,0.};
            } else {
                const auto previous=carried?realized(s,e.start):Charge{};
                current=realized(s,end);
                delta=difference(current,previous,s.w);
                planar=ports(delta,kernels.front());
            }
            const unsigned lower=2*s.gap+1;
            e.grid.deposit(s.x,s.z,lower,planar[0],planar[1],s.sigma);
            for(unsigned i=0;i<2;++i) add(dc[lower+i],carry[lower+i],planar[i]);
            if(open) {
                const auto projected=body_projection(current.gas,kernels.front());
                for(unsigned i=0;i<2;++i)
                    add(new_body[lower+i],body_error[lower+i],-s.w*projected[i]/area);
                next.push_back(s);
            } else if(!s.profile->closed) {
                need(s.profile->bounded,"P2C_UNQUALIFIED_OPEN_TAIL_BEYOND_SUPPORT");
                add(stats.retired_open_signed_gas_C,retired_carry,s.w*s.profile->terminal_gas);
                ++stats.retired_open_sources;
            }
            if(local) {
                const auto near_start=Clock::now();
                const auto q=(carried||open)?ports(delta,near_weights):planar;
                const double dipole=.5*(q[0]-q[1]);
                // The two ordered donor branches share one MIP footprint
                // and one effective width. Keep the original DC and grid
                // deposits separate. Only the linear near dipole is folded.
                if(near_source&&near_source->key/2==s.key/2) {
                    need(near_source->gap==s.gap&&near_source->birth==s.birth&&
                         near_source->x==s.x&&near_source->z==s.z&&near_source->sigma==s.sigma,
                         "paired epoch sources disagree on the near footprint");
                    near_dipole+=dipole;
                } else {
                    flush_near();
                    near_source=&s;
                    near_dipole=dipole;
                }
                stats.local_wall_s+=wall(near_start);
            }
            e.counts[2]+=!open;
        }
        if(near_source) {
            const auto now=Clock::now();
            flush_near();
            stats.local_wall_s+=wall(now);
        }
        e.grid.assemble(force.data(),dt);
        for(unsigned i=0;i<faces;++i) force[i]=dc[i]/(area*dt);
        e.timings[0]+=wall(begin)-(stats.local_wall_s-local_before);
        const auto solve=Clock::now();
        if(fixed) {
            layer_ok(p2c_prepared_step(e.prepared.get(),state.data(),nullptr,nullptr,nullptr,
                     force.data(),force.data(),force.data(),nullptr,nullptr,next_state.data(),lambda.data()));
            ++e.counts[0];
        } else {
            layer_ok(p2c_step(layer.get(),dt,state.data(),nullptr,nullptr,nullptr,
                     force.data(),force.data(),force.data(),nullptr,nullptr,next_state.data(),lambda.data()));
            ++e.counts[1];
        }
        const double solver_time=wall(solve);
        stats.global_wall_s+=solver_time;
        e.timings[1]+=solver_time;
        ++stats.global_steps;
        state.swap(next_state);
        collect_contact();
        body=new_body;body_carry=body_error;
        const auto interp=Clock::now();
        e.grid.refresh(state.data());
        e.timings[2]+=wall(interp);
        e.reset_index();
        e.start=end;e.zero_time=end;stats.time_s=end;
        std::copy_n(state.data(),faces,e.zero_state.begin());
        for(const auto& s:next) e.push(s,end);
    }
    void epoch_advance(double until) {
        auto& e=*epoch;
        need(std::isfinite(until)&&until>=stats.time_s,"causal epoch time went backwards");
        if(e.detached) {
            move(until);
            e.zero_time=until;
            std::copy_n(state.data(),faces,e.zero_state.begin());
            e.grid.refresh(state.data());
            return;
        }
        while(e.boundary()<=until) {
            const double at=e.boundary();
            epoch_commit(at,true);
            ++e.number;
        }
        e.update_zero(until,area,body);
        stats.time_s=until;
    }
    void epoch_query(double x,double z,double* result) {
        auto& e=*epoch;
        e.update_zero(stats.time_s,area,body);
        e.grid.sample(x,z,result);
        std::array<double,6> high{};
        if(local) {
            const auto now=Clock::now();
            local_ok(p2c_local_query(local.get(),stats.time_s,x,z,high.data()));
            stats.local_wall_s+=wall(now);
        }
        const auto now=Clock::now();
        e.observe(stats.time_s,x,z,result);
        e.timings[3]+=wall(now);
        for(unsigned g=0;g<6;++g)
            result[g]+=c.base_gap+(e.zero_state[2*g+2]-e.zero_state[2*g+1])+high[g];
    }
    void epoch_recover(double finish,unsigned steps,double max_quiet_step,double relative_step) {
        auto& e=*epoch;
        if(!e.detached) {
            while(!e.journal.empty()&&e.boundary()<=finish) {
                const double at=e.boundary();
                epoch_commit(at,true); ++e.number;
            }
            if(!e.journal.empty()) {
                // An early observation can occur during an active source.
                // Retain that journal and the next scheduled full epoch.
                e.update_zero(finish,area,body);
                stats.time_s=finish;
                return;
            }
            if(e.start<stats.time_s) epoch_commit(stats.time_s,false);
            e.detached=true;
            // No journal remains. Retain the detachment epoch as the quiet
            // step controller's time origin, including across checkpoints.
            e.start=stats.time_s;
        }
        if(stats.time_s<finish) quiet_integrate(finish,steps,max_quiet_step,e.start,relative_step);
        if(local) local_ok(p2c_local_finish(local.get(),stats.time_s));
        e.zero_time=stats.time_s;
        std::copy_n(state.data(),faces,e.zero_state.begin());
        e.grid.refresh(state.data());
    }
    void epoch_write(p2c::Writer& w) const {
        const auto& e=*epoch;
        w.put_f64(e.h);w.put_u64(e.number);
        w.put_f64(e.start);w.put_f64(e.zero_time);w.put_u8(e.detached);
        for(const auto* a:{&e.mean,&e.zero_state,&e.gas_delta}) w.put_f64s(a->data(),a->size());
        w.put_u64(e.journal.size());
        for(const auto& s:e.journal) {
            w.put_u64(s.key);w.put_u32(s.member);w.put_u32(s.gap);
            for(double v:{s.birth,s.x,s.z,s.w,s.sigma}) w.put_f64(v);
        }
    }
    void epoch_read(p2c::Reader& r) {
        auto& e=*epoch;
        need(r.get_f64()==e.h,"checkpoint epoch duration differs");
        e.number=r.get_u64();e.start=r.get_f64();e.zero_time=r.get_f64();
        const auto detached=r.get_u8();e.detached=bool(detached);
        need(detached<=1&&std::isfinite(e.start)&&e.start>=0.&&e.start<=e.zero_time&&
             e.zero_time==stats.time_s&&(e.detached?stats.beam_off==1:e.boundary()>e.start),
             "checkpoint epoch clocks");
        for(auto* a:{&e.mean,&e.zero_state,&e.gas_delta}) r.get_finite_f64s(a->data(),a->size());
        const auto n=r.get_u64();need(n<=1000000,"bounded epoch journal extent");
        uint64_t previous=0;
        for(uint64_t i=0;i<n;++i) {
            const auto key=r.get_u64();const auto member=r.get_u32();const auto gap=r.get_u32();
            std::array<double,5> v{};
            r.get_finite_f64s(v.data(),v.size());
            need((!i||key>previous)&&gap<6&&key/12<=last_id&&(key%12)/2==gap&&
                 v[0]>=0.&&v[0]<=stats.time_s&&v[1]>=0.&&v[1]<=c.lx&&
                 v[2]>=0.&&v[2]<=c.lz&&v[3]>0.&&v[3]<=1.&&v[4]>0.,"invalid epoch journal source");
            previous=key;
            auto& p=bank.loaded(member,c.arm);
            need(p.knots>0,"missing epoch journal source");
            prepare_mean_rows(p,kernels.front());
            e.push({key,member,gap,&p,v[0],v[1],v[2],v[3],v[4]},stats.time_s);
        }
        e.zero_dirty=false;
        e.grid.refresh(state.data());
    }

