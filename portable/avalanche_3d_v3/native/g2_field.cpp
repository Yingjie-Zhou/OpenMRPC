#include "fv_field3d_v01.hpp"
#include "planar_readout_reference_v01.hpp"
#include <array>
#include <iomanip>
#include <iostream>

using p1field::Field3D;
using p1field::eps0;
using p1field::pi;

struct Case {
    const char* id;
    double gap, b, t, eb, et;
};

void need(bool pass, const char* name) {
    if (!pass) throw std::runtime_error(name);
}

void verify(const Case& c) {
    constexpr unsigned nx=16, ny=12, nz=32, source=13;
    constexpr double sigma=3e-9;
    Field3D f(nx,ny,nz,{-.0002,-.00015,0.},{.0002,.00015,c.gap},1900.,
              p1::TransverseFieldBoundary::periodic_fft,c.b,c.t,c.eb,c.et);
    p1field::PlanarReadout w(c.gap,c.b,c.t,c.eb,c.et);
    const double db=c.b/c.eb, dt=c.t/c.et, dref=c.gap+db+dt;
    p1::Vec3 bottom_gradient{}, top_gradient{};
    const auto rs=w.services();
    need(rs.weight_gradient(rs.context,{0.,0.,.5*c.gap},0,&bottom_gradient)==p1::Status::ok,"bottom weighting gradient");
    need(rs.weight_gradient(rs.context,{0.,0.,.5*c.gap},1,&top_gradient)==p1::Status::ok,"top weighting gradient");
    const double Eref=1./dref;
    need(top_gradient.z==Eref&&bottom_gradient.z==-Eref,"exact Eref and Ramo antisymmetry");
    std::vector<double> q(f.nnode,0.), bottom(f.nxy,0.), top(f.nxy,0.);
    std::uint64_t epoch=0;
    double gauss=0., metal=0., surface=0., planar_error=0., fourier_error=0.;
    const double z0=f.z[source];
    auto boundaries=[&](){
        gauss=std::max(gauss,f.diagnostics.normalized_node_gauss_error);
        const auto& d=f.diagnostics;
        surface=std::max(surface,std::abs((d.bottom_induced_C+d.top_induced_C)+d.total_gas_C+d.total_surface_C));
        for(std::size_t i=0;i<f.nxy;++i){
            if(c.b==0.)metal=std::max(metal,std::max(std::abs(f.delta[i]),std::abs(f.phi[i])));
            if(c.t==0.)metal=std::max(metal,std::max(std::abs(f.delta[nz*f.nxy+i]),std::abs(f.phi[nz*f.nxy+i]-1900.)));
        }
    };
    for(std::size_t i=0;i<f.nxy;++i)q[source*f.nxy+i]=sigma*f.area;
    need(f.update(q.data(),q.size(),bottom.data(),top.data(),f.nxy,1,&epoch)==p1::Status::ok,"planar sheet solver");
    boundaries();
    for(std::size_t k=0;k<=nz;++k)for(std::size_t i=0;i<f.nxy;++i){
        const double z=f.z[k];
        const double exact=sigma/eps0/dref*(std::min(z,z0)+db)*(c.gap-std::max(z,z0)+dt);
        planar_error=std::max(planar_error,std::abs(f.delta[k*f.nxy+i]-exact));
    }
    const double induced_b=-sigma*f.area*double(f.nxy)*(c.gap-z0+dt)/dref;
    const double induced_t=-sigma*f.area*double(f.nxy)*(z0+db)/dref;
    const double electrode_error=std::max(std::abs(f.diagnostics.bottom_induced_C-induced_b),
                                          std::abs(f.diagnostics.top_induced_C-induced_t));
    // Independent discrete Green function. The two homogeneous modes satisfy
    // d^2/dz_h^2 = lambda_h. Dirichlet uses sinh; Robin uses the half-cell
    // hyperbolic combination, with exterior slab admittance computed below.
    const double kappa=2.*std::sin(pi/double(nx))/f.hx;
    const double theta=2.*std::asinh(kappa*f.hz/2.);
    const auto fn=[&](unsigned k,double thickness,double er){
        if(thickness==0.)return std::sinh(double(k)*theta);
        const double robin=er*kappa*f.hz/std::tanh(kappa*thickness);
        return std::cosh(double(k)*theta)+robin/std::sinh(theta)*std::sinh(double(k)*theta);
    };
    const auto left=[&](unsigned k){return fn(k,c.b,c.eb);};
    const auto right=[&](unsigned k){return fn(nz-k,c.t,c.et);};
    const double wronskian=left(source+1)*right(source)-left(source)*right(source+1);
    auto wave=[&](std::size_t i){return std::cos(2.*pi*(double(i%nx)+.5)/double(nx));};
    std::fill(q.begin(),q.end(),0.);
    for(std::size_t i=0;i<f.nxy;++i)q[source*f.nxy+i]=sigma*f.area*wave(i);
    need(f.update(q.data(),q.size(),bottom.data(),top.data(),f.nxy,2,&epoch)==p1::Status::ok,"cosine sheet solver");
    boundaries();
    for(unsigned k=0;k<=nz;++k)for(std::size_t i=0;i<f.nxy;++i){
        const double exact=sigma*f.hz/eps0*wave(i)*left(std::min(k,source))*right(std::max(k,source))/wronskian;
        fourier_error=std::max(fourier_error,std::abs(f.delta[k*f.nxy+i]-exact));
    }
    // A half-cell sheet and a separate deposited conductor charge exercise
    // charge closure even when the prescribed potential cannot change.
    if(c.b==0.||c.t==0.){
        std::fill(q.begin(),q.end(),0.);
        for(std::size_t i=0;i<f.nxy;++i){
            if(c.b==0.){q[i]=sigma*f.area*wave(i);bottom[i]=sigma*f.area;}
            if(c.t==0.){q[nz*f.nxy+i]=sigma*f.area*wave(i);top[i]=-sigma*f.area;}
        }
        need(f.update(q.data(),q.size(),bottom.data(),top.data(),f.nxy,3,&epoch)==p1::Status::ok,"metal half-cell ledger solver");
        boundaries();
        for(double p:f.delta)need(p==0.,"charge on Dirichlet plane must not move gas potential");
    }
    need(gauss<=1e-11&&metal<=1e-14&&planar_error<=1e-14&&fourier_error<=1e-14&&
         electrode_error<=1e-22&&surface<=1e-22,"G2 analytical tolerance");
    std::cout<<std::setprecision(17)<<"{\"case\":\""<<c.id<<"\",\"E_ref_inv_m\":"<<Eref
             <<",\"max_Gauss_residual\":"<<gauss<<",\"max_abs_metal_delta_or_bias_defect_V\":"<<metal
             <<",\"max_planar_sheet_abs_error_V\":"<<planar_error<<",\"max_fourier_green_abs_error_V\":"<<fourier_error
             <<",\"max_induced_plate_charge_error_C\":"<<electrode_error
             <<",\"net_induced_and_source_error_C\":"<<surface<<",\"Ramo_gradients_exact_opposites\":true}"<<std::endl;
}

int verify_boundaries(){
    try{
        const Case cases[]={
            {"G2-A_asymmetric_glass",150e-6,570e-6,1100e-6,5.5,5.5},
            {"G2-A_heterogeneous_dielectrics",150e-6,570e-6,1100e-6,5.5,4.8},
            {"G2-B_bottom_metal_bakelite",250e-6,0.,1000e-6,1.,4.8},
            {"G2-B_top_metal_bakelite",250e-6,1000e-6,0.,4.8,1.},
            {"G2-B_both_metal",250e-6,0.,0.,1.,1.}
        };
        for(const auto& c:cases)verify(c);
        return 0;
    }catch(const std::exception& e){std::cerr<<e.what()<<'\n';return 2;}
}
