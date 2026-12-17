#pragma once
#include "p1_engine_abi_draft_v03.hpp"
#include <cmath>
#include <string>
#include <stdexcept>
namespace p1field {
// This is the infinite planar dielectric reference, never WP1 five-port.
// Induced conductor charge is -q*w. Conventional induced current is
// -q*v dot grad(w); collected signed face charge is a separate ledger.
class PlanarReadout {
 public:
  double d,Gb,Gt,erb,ert;
  std::string order="[\"planar_z_low_outer_electrode\",\"planar_z_high_outer_electrode\"]";
  std::string signs="{\"weight\":\"dimensionless\",\"gradient\":\"1/m_local_xyz\",\"Qind\":\"-q*w\",\"Iind\":\"-q*v_dot_grad_w\",\"face\":\"collected_signed_C_separate_not_double_added\",\"WP1_five_port\":false}";
  std::string model="{\"model\":\"analytic_three_layer_planar_dielectric_reference\",\"parameters\":\"caller_owned_d_Gbottom_Gtop_epsrelbottom_epsreltop_SI\",\"not_a_WP1_operator\":true}";
  PlanarReadout(double gap=150e-6,double bottom=570e-6,double top=570e-6,double er_bottom=5.5,double er_top=5.5)
      :d(gap),Gb(bottom),Gt(top),erb(er_bottom),ert(er_top){if(!std::isfinite(d+Gb+Gt+erb+ert)||d<=0||Gb<0||Gt<0||erb<=0||ert<=0)throw std::invalid_argument("PLANAR_REFERENCE_GEOMETRY");}
  double gradient_high()const{return 1./(d+Gb/erb+Gt/ert);}
  double weight(double z,unsigned channel)const{double top=(z+Gb/erb)/(d+Gb/erb+Gt/ert);return channel==1?top:1.-top;}
  p1::ReadoutServices services(){p1::ReadoutServices s;s.context=this;s.basis=p1::ReadoutBasis::planar_dielectric_reference;s.count=2;
    s.port_order_json={order.data(),order.size()};s.sign_and_units_json={signs.data(),signs.size()};s.operator_pin={model.data(),model.size()};
    s.weight_gradient=[](void* v,p1::Vec3 p,std::uint64_t channel,p1::Vec3* out){
      if(!v||!out||channel>1)return p1::Status::invalid_layout;auto& f=*static_cast<PlanarReadout*>(v);
      if(!std::isfinite(p.x+p.y+p.z))return p1::Status::nonfinite;if(p.z<0||p.z>f.d)return p1::Status::outside_domain;
      *out={0.,0.,(channel==1?1.:-1.)*f.gradient_high()};return p1::Status::ok;};return s;
  }
};
} // namespace p1field
