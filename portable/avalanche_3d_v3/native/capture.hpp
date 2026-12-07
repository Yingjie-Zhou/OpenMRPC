#pragma once
#include <array>
#include <cmath>
#include <stdexcept>
#include <vector>

// This observer receives the quantities already accumulated by the original
// engine. Its state is private to one event and never feeds back into physics.
namespace oblique {
struct Sum {
  double value=0., correction=0.;
  void add(double sample) {
    const double y=sample-correction, next=value+y;
    correction=(next-value)-y;
    value=next;
  }
};
struct Capture {
  std::vector<std::array<double,4>> rows{{0.,0.,0.,0.}};
  double ion_C=0., electron_C=0., clear_s=-1.;
  bool ion_stage=true, controlled_retirement=false, stop_at_clear=true;
  std::size_t clear_index=0;
  Sum prompt_electron_C, arrival_n, arrival_x, arrival_y, arrival_z, arrival_xx, arrival_yy, arrival_zz;
  void start_ion() { ion_C=0.; electron_C=0.; ion_stage=true; }
  void charge(unsigned port, double q_C) {
    if(port!=1)return;
    if(ion_stage)ion_C+=q_C;
    else { electron_C+=q_C; prompt_electron_C.add(q_C); }
  }
  void arrival(unsigned face,double count,double x,double y,double z) {
    if(face!=5)return;
    arrival_n.add(count);arrival_x.add(count*x);arrival_y.add(count*y);
    arrival_xx.add(count*x*x);arrival_yy.add(count*y*y);arrival_z.add(count*z);arrival_zz.add(count*z*z);
  }
  void complete_interval(double stop) {
    const double dt=stop-rows.back()[0];
    if(!(dt>0.))throw std::runtime_error("NONMONOTONIC_PROMPT_FRONTIER");
    rows.push_back({stop,(ion_C+electron_C)/dt,electron_C/dt,ion_C/dt});
    for(double v:rows.back())if(!std::isfinite(v))throw std::runtime_error("NONFINITE_PROMPT_FRONTIER");
  }
};
}
