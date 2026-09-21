#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <omp.h>
#include "r_fft.h"

struct field {
  std::vector<real> data;
  int nt{};
  int nr{};
  
  field() = default;

  field(int nt_, int nr_);

  void init(int nt_, int nr_);

  real& operator()(int ti, int ri);
  
  const real& operator()(int ti, int ri) const;
};


struct fft3d {
  std::vector<std::vector<real>> tmp;
  std::vector<rdata> rtmp;
  std::vector<rdata> rstmp;
  std::vector<Rfft> algoR;
  rdata2d matrix;
  std::mutex matrixMutex;
  
  fft3d();
  
  void toSpec(const field& r, field& s);

  void fromSpec(const field& s, field& r);

};

struct focus {
  int nr = 1024*4*2*2;
  int nt = 32;//128; // complex

  real lam = 780. / 1.e6;
  real w0 = 2. * M_PI / lam;
  real T = lam * 22.;
  real R = 11.;//10.;

  real dr;
  real dt;
  
  real Rp = 2.5 * 1.7;
  real Tp = 11.14084602 * lam;
  
  real Rfoc = 80;
  
  bool spherical = true;

  field f;
  field f_spec;
  field f_spec_new;
  field f_new;
  field fout;
  fft3d algo;

  void init();
  
  void propagate(real z);

};
