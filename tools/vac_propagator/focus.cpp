#include <iostream>
#include <vector>
#include <array>
#include <cmath>
#include <omp.h>

#include "focus.h"
#include "r_fft.h"
#include "timer.h"

#define FL_DBL real
#include "../../src/fft_real_3.cpp"

field::field(int nt_, int nr_) : nt(nt_), nr(nr_) {
  data.resize(nt * nr);
}

void field::init(int nt_, int nr_) {
  nt = nt_;
  nr = nr_;
  data.resize(nt * nr);
}

real& field::operator()(int ti, int ri) {
  return data[((ti+(nt<<8))%nt)*nr+ri];
}

const real& field::operator()(int ti, int ri) const {
  return data[((ti+(nt<<8))%nt)*nr+ri];
}

  
fft3d::fft3d() {
  int Nth = omp_get_max_threads();
  tmp.resize(Nth);
  rtmp.resize(Nth);
  rstmp.resize(Nth);
  algoR.resize(Nth);
  for(auto& a : algoR) {
    a.matrix_ptr = &matrix;
    a.matrixMutex_ptr = &matrixMutex;
  }
}

void fft3d::toSpec(const field& r, field& s) {
  int Nth = omp_get_max_threads();
  std::cout << "Nth = " << Nth << '\n';
  for(int i=0;i<Nth;i++){
    if(tmp[i].size() != r.nt * 2)
      tmp[i].resize(r.nt * 2);
    if(rtmp[i].n != r.nr) {
      rtmp[i].reset(r.nr);
      rstmp[i].reset(r.nr+1);
    }
  }
  std::cout << "toSpec::to freq...\n";
  #pragma omp parallel for
  for(int i=0;i<r.nr;i++) {
    int tid = omp_get_thread_num();
    for(int j=0;j<r.nt;j++)
      tmp[tid][j] = r(j,i);
    qqFFT(r.nt/2, &tmp[tid][0], &tmp[tid][r.nt/2], &tmp[tid][r.nt], &tmp[tid][r.nt+r.nt/2]);
    for(int j=0;j<r.nt;j++)
      s(j,i) = tmp[tid][j];
  }
  std::cout << "\tdone\n";
  std::cout << "toSpec::to k...\n";
  #pragma omp parallel for
  for(int j=0;j<r.nt;j++) {
    int tid = omp_get_thread_num();
    for(int i=0;i<r.nr;i++)
      rtmp[tid](i) = s(j,i);
    algoR[tid].forward(rtmp[tid], rstmp[tid]);
    for(int i=0;i<r.nr+1;i++)
      s(j,i)=rstmp[tid](i);
  }
  std::cout << "\tdone\n";
}

void fft3d::fromSpec(const field& s, field& r) {
  int Nth = omp_get_max_threads();
  
  for(int i=0;i<Nth;i++){
    if(tmp[i].size() != s.nt * 2)
      tmp[i].resize(s.nt * 2);
    if(rstmp[i].n != s.nr) {
      rtmp[i].reset(s.nr-1);
      rstmp[i].reset(s.nr);
    }
  }
  std::cout << "toSpec::from k...\n";
  #pragma omp parallel for
  for(int j=0;j<r.nt;j++) {
    int tid = omp_get_thread_num();
    for(int i=0;i<r.nr+1;i++)
      rstmp[tid](i) = s(j,i);
    algoR[tid].backward_strict(rstmp[tid], rtmp[tid]);
    for(int i=0;i<r.nr;i++)
      r(j,i) = rtmp[tid](i);
  }
  std::cout << "\tdone\n";

  std::cout << "toSpec::from freq...\n";
  #pragma omp parallel for
  for(int i=0;i<r.nr;i++) {
    int tid = omp_get_thread_num();
    for(int j=0;j<r.nt;j++)
      tmp[tid][j] = r(j,i);
    qqFFT_1(r.nt/2, &tmp[tid][0], &tmp[tid][r.nt/2], &tmp[tid][r.nt], &tmp[tid][r.nt+r.nt/2]);
    for(int j=0;j<r.nt;j++)
      r(j,i) = tmp[tid][j];
  }
  std::cout << "\tdone\n";
}

void focus::init() {
  dr = R / (real) nr;
  dt = T / (real) nt;
  
  f.init(nt*2, nr);
  f_spec.init(nt*2, nr+1);
  f_spec_new.init(nt*2, nr+1);
  f_new.init(nt*2, nr);
  fout.init(nt, nr/50);
    
  for(int i=0;i<nt;i++) {
    for(int j=0;j<nr;j++) {
      real t = (real) (i - nt/2) * dt;
      real r = (real) j * dr;
      //real arg = t-.3-1.5*r*r;
      //t - R + sqrt(R^2 - r^2);
      //t - R + R*(1 - .5*r^2/R^2)
      //t - .5 * r^2/R
      // .5/R=1.5 -> R=.5/1.5
      real arg = t+(-Rfoc+std::sqrt(Rfoc*Rfoc - r*r));
      if(!spherical)
        arg = t - .5*r*r/Rfoc;
      while(arg > T*.5)
        arg -= T;
      while(arg<-T*.5)
        arg += T;
      //real envR = (r < Rp ? std::pow(.5+.5*std::cos(r / Rp * M_PI), 1.) : .0);
      real envR = std::exp(-std::pow(r/Rp, 2.));
      real envT = (std::abs(arg) < .5*Tp ? std::pow(.5+.5*cos(2.*arg / Tp * M_PI), 1.) : .0);
      real env = envR * envT;
      f(i,j) = env * std::sin(w0 * (arg-t));
      f(i+nt,j) = env * std::cos(w0 * (arg-t));

      //f(i,j) = env * std::sin(w0 * arg);
      //f(i+nt,j) = 0;

    }
  }
}


void focus::propagate(real z) {
  std::cout << "to spec...\n";
  algo.toSpec(f, f_spec);
  std::cout << "\tdone\n";

  for(int i=0;i<nt;i++) {
    for(int j=0;j<f.nr+1;j++) {
      real a = f_spec(i,j);
      real b = f_spec(i+nt,j);
      real kr = (real) j * M_PI / R;
      real w = (real) (i-nt/2) * 2. * M_PI / T;
      real u = -.5 / (w - w0 + 0*1e-6) * kr * kr * z;
      f_spec_new(i,j) = std::cos(u) * a - std::sin(u) * b;
      f_spec_new(i+nt,j) = std::cos(u) * b + std::sin(u) * a;
    }
  }
  
  std::cout << "from spec...\n";
  algo.fromSpec(f_spec_new, f_new);
  std::cout << "\tdone\n";

  for(int it=0; it<nt; it++) {
    for(int ir=0; ir<fout.nr; ir++) {
      fout(it,ir) = std::sqrt(std::pow(f_new(it, ir), 2.) + std::pow(f_new(it+nt, ir), 2.));
    }
  }
}
