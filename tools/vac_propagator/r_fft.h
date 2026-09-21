#pragma once

#include <vector>
#include <mutex>

typedef float real;

struct rdata {
  int n;
  std::vector<real> data;
  rdata() = default;
  rdata(int i);
  
  void reset(int i);

  real& operator()(int xi);
  
  const real& operator()(int xi) const;

};

struct rdata2d {
  int nx, ny;
  std::vector<real> data;
  rdata2d() = default;
  rdata2d(int i, int j);
  
  void reset(int i, int j);
  
  real& operator()(int xi, int yi);
  
  const real& operator()(int xi, int yi) const;
};


struct R2Dfft {
  rdata2d td2d, tc2d;
  std::vector<real> tmp;
  
  rdata2d forward(const rdata& in);

  rdata backward(const rdata2d& packed);
};



struct Rfft {
  
  std::vector<real> tmp;
  std::mutex* matrixMutex_ptr;
  rdata2d* matrix_ptr{};
  
  void forward(const rdata& in, rdata& spec);
  
  void backward_strict(const rdata& spec, rdata& out);

  rdata backward(const rdata& spec);
};


rdata2d convert(const rdata& in);
