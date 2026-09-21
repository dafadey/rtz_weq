#include <cmath>

#include "r_fft.h"

#define FL_DBL real
#include "../../src/fft_real_3.cpp"

rdata::rdata(int i) : n(i), data(i) {}

void rdata::reset(int i) {
  n=i;
  data.resize(n);
}

real& rdata::operator()(int xi) {
  return data[xi];
}

const real& rdata::operator()(int xi) const {
  return data[xi];
}


rdata2d::rdata2d(int i, int j) : nx(i), ny(j), data(i*j) {}

void rdata2d::reset(int i, int j) {
  nx=i;
  ny=j;
  data.resize(nx*ny);
}

real& rdata2d::operator()(int xi, int yi) {
  return data[xi + yi * nx];
}

const real& rdata2d::operator()(int xi, int yi) const {
  return data[xi + yi * nx];
}




  
rdata2d R2Dfft::forward(const rdata& in) {
  int n = in.n;
  int nx=2*n;
  int ny=2*n;
  if(td2d.nx != nx || td2d.ny != ny)
    td2d.reset(nx, ny);
  
  //convert to 2d
  for(int j=0;j<ny;j++) {
    for(int i=0;i<nx;i++) {
      real r = std::sqrt((i-n)*(i-n)+(j-n)*(j-n));
      real r0 = std::floor(r);
      real r1 = r0+1.;
      if(r1<n)
        td2d(i,j) = (r1-r)*in(r0) + (r-r0)*in(r1);
      else
        td2d(i,j) = 0;
    }
  }
  //fft
  if(tmp.size() < 2 * std::max(nx, ny))  
    tmp.resize(2 * std::max(nx, ny));

  if(tc2d.nx != nx || tc2d.ny != ny)
    tc2d.reset(nx, ny);

  //fft along x
  for(int j=0;j<ny;j++) {
    for(int i=0;i<nx;i++)
      tmp[i] = td2d((i+nx/2) % nx,j);
    qqFFT_freal(nx, &tmp[0], &tmp[nx]);
    for(int i=0;i<nx;i++)
      tc2d(i,j) = tmp[i];
  }
  //fft along y
  for(int i=0;i<nx;i++) {
    for(int j=0;j<ny;j++)
      tmp[j] = tc2d(i,(j+ny/2) % ny);
    qqFFT_freal(ny, &tmp[0], &tmp[ny]);
    
    for(int j=0;j<ny;j++)
      tc2d(i,j) = tmp[j];
  }

  rdata2d cc(nx/2+1, ny/2+1);
  for(int j=0; j<ny/2; j++) {
    for(int i=0; i<nx/2; i++)
      cc(i,j) = tc2d(i*2, j*2);
  }
  for(int i=0; i<nx/2; i++)
    cc(i,ny/2) = tc2d(i*2, 1);
  for(int j=0; j<ny/2; j++)
    cc(nx/2,j) = tc2d(1, j*2);
  cc(nx/2,ny/2) = tc2d(1, 1);
  return cc;
}


rdata R2Dfft::backward(const rdata2d& packed) {
  int nx=2*(packed.nx-1);
  int ny=2*(packed.ny-1);

  if(tc2d.nx != nx || tc2d.ny != ny)
    tc2d.reset(nx, ny);
  
  //deflate 2d-packed to 2d
  for(int j=0;j<ny/2;j++) {
    for(int i=0;i<nx/2;i++) {
      tc2d(i*2,j*2) = packed(i, j);
      tc2d(i*2+1,j*2) = 0;
      tc2d(i*2,j*2+1) = 0;
      tc2d(i*2+1,j*2+1) = 0;
    }
  }
  tc2d(1,1) = packed(nx/2,ny/2);
  for(int j=0;j<ny/2;j++)
    tc2d(1,j*2) = packed(nx/2,j);
  for(int i=0;i<nx/2;i++)
    tc2d(i*2,1) = packed(i,ny/2);
  
  //fft
  if(tmp.size() < 2 * std::max(nx, ny))  
    tmp.resize(2 * std::max(nx, ny));

  if(td2d.nx != nx || td2d.ny != ny)
    td2d.reset(nx, ny);

  //fft along x
  for(int j=0;j<ny;j++) {
    for(int i=0;i<nx;i++)
      tmp[i] = tc2d(i,j);
    qqFFT_freal_1(nx, &tmp[0], &tmp[nx]);
    for(int i=0;i<nx;i++)
      td2d(i,j) = tmp[i];
  }
  //fft along y
  for(int i=0;i<nx;i++) {
    for(int j=0;j<ny;j++)
      tmp[j] = td2d(i,j);
    qqFFT_freal_1(ny, &tmp[0], &tmp[ny]);
    
    for(int j=0;j<ny;j++)
      td2d(i,j) = tmp[j];
  }

  rdata res(nx/2);
  for(int i=0; i<nx/2;i++)
    res(i) = td2d(i,0);
  return res;
}

  
void Rfft::forward(const rdata& in, rdata& spec) {
  int n = in.n;
  if(n * 4 >= tmp.size())
    tmp.resize(4 * n);
  //smart fft
  for(int j=0;j<n;j++) {
    real res = .0;
    for(int i=0;i<n;i++) {
      real r = std::sqrt(i*i+j*j);
      real r0 = std::floor(r);
      real r1 = r0+1.;
      real v = (r0 < n ? (r1-r)*in(r0) : .0) + (r1 < n ? (r-r0)*in(r1) : .0);
      if(i)
        v*=2.;
      res += v;
    }
    tmp[j] = res;
    if(j)
      tmp[2*n-j] = res; 
    else
      tmp[n] = 0;
  }
  
  qqFFT_freal(2*n, &tmp[0], &tmp[2*n]);
  for(int i=0;i<n;i++)
    spec(i) = tmp[i*2];
  spec(n) = tmp[1];
}


void Rfft::backward_strict(const rdata& spec, rdata& out) {
  int n = spec.n-1;
  if(n * 4 != tmp.size())
    tmp.resize(4 * n);
  
  for(int i=0;i<n;i++) {
    tmp[i*2] = spec(i);
    tmp[i*2+1] = 0;
  }
  tmp[1] = spec(n);
  qqFFT_freal_1(2*n, &tmp[0], &tmp[2*n]);
  
  rdata2d& matrix = *matrix_ptr;
  matrixMutex_ptr->lock();
  if(matrix.nx != n) {
    matrix.reset(n, n);
  
    for(int j=0;j<n;j++) {
      for(int i=0;i<n;i++)
        matrix(i, j) = .0;
    }
    for(int j=0;j<n;j++) {
      for(int i=0;i<n;i++) {
        real r = std::sqrt(i*i+j*j);
        real r0 = std::floor(r);
        real r1 = r0+1.;
        real f = i==0 ? 1. : 2.;
        matrix(r0, j) += r0 < n ? f*(r1-r) : .0;
        matrix(r1, j) += r1 < n ? f*(r-r0) : .0; 
      }
    }
    /*
    for(int j=0;j<n;j++) {
      for(int i=0;i<n;i++)
        std::cout << matrix(i, j) << ' ';
        //std::cout << (matrix(i, j) ? 1 : 0) << ' ';
      std::cout << '\n';
    }
    */
  }
  matrixMutex_ptr->unlock();

  //matrixMutex_ptr->lock();
  //std::cout << "matrix: " << matrix.nx << 'x' << matrix.ny << '\n' << std::flush;
  //matrixMutex_ptr->unlock();

  for(int j=n;j>=0;j--) {
    real sum=0;
    for(int i=j+1;i<n;i++)
      sum += tmp[2*n+i] * matrix(i,j);
    tmp[2*n+j] = (tmp[j]-sum) / matrix(j,j);
  }    
  
  for(int i=0;i<n;i++)
    out(i) = tmp[2*n+i];
}



rdata Rfft::backward(const rdata& spec) {
  int n = spec.n-1;
  if(n * 4 != tmp.size())
    tmp.resize(4 * n);
  //smart fft
  for(int j=0;j<n+1;j++) {
    real res = .0;
    for(int i=0;i<n+1;i++) {
      real r = std::sqrt(i*i+j*j);
      real r0 = std::floor(r);
      real r1 = r0+1.;
      real v = (r0 < n+1 ? (r1-r)*spec(r0) : .0) + (r1 < n+1 ? (r-r0)*spec(r1) : .0);
      if(i)
        v*=2.;
      res += v;
    }
    tmp[j*2] = res;
    tmp[j*2+1] = 0;
  }
  tmp[1] = tmp[2*n];
  qqFFT_freal_1(2*n, &tmp[0], &tmp[2*n]);
  rdata out(n);
  for(int i=0;i<n;i++)
    out(i) = tmp[i];
  return out;
}


rdata2d convert(const rdata& in) {
  int n = in.n;
  rdata2d out(n,n);
  for(int j=0;j<n;j++) {
    for(int i=0;i<n;i++) {
      real r = std::sqrt(i*i+j*j);
      real r0 = std::floor(r);
      real r1 = r0+1.;
      if(r1<n+1)
        out(i,j) = (r1-r)*in(r0) + (r-r0)*in(r1);
      else
        out(i,j) = 0;
    }
  }
  return out;
}
