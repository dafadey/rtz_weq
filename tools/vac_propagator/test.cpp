#include <iostream>
#include <vector>
#include <array>
#include <cmath>

#include <simpledraw2D.h>
#include "timer.h"
#include "r_fft.h"

int main() {

  int n=512;
  int nx = n*2;
  int ny = n*2;

  fadey_init(nx, ny, 6);
for(int count=0;count < 3;count++) {

  rdata td(n);

  for(int i=0;i<n;i++) {
    double r = (double) i / (double) n;
    //td(i) = .3*std::sin(r * 2. *M_PI * .5) + std::pow(std::sin(r * M_PI * 2), 13.) + .5*std::pow(std::sin(r * r * M_PI * 2), 63.) + .3*std::pow(std::sin(std::pow(r,.3) * M_PI * 2), 99.);
    
    td(i) = .3*std::sin(r * 8. *M_PI) * std::pow(1+std::cos((r-.5)*2*M_PI),3);
    
    //continue;
    td(i) = 333.3;
    if(r>0)
      td(i) = 0;
    //continue;
    if(r>=0)
      td(i)=-.7;
    if(r>.25)
      td(i)=.3;
    if(r>.5)
      td(i)=.0;
    
  }

  //td(n/2) = 333.3;

  timer tim("");

  R2Dfft algo;
  auto cc = algo.forward(td);

  fadey_draw(algo.td2d.data.data(), nx, ny, 0);

  fadey_draw(algo.tc2d.data.data(), nx, ny, 1);

  fadey_draw(cc.data.data(), nx/2+1, ny/2+1, 2);

  std::cout << "time for 2D fft is " << tim.elapsed() << '\n';
  tim.reset();

  Rfft algo_fast;
  rdata2d matrix;
  std::mutex matrixMutex;
  algo_fast.matrix_ptr = &matrix;
  algo_fast.matrixMutex_ptr = &matrixMutex;
  rdata c(n+1);
  algo_fast.forward(td, c);

  std::cout << "time for quasi 2D fft is " << tim.elapsed() << '\n';
  tim.reset();

  rdata2d ttc2d = convert(c);

  fadey_draw(ttc2d.data.data(), n+1, n+1, 3);


  rdata2d ccc = convert(c);

  rdata cccc(n+1);
  for(int i=0;i<n+1;i++)
    cccc(i) = cc(i,0);
  
  //rdata restored = algo_fast.backward(cccc);
  //rdata restored = algo_fast.backward(c);
  //rdata restored = algo.backward(ccc);

  tim.reset();
  rdata restored(n);
  algo_fast.backward_strict(c, restored);
  std::cout << "time for quasi 2D fft_1 is " << tim.elapsed() << '\n';

  rdata2d tr_r = convert(restored);

  fadey_draw(tr_r.data.data(), n, n, 4);

  tim.reset();
  rdata restored_2d = algo.backward(cc);
  std::cout << "time for 2D fft_1 is " << tim.elapsed() << '\n';
  rdata2d tr2d_r = convert(restored_2d);
  fadey_draw(tr2d_r.data.data(), n, n, 5);


  char t;
  std::cin >> t;
  
  }

  fadey_close();
  return 0;
}
