#include <simpledraw2D.h>
#include "focus.h"

int main() {
  
  focus foc;
  foc.nr = 1024*4;
  foc.Tp = 35. / 2.66 * 2. * foc.lam;
  foc.T = 44. * foc.lam;
  //foc.spherical = false;
  foc.init();

  fadey_init(1, 1, 7);
  
  while(true) {
    foc.propagate(foc.Rfoc-1.957336173);
    fadey_draw(foc.f.data.data(), foc.nr, 2*foc.nt, 0);
    fadey_draw(foc.f_spec.data.data(), foc.nr+1, 2*foc.nt, 1);
    fadey_draw(foc.f_new.data.data(), foc.nr, 2*foc.nt, 3);
    fadey_draw(foc.f_spec_new.data.data(), foc.nr+1, 2*foc.nt, 4);
    fadey_draw(foc.fout.data.data(), foc.fout.nr, foc.fout.nt, 6);

    //for(int i=0;i<f.nt*f.nr;i++)
    //  f.data[i] = f_new.data[i];
    
    char t;
    std::cin >> t;
  
  }
  fadey_close();
}
