import graph;
import fft;

defaultpen(linewidth(.1pt));

int N = 512;
real T=250;
real tau=50;
real omega0 = 1;

real dt=T/N;
real domega = 2*pi/T;

picture pic;
picture picz;

real phase(real z) {
	return -pi*tanh(z);
}

real env(real z) {
	return exp(-.8*z^2);
}

real FG(real t) {
	return exp(-((t-T*.5)/tau)^2)*sin(omega0*t);
}

real[] f3 = new real[N];
real[] f = new real[N];

void shift(real[] f, real Dt) {
  qqFFT_freal(N, f);
  for(int i=2;i<N;i+=2) {
    real a = f[i];
    real b = f[i+1];
    real dphi = Dt*domega*floor(i/2);
    f[i] = a * cos(dphi) + b * sin(dphi);
    f[i+1] = b * cos(dphi) - a * sin(dphi);
  }
  qqFFT_freal_1(N, f); 
}

real[] filter3(real[] f) {
  real[] out = f;
  qqFFT_freal(N, out);
  for(int i=0;i<N;++i) {
    real omega = domega*floor(i/2);
    out[i] *= exp(-((omega-omega0*3.)/(omega0*.25))^8);  
  }
  qqFFT_freal_1(N, out);
  return out; 
}

for(int i=0;i<N;++i) {
  real t = dt*i;
  f[i] = FG(t);
  f3[i] = 0;
}

void plot(real[] f, pen p=defaultpen) {
  guide g;
  for(int i=0;i<N;++i)
    g=g--(dt*i, f[i]);
  draw(pic, g, p);
}

real dz = 0.03;
real total=0;

guide gW;

int step=0;
for(real z=-3; z<3; z+=0.03) {

  real Dt = phase(z+dz) - phase(z);
  shift(f, Dt);
  real Dt3 = (phase((z+dz)) - phase(z))/3.;
  shift(f3, Dt3);
  for(int i=0;i<N;++i)
    f3[i] += (f[i]*env(z))^3 * dz;

  real[] puref3 = filter3(f3);
  
  real W=0;
  for(int i=0;i<N;++i) {
    W += puref3[i]^2 * dt;
  }
  gW=gW--(z, W);

  real x = (z+3)/6;
//  if(step % 13 == 0)
//    plot(f, x*blue+(1-x)*.5*green);
  if(step % 13 == 0)
    plot(filter3(f3), x*red);
  step+=1;

}

draw(picz, gW);

pic = shift(-point(pic, SW)) * pic;
xaxis(pic, "$t$", BottomTop, LeftTicks);
yaxis(pic, "$E$", LeftRight, RightTicks);
size(pic, 17cm, 3.3cm, point(pic, SW), point(pic, NE));
add(pic.fit());

picz = shift(-point(picz, SW)) * picz;
xaxis(picz, "$z$", BottomTop, LeftTicks);
yaxis(picz, "$W$", LeftRight, RightTicks);
size(picz, 17cm, 11.3cm, point(picz, SW), point(picz, NE));
add(picz.fit(), (0,-13cm));


