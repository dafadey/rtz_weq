import fft;
import graph;

defaultpen(linewidth(.1pt));

real DT=250;

real freq1 = 1/(2*pi/DT);
real freq3 = 3/(2*pi/DT);

int ifreq1 = round(freq1);//42;
int ifreq3 = round(freq3);//126;

int N=1024;


real[] tst = new real[N];

write(ifreq3);
real tmax = 35/2.66*2*pi;
write(tmax);
real dt = DT/N;
real phase = -N/2*2 * pi * freq3;
for(int i=0;i<N;++i) {
  real x = i/N-.5;
  phase += 1/N * 2 * pi * freq3;
  //phase += 0.3*exp(-x*x*33.*2.)/N * 2 * pi * ifreq1*.1;
  real t = x * dt * N;
  real env = abs(t) < tmax ? .5+.5*cos(t/tmax*pi) : 0;
  //tst[i] = exp(-x*x*33.) * (sin(phase)+0*0.3*sin(i/N*2*pi*ifreq1/2));
  tst[i] = env * (sin(phase)+0*0.3*sin(i/N*2*pi*ifreq1/2));
}


real[] add = new real[N];

/*
for(int j=0;j<111;++j)
{
  for(int i=0;i<N;++i)
    add[i] = tst[i]^3;
  
  for(int i=1;i<N;++i) {
    add[i] += add[i-1];
  }
  
  for(int i=0;i<N;++i) {
    tst[i] += .004*add[i];
  }
}
*/

picture pic;
void plot(real[] arr, pen p = defaultpen)
{
  guide g;
  for(int i=0;i<arr.length;++i)
    g = g -- (i, arr[i]);
  draw(pic, g, p);
}

picture spic;
void splot(real[] arr, pen p = defaultpen)
{
  guide g;
  for(int i=0;i<arr.length/4;i+=2)
    g = g -- (i, (arr[i*2]^2+arr[i*2+1]^2)^.5);
  draw(spic, g, p);
}

real[] spec = new real[N];
for(int i=0;i<N;++i)
  spec[i] = tst[i];

qqFFT_freal(N, spec);

real[] sigS = new real[N];
real[] sigC = new real[N];

for(int i=0;i<N;++i)
  sigS[i]=spec[i];

int gap = floor(ifreq1/2);

sigS[0]=2*sigS[ifreq3*2+1];
sigS[1]=.0;
sigC[0]=2*sigS[ifreq3*2];
sigC[1]=.0;
for(int f=1;f<gap;++f)
{
  sigS[f*2] = sigS[(ifreq3+f)*2+1] + sigS[(ifreq3-f)*2+1];
  sigS[f*2+1] = -sigS[(ifreq3+f)*2] + sigS[(ifreq3-f)*2];
  sigC[f*2] = sigS[(ifreq3+f)*2] + sigS[(ifreq3-f)*2];
  sigC[f*2+1] = sigS[(ifreq3+f)*2+1] - sigS[(ifreq3-f)*2+1];
}
for(int i=gap*2;i<N ;++i)
{
  sigS[i]=0;
  sigC[i]=0;
}

splot(sigS,blue);
splot(sigC,red);


qqFFT_freal_1(N, sigS);
qqFFT_freal_1(N, sigC);

plot(tst);
plot(sigS, blue);
plot(sigC, red);

splot(spec);

xaxis(pic, "x", BottomTop, LeftTicks);
yaxis(pic, "y", LeftRight, RightTicks);
pic = shift(-point(pic,SW))*pic;
size(pic, 15cm, 2.2cm, point(pic,SW), point(pic,NE));
add(pic.fit());

xaxis(spic, "x", BottomTop, LeftTicks);
yaxis(spic, "y", LeftRight, RightTicks);
spic = shift(-point(spic,SW))*spic;
size(spic, 15cm, 2.2cm, point(spic,SW), point(spic,NE));
add(spic.fit(), (0,-3.cm));

