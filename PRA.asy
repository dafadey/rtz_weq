//PRA
real PRAaxislinewidth=.5pt;
real PRAlinewidth=1.pt;
real PRAfontsize=9pt;
defaultpen(linewidth(PRAlinewidth));
defaultpen(fontsize(PRAfontsize));

path diamond = scale(1mm)*rotate(45)*shift(-.5,-.5)*unitsquare;
path box = scale(1mm)*shift(-.5,-.5)*unitsquare;
path triangle = scale(1mm)*((-.5,.433)--(.5,.433)--(0,-.433)--cycle);
path triangleup = scale(1mm)*((-.5,-.433)--(.5,-.433)--(0,.433)--cycle);
path coin = scale(.5mm)*unitcircle;
//path cross = scale(.5mm)*((-.5.0)--(.5,0)--(0,0)--(0,.5)--(0,-.5));
//path cross45 = scale(.5mm)*rotate(45)*((-.5.0)--(.5,0)--(0,0)--(0,.5)--(0,-.5));
path pointer = scale(1.7mm)*((-.5,.866)--(.5,.866)--(0, 0)--cycle);

pen bichroma_kerr_pen = .3*blue+.7*red;
pen bichroma_plasma_pen = .3*blue+.7*green;
pen bichroma_pen = .7*blue+.3*green;
pen www_pen = .7*red;
pen no_plasma_pen = .5*green + linetype(new real[]{1.5, 3.5});
pen no_kerr_pen = .5*blue+.5*red;
pen aberr_pen = .4*red + dotted;

string[] variants={"0.0001", "0.00017", "0.00025"};
string[] variantNames={"A", "B", "C"};
