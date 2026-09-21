import graph;
import patterns;
import descr;
import W3W_tools;
import PRA;

picture pic0, pic1, pic2;

real z0=-.07;
real z1=.08;

real[][] zv;

real pic0max = getMax("NEW_harm_ampW0="+variants[0]+"_Kerr=0.00754_");

plot_w3w2dynamicRange(pic0, "NEW_harm_ampW0="+variants[0]+"_ampW2=0.00005_phase2w=min_Kerr=0.00754_airDensity=0.0122_", "NEW_harm_ampW0="+variants[0]+"_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_", bichroma_pen, z_start=z0, z_end=z1, factor=1e-1, norm = pic0max, zv);
plot_w3dynamic(pic0, "NEW_harm_ampW0="+variants[0]+"_Kerr=0.00754_airDensity=0.0122_", www_pen, z_start=z0, z_end=z1, norm = pic0max, zv);
plot_w3dynamic(pic0, "NEW_harm_ampW0="+variants[0]+"_Kerr=0.00754_", no_plasma_pen+linewidth(1pt), z_start=z0, z_end=z1, norm = pic0max, zv);
label(pic0, "$\times10^{-1}$", point(pic0,NE)*.8+.2*point(pic0,SE), SW);


real pic1max = getMax("NEW_harm_ampW0="+variants[1]+"_Kerr=0.00754_");

plot_w3w2dynamicRange(pic1, "NEW_harm_ampW0="+variants[1]+"_ampW2=0.00005_phase2w=min_Kerr=0.00754_airDensity=0.0122_", "NEW_harm_ampW0="+variants[1]+"_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_", bichroma_pen, z_start=z0, z_end=z1, norm = pic1max, zv);
plot_w3dynamic(pic1, "NEW_harm_ampW0="+variants[1]+"_Kerr=0.00754_airDensity=0.0122_", www_pen, z_start=z0, z_end=z1, norm = pic1max, zv);
plot_w3dynamic(pic1, "NEW_harm_ampW0="+variants[1]+"_Kerr=0.00754_", no_plasma_pen+linewidth(1pt), z_start=z0, z_end=z1, norm = pic1max, zv);


real pic2max = getMax("NEW_harm_ampW0="+variants[2]+"_Kerr=0.00754_");

plot_w3w2dynamicRange(pic2, "NEW_harm_ampW0="+variants[2]+"_ampW2=0.00005_phase2w=min_Kerr=0.00754_airDensity=0.0122_", "NEW_harm_ampW0="+variants[2]+"_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_", bichroma_pen, z_start=z0, z_end=z1, norm = pic2max, zv);
plot_w3dynamic(pic2, "NEW_harm_ampW0="+variants[2]+"_Kerr=0.00754_airDensity=0.0122_", www_pen, z_start=z0, z_end=z1, norm = pic2max, zv);
plot_w3dynamic(pic2, "NEW_harm_ampW0="+variants[2]+"_Kerr=0.00754_", no_plasma_pen+linewidth(1pt), z_start=z0, z_end=z1, norm = pic2max, zv);

/*
plot_w3dynamic(pic0, "NEW_harm_ampW0=0.000065_Kerr=0.00754_airDensity=0.0122_", www_pen);
plot_w3dynamic(pic0, "NEW_harm_ampW0=0.000065_Kerr=0.00754_", no_plasma_pen, true);

plot_w3dynamic(pic1, "NEW_harm_ampW0=0.0001_Kerr=0.00754_airDensity=0.0122_", www_pen);
plot_w3dynamic(pic1, "NEW_harm_ampW0=0.0001_Kerr=0.00754_", no_plasma_pen, true);

plot_w3dynamic(pic2, "NEW_harm_ampW0=0.00025_Kerr=0.00754_airDensity=0.0122_", www_pen);
plot_w3dynamic(pic2, "NEW_harm_ampW0=0.00025_Kerr=0.00754_", no_plasma_pen, true);
*/

void scale_dynamic_pic(picture pic_dyn, bool xtcks = false, bool ytcks = false, bool xlbl=false, bool ylbl=false) {
	ylimits(pic_dyn, 0, point(pic_dyn, NE).y*1.03);
	xaxis(pic_dyn, xlbl ? "Longitudinal coordinate $z$ (cm)" : "", BottomTop, xtcks ? LeftTicks("$$", .05, 0.025, Size=1mm, size=0.5mm) : LeftTicks(.05, 0.025, Size=1mm, size=0.5mm), p=linewidth(PRAaxislinewidth));
	yaxis(pic_dyn, ylbl ? rotate(90)*"Third-harmonic normalized energy" : "", LeftRight, RightTicks(Size=1mm, size=0.5mm), p=linewidth(PRAaxislinewidth));
	size(pic_dyn, 5.6cm, 2.2cm, point(pic_dyn, SW), point(pic_dyn, NE));
}	

scale_dynamic_pic(pic0, xtcks=true);
scale_dynamic_pic(pic1, xtcks=true, ylbl=true, ytcks=true);
scale_dynamic_pic(pic2, xlbl=true);

void myaddpic(picture p, pair pos=(.0, .0), string lbl) {
  p = shift(-point(p,SW))*p;
  add(p.fit(), pos);
	label(lbl, pos+(0,2.2cm)+(.1cm,-.1cm), SE);
}

myaddpic(pic0, (0, 0cm), "(a)");
myaddpic(pic1, (0, -2.2cm), "(b)");
myaddpic(pic2, (0, -4.4cm), "(c)");

write((currentpicture.max()-currentpicture.min())/1cm);
