import graph;
import patterns;
import descr;
import W3W_tools;
import PRA;

picture pic;

struct cap_item {
	pen p;
	string cap;
	path mrk;
	bool area;
	void operator init(pen p, string s, path mrk = nullpath, bool area=false) {
		this.p = p;
		this.cap = s;
		this.mrk = mrk;
		this.area = area;
	}
};

cap_item[] captions = {/*0*/cap_item(bichroma_pen, "two-color", diamond, area=true),
											 /*1*/cap_item(www_pen, "single-color", box),
											 /*2*/cap_item(aberr_pen, "single-color aberrations", triangle),
											 /*3*/cap_item(no_plasma_pen, "single-color w/o plasma", triangleup),
											 /*4*/cap_item(no_kerr_pen, "single-color\n    w/o Kerr", coin),
											 /*5*/cap_item(no_kerr_pen, "two-color\n    w/o Kerr", coin, area=true),
											 /*6*/cap_item(no_plasma_pen, "two-color w/o plasma", triangleup, area=true)};

int[] reorder = {0, 1, 5, 4, 6, 3};

string pth0 = "KNEW_harm_ampW0=0.00005_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_/";
descr desc = read_descr(pth0+"/descr.txt");
read_iterations(pth0);
real W = joules(get_w_energy(pth0, 0));
real intensity = getFocalAmp(desc)^2;
real intensityToEnergy = W / intensity;

real W2 = joules(get_w2_energy(pth0, 0));

string ampW2="0.00005";
string prefix="VERIFY_PHASE__harm_";
string postfix="_airDensity=0_timeshift2w=0_Kerr=0.00754";

string[] phases={"0", "0.2", "0.4", "0.6", "0.8", "1.0", "1.2", "1.4", "1.6", "1.8", "2.0", "2.2", "2.4", "2.6", "2.8", "3.0"};
real[] W3_0;
real[] W3_1;
for(string phase2w : phases) {
  string ampW0="0.0003";
  string pth_2w = prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2w+postfix+"_";
  //string pth_w = "NEW_harm_ampW0="+ampW0+"_Kerr=0.00754_";
  read_iterations(pth_2w);
  real vmax = get_w3_energy(pth_2w);
  //read_iterations(pth_w);
  //real vw = get_w3_energy(pth_w);
  W3_0.push(vmax);
  ampW0="0.00013";
  pth_2w = prefix+"ampW0="+ampW0+"_ampW2="+ampW2+"_phase2w="+phase2w+postfix+"_";
  //pth_w = "NEW_harm_ampW0="+ampW0+"_Kerr=0.00754_";
  read_iterations(pth_2w);
  vmax = get_w3_energy(pth_2w);
  //read_iterations(pth_w);
  //vw = get_w3_energy(pth_w);
  W3_1.push(vmax);
}

write(W3_0);
write(W3_1);

guide g0;
for(int i=0;i<phases.length;++i)
  g0 = g0 -- ((real) phases[i], W3_0[i]);

guide g1;
for(int i=0;i<phases.length;++i)
  g1 = g1 -- ((real) phases[i], W3_1[i]);

picture p0,p1;
draw(p0,g0);
draw(p1,g1);
ylimits(p0,0);
ylimits(p1,0);
xaxis(p0, "$\phi$", BottomTop, LeftTicks);
yaxis(p0, "$W_{3\omega}$", LeftRight, RightTicks);
size(p0, 5cm, 4cm, point(p0,SW), point(p0, NE));
p0 = shift(-point(p0, SW)) * p0;
add(p0.fit());
xaxis(p1, "$\phi$", BottomTop, LeftTicks);
yaxis(p1, "$W_{3\omega}$", LeftRight, RightTicks);
p1=shift(-point(p1, SW)) * p1;
size(p1, 5cm, 4cm, point(p1,SW), point(p1, NE));
add(p1.fit(), (0,6cm));
