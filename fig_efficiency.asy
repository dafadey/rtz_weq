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

mylog_10_base = -11;

string pth0 = "KNEW_harm_ampW0=0.00005_ampW2=0.00005_phase2w=max_Kerr=0.00754_airDensity=0.0122_/";
descr desc = read_descr(pth0+"/descr.txt");
read_iterations(pth0);
real W = joules(get_w_energy(pth0, 0));
real intensity = getFocalAmp(desc)^2;
real intensityToEnergy = W / intensity;

real W2 = joules(get_w2_energy(pth0, 0));

outDatum[] datum = 
plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", 
"_Kerr=0.00754_airDensity=0.0122", "KNEW_harm_", captions[1].p, outputFile="www.dat", annotate=false, mrk=captions[1].mrk, plotDiff=false, efficiency=true);

plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0.00754", "NEW_harm_", captions[3].p, annotate=false, mrk=captions[3].mrk, plotDiff=false, efficiency=true);

plotw(pic, "" ,"0.00005 0.000065 0.000075 0.000085 0.0001 0.00011 0.00013 0.00015 0.00017 0.000185 0.0002 0.000225 0.00025 0.0003", "_Kerr=0_airDensity=0.0122", "NEW_harm_", captions[4].p, annotate=false, mrk=captions[4].mrk, plotDiff=false, efficiency=true);

plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00017:min:max 0.0002:min:max 0.00025:min:max 0.0003:min:max" , "_timeshift2w=max_Kerr=0.00754_airDensity=0.0122", "TIMESHIFT_KNEW_harm_", captions[0].p, outputFile="4w-w.dat", annotate=false, mrk=captions[0].mrk, plotDiff=false, efficiency=true);

plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0_airDensity=0.0122", "KNEW_harm_", captions[4].p, outputFile="4w-w.dat", annotate=false, mrk=captions[4].mrk, plotDiff=false, efficiency=true);

plotw2wrange(pic, "0.00005", "0.00005:min:max 0.000075:min:max 0.0001:min:max 0.00013:min:max 0.00015:min:max 0.00017:min:max 0.000185:min:max 0.0002:min:max 0.000225:min:max 0.00025:min:max 0.0003:min:max" , "_Kerr=0.00754_airDensity=0", "KNEW_harm_", captions[3].p, outputFile="4w-w.dat", annotate=false, mrk=captions[3].mrk, plotDiff=false, efficiency=true);

scale(pic, Log, Log);
real xmin = point(pic, SW).x;
real xmax = point(pic, NE).x;
real xspan = xmax - xmin;
real ymin = point(pic, SW).y;
real ymax = point(pic, NE).y;
real yspan = ymax - ymin;
real xmargin = .042;
real ymargin = .022;
xlimits(pic, 10^(xmin - xspan*xmargin), 10^(xmax + xspan*xmargin));
ylimits(pic, 1.e-8/*10^(ymin - yspan*margin)*/, 10^(ymax + yspan*ymargin));

intensityToEnergy *= 1e3; // let it be mJ non J
xaxis(pic, "Estimated intensity in vacuum ($\mathrm{W}/\mathrm{cm}^2$)", BottomTop, RightTicks(Size=1mm, size=0.5mm));
yaxis(pic, "Third harmonic efficiency", LeftRight, RightTicks(Size=1mm, size=0.5mm));

{
	real labelsY = point(pic,SW).y - 3*yspan*ymargin;
	for(int i=0;i<variants.length;++i) {
		string v = variants[i];

		for(outDatum d : datum)
		{
			if(v==d.ampW0) {
				//draw(pic, (d.x, d.y)--(d.x, ymax + yspan*ymargin), gray+linetype(new real[]{2., 3.}));
				//draw(pic, (d.x, ymax + yspan*ymargin), marker(rotate(180) * pointer, solid, FillDraw()));
				draw(pic, (d.x, ymax + yspan*ymargin), marker(coin, solid, FillDraw()));
				//draw(pic, (d.x, log10(1.3e-4)), marker(coin, solid, FillDraw()));
				label(pic, shift(0,7pt) * variantNames[i], (d.x, ymax - 1.3*yspan*ymargin), S);
				//label(pic, shift(0,7pt) * variantNames[i], (d.x, labelsY), S);
			}
		}
	}
}


size(pic, 7.33cm, 6.3cm, point(pic, SW), point(pic, NE));
pic = shift(-point(pic, SW)) * pic;

add(pic.fit());

real linelength = .7cm;
pair legendstart = (5.8cm, 2.71cm);

{
	int i=0;
	pair pos=legendstart;
	for(; i<reorder.length; ++i) {
		cap_item ci = captions[reorder[i]];
		string[] caplines = split(ci.cap, "\n");
		if(ci.area)
			fill(shift(pos)*scale(linelength, .17cm)*shift(-1.,-.5)*unitsquare, ci.p+opacity(.22));
		draw(pos--(pos+(-linelength,0)), ci.p);
		draw((pos-.5*(linelength,0)), marker(ci.mrk, ci.p+solid, Fill(ci.p)));
		for(int j=0;j<caplines.length;++j) {
			label(caplines[j], pos, E);
			pos+=(0, -.33cm);
		}
		pos -= (caplines.length*.25cm,0);
	}
}

//label("$W_{2\omega}="+format("%.2g", true, W2*1e3)+"$ (mJ)", (.5cm, 5.8cm), E);
//label("$\omega$ duration by I/2 $="+format("%.2g", true, desc.TAU*t0*10^15*4/2.66*acos(2*(1/sqrt(2)-.5)))+"$ (fs)", (.5cm, 5.8cm-11pt), E);
//label("$2\omega$ duration by I/2 $="+format("%.2g", true, desc.TAU*t0*10^15*4/2.66*acos(2*(1/sqrt(sqrt(2))-.5)))+"$ (fs)", (.5cm, 5.8cm-22pt), E);

write((currentpicture.max()-currentpicture.min())/1cm);
